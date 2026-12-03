"""Compute classic modularity for an ordered list of partitions on an integer Jaccard SNN."""
from fractions import Fraction
from math import lcm
from operator import index
import numpy as np
from numba import njit

SHIFT=30
BASE=1<<SHIFT

def _integer_array(a,lo,hi,name):
    a=np.asarray(a)
    if a.ndim!=1 or a.dtype.kind not in 'iu' or (a.size and (int(a.min())<lo or int(a.max())>hi)):
        raise ValueError(f"{name} must contain integers in [{lo}, {hi}]")
    return np.ascontiguousarray(a,dtype=np.int32)

@njit
def _is_simple(ptr,dest):
    seen=np.full(len(ptr)-1,-1,np.int32)
    for a in range(len(seen)):
        for e in range(ptr[a],ptr[a+1]):
            b=dest[e]
            if seen[b]==a:return False
            seen[b]=a
    return True

@njit
def _prepare(n,i,j,c,wd,L):
    counts=np.zeros(n,np.int64);degrees=np.zeros((n,L),np.int64)
    for e in range(len(i)):
        a=i[e];b=j[e];counts[a]+=1;counts[b]+=1
        for h in range(wd.shape[1]):
            degrees[a,h]+=wd[c[e],h];degrees[b,h]+=wd[c[e],h]
    ptr=np.zeros(n+1,np.int64);ptr[1:]=np.cumsum(counts)
    pos=ptr[:-1].copy();dst=np.empty(2*len(i),np.int32);code=np.empty(2*len(i),np.int32)
    for e in range(len(i)):
        a=i[e];b=j[e];u=pos[a];v=pos[b]
        dst[u]=b;code[u]=c[e];dst[v]=a;code[v]=c[e];pos[a]+=1;pos[b]+=1
    for a in range(n):
        for h in range(L-1):
            t=degrees[a,h];degrees[a,h]=t&(BASE-1);degrees[a,h+1]+=t>>SHIFT
    return ptr,dst,code,degrees

@njit
def _canonical(labels):
    n=len(labels);first=np.full(n,-1,np.int32);out=np.empty(n,np.int32)
    for u in range(n):
        c=labels[u]
        if first[c]<0:first[c]=u
        out[u]=first[c]
    return out

@njit
def _full(i,j,code,new,degrees,C):
    hist=np.zeros(C,np.int64);vol=np.zeros_like(degrees)
    for t in range(len(i)):
        if new[i[t]]==new[j[t]]:hist[code[t]]+=1
    for u in range(len(new)):
        for a in range(degrees.shape[1]):vol[new[u],a]+=degrees[u,a]
    return hist,vol

@njit
def _update(ptr,dst,code,old,new,moved,degrees,hist,vol):
    flags=np.zeros(len(new),np.uint8); touched=np.empty(2*len(moved),np.int32);nt=0
    for t in range(len(moved)):
        u=moved[t];a=old[u];b=new[u]
        for g in (a,b):
            if not flags[g]:
                flags[g]=1;touched[nt]=g;nt+=1
        for h in range(degrees.shape[1]):
            v=degrees[u,h];vol[a,h]-=v;vol[b,h]+=v
        for e in range(ptr[u],ptr[u+1]):
            w=dst[e]
            if w<u and old[w]!=new[w]:continue
            if new[w]==b and old[w]!=a:hist[code[e]]+=1
            elif new[w]!=b and old[w]==a:hist[code[e]]-=1
    return touched[:nt]

def _volume(row):
    return sum(int(v)<<(k*SHIFT) for k,v in enumerate(row))

class ExactQ:
    """Upper-triangle COO; cell IDs and edge codes are zero based, graph simple, undirected, with positive edges."""
    def __init__(self,n,i,j,c,k,overlaps):
        self.n=n=index(n);k=index(k)
        if not 1<=n<=2**31-1 or not 1<=k<=65536:raise ValueError("invalid graph size or Jaccard k")
        overlaps=_integer_array(overlaps,1,k,"overlap")
        if len(set(overlaps))!=len(overlaps):raise ValueError("overlap codes must be unique")
        self.i=i=_integer_array(i,0,n-1,"i");self.j=j=_integer_array(j,0,n-1,"j")
        self.c=c=_integer_array(c,0,len(overlaps)-1,"edge code")
        if len(i)!=len(j) or len(c)!=len(i) or np.any(j<=i) or not len(i):raise ValueError("nonempty upper triangle required; Q needs positive total edge weight")
        if 2*len(i)*(BASE-1)>2**63-1:raise ValueError("unsupported edge count")
        weights=[Fraction(int(v),2*k-int(v)) for v in overlaps];scale=lcm(*(v.denominator for v in weights))
        self.w=[int(v*scale) for v in weights];frequencies=np.bincount(c,minlength=len(weights))
        self.B=sum(2*v*int(f) for v,f in zip(self.w,frequencies))
        L=(self.B.bit_length()+SHIFT-1)//SHIFT
        wd=np.array([[(v>>(h*SHIFT))&(BASE-1) for h in range(L)] for v in self.w],dtype=np.int64)
        self.ptr,self.dest,self.codes,self.degree=_prepare(n,i,j,c,wd,L)
        if not _is_simple(self.ptr,self.dest):raise ValueError("the same undirected edge occurs twice")
    def evaluate(self,parts,incremental=True):
        n=self.n;B=self.B; old=None; answers=[]; full=0;edits=0;scanned=0
        for labels in parts:
            labels=_integer_array(labels,0,n-1,"zero-based labels")
            if len(labels)!=n:raise ValueError("invalid partition length")
            new=_canonical(labels)
            if old is not None and incremental:
                moved=np.flatnonzero(old!=new); cost=int(np.sum(self.ptr[moved+1]-self.ptr[moved],dtype=np.int64))
            else:cost=len(self.i)
            if cost>len(self.i)//3 or old is None or not incremental:
                hist,vol=_full(self.i,self.j,self.c,new,self.degree,len(self.w))
                sq={int(g):_volume(vol[g])**2 for g in np.flatnonzero(np.any(vol,axis=1))}
                total_sq=sum(sq.values());full+=1;scanned+=len(self.i)
            else:
                changed=_update(self.ptr,self.dest,self.codes,old,new,moved,self.degree,hist,vol)
                for v in changed:
                    g=int(v);prev=sq.get(g,0);now=_volume(vol[g])**2;total_sq+=now-prev;sq[g]=now
                edits+=len(moved);scanned+=cost
            internal=sum(w*int(num) for w,num in zip(self.w,hist))
            answers.append(str(Fraction(2*B*internal-total_sq,B*B)));old=new
        return answers,dict(full_passes=full,changed_vertices=edits,adjacency_entries_examined=scanned)
