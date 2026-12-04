"""Check the actual C++ predicate against a separate exact Louvain interpreter."""
from fractions import Fraction as F
from pathlib import Path
import subprocess as sp,random,itertools,json,sys
d=Path(__file__).resolve().parent;rng=random.Random(46021)
def fixed(A,v,r):
 n=len(v);original=list(range(n))
 while True:
  groups=list(range(n))
  while True:
   moved=False
   for i in range(n):
    c=groups[i];cand={c}|{groups[j] for j in range(n) if j!=i and A[i][j]}
    def score(b):return (sum(A[i][j]*r.denominator-v[i]*v[j]*r.numerator for j in range(n) if j!=i and groups[j]==b),b==c,-b)
    win=max(cand,key=score);groups[i]=win;moved|=c!=win
   if not moved:break
  rem={c:i for i,c in enumerate(dict.fromkeys(groups))};q=[rem[c] for c in groups];original=[q[j] for j in original]
  m=len(rem)
  if m==n:return original
  B=[[0]*m for _ in range(m)];v2=[0]*m
  for i in range(n):
   v2[q[i]]+=v[i]
   for j in range(n):
    if q[i]!=q[j]:B[q[i]][q[j]]+=A[i][j]
  A,v,n=B,v2,m
def thresholds(a,v):
 n=len(v);ts={F(0)}
 for z in itertools.product(range(4),repeat=n):
  u=[i for i,k in enumerate(z) if k==1];x=[i for i,k in enumerate(z) if k==2];y=[i for i,k in enumerate(z) if k==3]
  den=sum(v[i] for i in u)*(sum(v[i] for i in x)-sum(v[i] for i in y))
  if den:
   q=F(sum(sum(a[i][j] for j in x)-sum(a[i][j] for j in y) for i in u),den)
   if q>0:ts.add(q)
 return sorted(ts)
jobs=[];extra=[]
for n in range(2,7):
 for rep in range(5):
  a=[[0]*n for _ in range(n)]
  for i in range(n):
   for j in range(i):a[i][j]=a[j][i]=rng.randrange(6)
  v=[sum(row)+rng.randint(0,4) for row in a];ts=thresholds(a,v);ts.append(ts[-1]+1)
  for lo in sorted(set([0]+[rng.randrange(len(ts)) for _ in range(12)])):
   hi=min(len(ts)-1,lo+rng.choice([0,1,2,5,10]));q=ts[lo:hi+1]
   jobs.append((a,v,q[0],q[-1],q+[(a+b)/2 for a,b in zip(q,q[1:])]))
# Route-negative-demand case requiring the larger-block code and a strict tie.
for n in [2,9,12,48]:
 a=[[0 if i==j else (0 if n>2 and {i,j}=={0,1} else 10) for j in range(n)] for i in range(n)]
 v=[sum(row)+1 for row in a];p=F(1,100000);jobs.append((a,v,F(0),p,[F(0),p/2,p]))
a=[[0,1],[1,0]];jobs.append((a,[1,1],F(0),F(1),[F(0),F(1,2),F(1)]))
assert fixed(a,[1,1],F(1))==[0,1] and fixed(a,[1,1],F(1,2))==[0,0]
lines=[' '.join(map(str,[len(v),l.numerator,l.denominator,h.numerator,h.denominator,*v,*itertools.chain(*a)])) for a,v,l,h,q in jobs]
rows=sp.check_output([sys.argv[1]],input='\n'.join(lines)+'\n',text=True).splitlines();assert len(rows)==len(jobs)
ok=points=multi=0
for k,(s,(a,v,l,h,rs)) in enumerate(zip(rows,jobs)):
 flag,*rep=map(int,s.split())
 if not flag:continue
 ok+=1;multi+=len(set(rep))>1
 for r in rs:assert fixed(a,v,r)==rep,(k,r,rep);points+=1
assert int(rows[-1].split()[0])==0
assert all(s.split()[0]=='1' for s in rows[-5:-1])
print(json.dumps(dict(attempts=len(jobs),certified=ok,multi_block_certificates=multi,fixed_comparisons=points,unresolved=len(jobs)-ok,tie_counterexample=True,all_breakpoints_small_n=True),indent=2))
