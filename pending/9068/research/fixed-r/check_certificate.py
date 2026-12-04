"""Independent integer check of the point certificate, including group ties and new candidates."""
import random, json, collections
def winner(scores,src):return max(scores,key=lambda c:(scores[c],c==src,-c))
def cert(s,g,T,p,q,d,wa,wb,va,vb,alpha,filter_set,top=4):
 cand=set(wa)|{s}; cb=set(wb)|{s}; sA={c:q*T*wa.get(c,0)-p*d*va[c] for c in cand}
 if winner(sA,s)!=g or g!=s and wb.get(g,0)<=0:return False
 dl={c:wb.get(c,0)-wa.get(c,0) for c in va};dv={c:vb[c]-va[c] for c in va}
 largest=max([0]+list(dl.values()));floor=min([0]+[dv[c] for c in filter_set]);H=sA[g];loss=q*T*(largest-dl[g])+p*d*(dv[g]-floor);assert loss>=0
 rivals=sorted(cand-{g},key=lambda c:(sA[c],c==s,-c),reverse=True)
 if rivals and loss>0 and H-sA[rivals[0]]<=loss:
  for c in rivals[:top]:
   delta=q*T*(dl[c]-dl[g])+p*d*(dv[g]-dv[c])
   if H-sA[c]<delta or H-sA[c]==delta and not (g==s or c!=s and g<c):return False
  if len(rivals)>top and H-sA[rivals[top]]<=loss:return False
 if any(dl.values()) and H-q*T*(largest-dl[g])-p*d*dv[g]<=0:return False
 return True
def main():
 rng=random.Random(812391);stats=collections.Counter()
 for i in range(16000):
  n=rng.randrange(4,14);edges=[];k=rng.randrange(2,n);x=rng.randrange(n)
  for u in range(n):
   for v in range(u):
    if u==v+1 or rng.random()<.15:edges.append((u,v,rng.randrange(1,10)))
  d=[0]*n
  for u,v,w in edges:d[u]+=w;d[v]+=w
  T=sum(d);ag=[rng.randrange(k) for _ in d];bg=ag[:]
  for j in range(rng.randrange(4)):
   u=rng.randrange(n);bg[u]=rng.randrange(k)
  s=ag[x];p=rng.randrange(7);q=rng.randrange(1,5);alpha=rng.randrange(7)
  def state(labels):
   vv={c:0 for c in range(k)};ww={}
   for j,v in enumerate(d):
    if j!=x:vv[labels[j]]+=v
   for u,v,w in edges:
    if u==x or v==x:
     c=labels[v if u==x else u];ww[c]=ww.get(c,0)+w
   return vv,ww
  if s!=bg[x]:continue
  va,wa=state(ag);vb,wb=state(bg)
  def score(r,vv,ww):return {c:q*T*ww.get(c,0)-r*d[x]*vv[c] for c in set(ww)|{s}}
  g=winner(score(alpha,va,wa),s);act=winner(score(p,vb,wb),s);f=set(wa)|{s}|{j for j in range(k) if rng.random()<.2}
  result=cert(s,g,T,p,q,d[x],wa,wb,va,vb,alpha,f)
  stats['tested']+=1;stats['accepted']+=result;stats['distinct_decisions']+=g!=act
  if result:assert g==act;stats['accepted_with_changed_weights']+=wa!=wb;stats['accepted_with_changed_volumes']+=va!=vb
  stats['newly_eligible_groups']+=bool(set(wb)-set(wa)-{s})
 # Equality at an exact point can choose the source even if immediately to its right a rival wins.
 assert winner({0:0,1:0},0)==0 and winner({0:0,1:1},0)==1
 # A fresh non-source candidate can win with unchanged cached rival scores.
 assert winner({0:0,1:-2},0)==0 and winner({0:0,1:-2,2:4},0)==2
 print(json.dumps(stats,indent=2))
if __name__=='__main__':main()
