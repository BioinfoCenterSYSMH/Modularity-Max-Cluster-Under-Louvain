"""Independent rational and endpoint model. No MML routines imported."""
import random,json
from fractions import Fraction as F
from collections import Counter
from pathlib import Path
rng=random.Random(9072);stats=Counter()
def wins(lines,s,r):
 return min(lines,key=lambda c:(-(lines[c][0]-r*lines[c][1]),c!=s,c))
def val(q,r):return q[0]-q[1]*r
for trial in range(16000):
 n=rng.randrange(4,12);u=rng.randrange(n);G=[[0]*n for i in range(n)]
 for i in range(n):
  for j in range(i):G[i][j]=G[j][i]=rng.choice([0,0,1,2,3,4,6])
 deg=list(map(sum,G));T=sum(deg);du=deg[u]
 if not du:continue
 a=[rng.randrange(n//2+1) for i in G];b=a[:]
 for i in rng.sample(range(n),rng.randrange(1,n//2+1)):b[i]=rng.randrange(n//2+2)
 def state(x):
  v=Counter();l=Counter()
  for j in range(n):
   if j!=u:
    v[x[j]]+=deg[j];l[x[j]]+=G[u][j]
  cand={x[u]}|{c for c in l if l[c]>0}
  return v,l,{c:(T*l[c],du*v[c]) for c in cand}
 va,la,A=state(a);vb,lb,B=state(b);s=a[u];new=set(B)-set(A);lost=set(A)-set(B);stats['new_candidate']+=bool(new)
 if a[u]!=b[u]:stats['changed_source_fallback']+=1;continue
 E=sum(w for i,w in enumerate(G[u]) if a[i]!=b[i]);v={c:vb[c]-va[c] for c in set(a+b)};R=max(v.values())-min(v.values())
 assert all(abs(lb[c]-la[c])<=E for c in set(a+b))
 # Draw endpoint and open intervals including actual intersections and isolated point tests.
 pts={F(0),F(1),F(5)}
 for c,k in B.items():
  for j,h in B.items():
   if k[1]!=h[1]:
    r=F(k[0]-h[0],k[1]-h[1])
    if 0<=r<=5:pts.add(r)
 pts=sorted(pts);lo,hi=sorted(rng.choices(pts,k=2));w=wins(A,s,lo);stats['lost_ref_winner']+=w in lost
 def proof(local):
  if w!=s and la[w]<=E:return False
  for r in (lo,hi):
   if E and val(A[w],r)-2*T*E-r*du*v[w]<=0:return False
   for c in set(A)-{w}:
    lead=val(A[w],r)-val(A[c],r); bound=2*T*E+r*du*((v[w]-v[c]) if local else R)
    if lead<bound or (lead==bound and (w!=s,w)>(c!=s,c)):return False
  return True
 for name,ok in [('global',proof(False)),('local',proof(True))]:
  if not ok:continue
  stats[name]+=1;stats['certified_new']+=bool(new)
  t=[r for r in pts if lo<=r<=hi];ps=t+[(l+h)/2 for l,h in zip(t,t[1:])]
  for r in ps:
   assert wins(B,s,r)==w;stats['point_checks']+=1
   stats['certified_negative']+=val(B[w],r)<0
   stats['certified_ties']+=sum(val(x,r)==val(B[w],r) for x in B.values())>1
  stats['singleton_tests']+=lo==hi
 # Same source and destination keep D, E and every volume difference fixed.
 dest=rng.randrange(n//2+1);A0=a[:];B0=b[:];A0[u]=B0[u]=dest
 for i in range(n):
  assert (a[i]!=b[i])==(A0[i]!=B0[i])
 for c in set(A0+B0+a+b):
  assert sum(deg[i]*((B0[i]==c)-(A0[i]==c)) for i in range(n))==sum(deg[i]*((b[i]==c)-(a[i]==c)) for i in range(n))
assert all(stats[k] for k in ('global','local','lost_ref_winner','certified_ties','certified_negative','singleton_tests','new_candidate','certified_new'))
(Path(__file__).resolve().parent/'qa').mkdir(exist_ok=True)
d=Path(__file__).resolve().parent;(d/'qa/math.json').write_text(json.dumps(stats,indent=2));print(stats)
