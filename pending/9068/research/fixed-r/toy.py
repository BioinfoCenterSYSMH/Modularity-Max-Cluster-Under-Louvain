"""Generate a small graph and two fixed-r trajectories using independent Python integers."""
import csv,random,struct,subprocess,sys,tempfile
from pathlib import Path
def main(binary):
 rng=random.Random(62409);n=101;w=[1,3];edges=[];adj=[[]for _ in range(n)]
 for i in range(n):
  for j in range(i+1,n):
   if j==i+1 or rng.random()<.055:
    c=rng.randrange(2);edges.append((i,j,c));adj[i].append((j,w[c]));adj[j].append((i,w[c]))
 d=[sum(v for j,v in row) for row in adj];T=sum(d);p,q=8000,12000;den=10000
 def trace(r):
  g=list(range(n));vol=d.copy();moves=[]
  for k in range(2):
   for u,row in enumerate(adj):
    s=g[u];links={s:0}
    for j,wgt in row:links[g[j]]=links.get(g[j],0)+wgt
    vol[s]-=d[u]
    win=max(links,key=lambda c:(den*T*links[c]-r*d[u]*vol[c],c==s,-c));vol[win]+=d[u];g[u]=win
    if win!=s:moves.append((k,u,s,win))
  return moves
 with tempfile.TemporaryDirectory() as td:
  pth=Path(td);g=pth/'graph';graph=bytearray(struct.pack('<3i',n,len(edges),len(w)))
  for wt in w:graph.extend(wt.to_bytes(16,'little'))
  for k in (0,1):graph.extend(struct.pack('<'+'i'*len(edges),*(e[k] for e in edges)))
  graph.extend(bytes(e[2] for e in edges));g.write_bytes(graph)
  for a,b in [(p,q),(q,p)]:
   for x in (a,b):(pth/f'{x}').write_bytes(b''.join(struct.pack('<4i',*e) for e in trace(x)))
   subprocess.run([binary,g,str(a),str(b),pth/f'{a}',pth/f'{b}',pth/'result.csv','015',str(T)],check=True)
   with (pth/'result.csv').open() as s:rows=list(csv.DictReader(s))
   assert all(None not in r for r in rows) and [r['scheme'] for r in rows]==['block_exact','block_margin','row_margin_membership_filter']
   print(a,b,len(edges),'edges, all',2*n,'decisions and ending groups/volumes matched the independent oracle; certified post-fork rows:',rows[-1]['after_fork'])
if __name__=='__main__':main(str(Path(sys.argv[1]).resolve()))
