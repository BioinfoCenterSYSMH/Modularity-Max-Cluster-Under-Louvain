"""Independent small-graph checks. Pure Fraction implementation uses the defining double sum."""
from fractions import Fraction as F
from random import Random
from pathlib import Path
import json
import numpy as np
from exact_scores import ExactQ
def partitions(n):
    a=[0]*n
    def rec(i,m):
        if i==n:
            yield tuple(a)
        else:
            for x in range(m+2):
                a[i]=x
                yield from rec(i+1,max(m,x))
    yield from rec(1,0)
def main():
    rng=Random(20261203); checked=0; paths=0; moves=0
    for n in range(2,8):
        for case in range(4):
            # The last vertex is isolated in one quarter of the examples.
            pairs=[(i,j) for j in range(1,n-int(n>2 and case==3)) for i in range(j) if rng.random()<.43] or [(0,1)]
            k=(3,7,30,113)[case]; shared=list(range(1,k+1))
            rng.shuffle(pairs);i,j=zip(*pairs);codes=[rng.randrange(k) for _ in pairs]
            q=ExactQ(n,i,j,codes,k,shared)
            adj=[[F(0) for _ in range(n)] for _ in range(n)]
            for (s,t),w in zip(pairs,codes):
                adj[s][t]=adj[t][s]=F(w+1,2*k-w-1)
            d=list(map(sum,adj));B=sum(d)
            kernel=[[adj[s][t]/B-d[s]*d[t]/B**2 for t in range(n)] for s in range(n)]
            parts=list(partitions(n));rng.shuffle(parts);axis=list(range(n))
            def relabel(p):
                rng.shuffle(axis)
                return tuple(axis[k] for k in p)
            parts=[relabel(p) for p in parts]
            parts+=list(map(relabel,parts[-3:]))+[parts[-1]]*3
            exp=[str(sum(kernel[s][t] for s in range(n) for t in range(n) if p[s]==p[t])) for p in parts]
            increments,stats=q.evaluate(parts);full,_=q.evaluate(parts,False)
            assert increments==exp==full
            checked+=len(parts);paths+=1;moves+=stats['changed_vertices']
    for invalid in [
        lambda:ExactQ(2,[0,0],[1,1],[0,0],2,[1]),
        lambda:ExactQ(2,[0.5],[1],[0],2,[1]),
        lambda:ExactQ(2,[2**32],[1],[0],2,[1]),
        lambda:ExactQ(2,[0],[1],[0],2,[1.99]),
        lambda:ExactQ(2,[0],[1],[1],2,[1]),
        lambda:ExactQ(2,[],[],[],2,[1]),
        lambda:ExactQ(2,[0],[1],[0],2,[1]).evaluate([[0.,1.]]),
        lambda:ExactQ(2,[0],[1],[0],2,[1]).evaluate([[[0],[1]]]),
    ]:
        try: invalid()
        except ValueError: pass
        else: raise AssertionError('invalid input accepted')
    assert moves>0
    result=dict(seed=20261203,graphs=paths,partition_scores_verified=checked,delta_vertex_updates=moves,
                invalid_inputs_rejected=8,oracle='Fraction defining double sum, cross-checked full and delta outputs')
    print(json.dumps(result))
    with Path(__file__).with_name('property_result.json').open('x') as f: json.dump(result,f,indent=2)
if __name__=='__main__':main()
