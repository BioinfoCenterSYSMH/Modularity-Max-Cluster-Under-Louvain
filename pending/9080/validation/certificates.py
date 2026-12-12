"""Independent integer examples for the stay test and coarse stop filter."""
from itertools import product
import json
import random

def coarse():
    K=1<<63
    rng=random.Random(9080)
    accepted=rejected=tied=0
    for i in range(100000):
        d,v,w=(rng.randrange(1,K) for _ in range(3))
        if i%2:
            p,q=w,d*v
            w+=rng.choice([-1,0,1])
        else:
            p=rng.randrange(1,K)
            q=rng.randrange(1,1<<126)
        if p>=q:continue
        fixed=p*K*K//q
        f=(fixed//K)*d+((fixed%K)*d)//K
        actual=w*q-p*d*v
        tied+=int(actual==0)
        if f<K and K*w<=f*v:
            assert actual<=0
            accepted+=1
        else:rejected+=1
    return dict(accepted=accepted,inconclusive=rejected,exact_ties=tied)

def reserve():
    K=1<<32
    def gap(w,c):
        return w[c]-max([0]+[x for j,x in enumerate(w) if j!=c])
    certified=debits=positive=new_opponent=0
    for links in product(range(5),repeat=4):
        for c in range(4):
            for p,q in ((0,1),(1,3),(1,2),(7,8)):
                price=(K*p+q-1)//q
                for d in (1,2,3,4):
                    left=gap(links,c)-price*d//K
                    if left<=0:continue
                    assert gap(links,c)*q>p*d
                    certified+=1
                    for a,b in product(range(4),repeat=2):
                        if a==b:continue
                        for w in range(1,links[a]+1):
                            after=list(links)
                            after[a]-=w
                            after[b]+=w
                            loss=0 if b==c else w*(1+(a==c))
                            assert gap(after,c)>=gap(links,c)-loss
                            debits+=1
                            if left>loss:
                                assert gap(after,c)*q>p*d and after[c]>0
                                positive+=1
                                new_opponent+=int(links[b]==0)
    return dict(initial_certificates=certified,neighbor_moves=debits,
                retained=positive,retained_with_new_opponent=new_opponent)
if __name__=="__main__":
    data=dict(coarse=coarse(),stay=reserve())
    print(json.dumps(data,indent=2))
