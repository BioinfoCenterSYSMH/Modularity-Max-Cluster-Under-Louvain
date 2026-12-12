"""Independent checks for the cap certificate and the signed integer filter."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path
import json
import random


def test_components():
    # Test all 3^6 weighted four-vertex graphs. At tied thresholds edges
    # disappear together. Consider every partition, without simulating an
    # optimizer or presupposing that resolution increases the group count.
    edges = list(combinations(range(4), 2))
    def canonical(p):
        order = list(dict.fromkeys(p))
        return tuple(order.index(k) for k in p)
    partitions = sorted({canonical(p) for p in product(range(4),repeat=4)})
    assert len(partitions) == 15
    tested = 0
    states = 0
    for weights in product(range(3), repeat=6):
        degrees = [sum(w for w, pair in zip(weights, edges) if i in pair) for i in range(4)]
        for fxn in [1,2]:
            a = sum(degrees) if fxn==1 else 1
            masses = degrees if fxn==1 else [1]*4
            intercepts = [a*w for w in weights]
            slopes = [masses[u]*masses[v] for u,v in edges]
            cuts = {Fraction(0)} | {Fraction(b,m) for b,m in zip(intercepts,slopes) if b}
            cuts = sorted(cuts)
            points = cuts + [(x+y)/2 for x,y in zip(cuts,cuts[1:])] + [cuts[-1]+1]
            for r in points:
                gains = [b*r.denominator-m*r.numerator for b,m in zip(intercepts,slopes)]
                # Independent transitive closure, no union-find.
                reach = [{i} for i in range(4)]
                for (u,v),g in zip(edges,gains):
                    if g>0:
                        reach[u].add(v)
                        reach[v].add(u)
                for k in range(4):
                    for u in range(4):
                        if k in reach[u]:
                            reach[u] |= reach[k]
                parts = {frozenset(v) for v in reach if len(v)>1}
                isolates = sum(len(v)==1 for v in reach)
                for p in partitions:
                    if any(p[u]==p[v] and v not in reach[u] for u,v in edges):
                        continue
                    if any(sum(g for g,(u,v) in zip(gains,edges)
                               if u in comp and p[u]==p[v])<=0 for comp in parts):
                        continue
                    size = Counter(p)
                    multiple = sum(c>1 for c in size.values())
                    singletons = sum(c==1 for c in size.values())
                    assert (multiple or 4) >= (len(parts) or 4)
                    assert multiple + bool(singletons) >= len(parts) + bool(isolates)
                    states += 1
                tested += 1
    return {"graph_objective_pairs":1458,"points_and_interiors":tested,"admissible_states":states}


def test_filter():
    rng = random.Random(9079)
    scale = 1<<63
    checks = Counter()
    for i in range(60000):
        d = rng.randrange(1,scale)
        v,w,x,y = (rng.randrange(scale) for _ in range(4))
        a,b = sorted([rng.randrange(1,scale),rng.randrange(1,scale)])
        rate = Fraction(a,b*d)
        if i%3==0:
            v,x = sorted([v,x])
            w,y = sorted([w,y])
            if v==x or w==y: continue
            if y-w>=x-v: x,y,v,w = y,x,w,v
            rate = Fraction(y-w,(x-v)*d)
            if i%2==1: rate += Fraction(1,1<<220)
        if not 0<=rate<1: continue
        s = rate.numerator * scale**2 // rate.denominator
        f = (s // scale)*d + (s % scale)*d//scale
        if f>=scale: continue
        diff = (w-y)*scale-(v-x)*f
        assert -(1<<127) <= diff < 1<<127
        exact = (w-y)*rate.denominator-(v-x)*d*rate.numerator
        if diff>2*v:
            assert exact>0
            checks["positive"] += 1
        elif diff < -2*x:
            assert exact<0
            checks["negative"] += 1
        else:
            checks["exact_tie" if exact==0 else "near_tie"] += 1
    return dict(checks)


if __name__=="__main__":
    result = {"cap":test_components(),"filter":test_filter()}
    print(result)
    Path(__file__).with_name("independent.json").write_text(json.dumps(result,indent=2)+"\n")
