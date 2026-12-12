"""Check the winner certificate against every pairwise crossing on small integer rows."""
import itertools
import json
from fractions import Fraction
from pathlib import Path

def winner(lines, r, right=False):
    return max(range(len(lines)), key=lambda i: (lines[i][0]-r*lines[i][1],
               -lines[i][1] if right else 0, -i))

def certify(lines,r):
    w=winner(lines,r,True)
    a,v=lines[w]
    crossings=[Fraction(a-b,v-m) for b,m in lines if m<v]
    end=min(crossings,default=None)
    if end is not None:
        assert end>r
    return w,end,w==winner(lines,r)

def verify():
    cases=pieces=ties=0
    for row in itertools.product(itertools.product(range(1,4),range(4)),repeat=3):
        lines=((0,0),)+row
        cuts=sorted({Fraction(0)}|{Fraction(a-b,v-m) for (a,v),(b,m) in
                    itertools.combinations(lines,2) if v!=m and Fraction(a-b,v-m)>=0})
        cases+=1
        for i,r in enumerate(cuts):
            w,end,same=certify(lines,r)
            probes=cuts[i:]+[cuts[-1]+1]
            for j,t in enumerate(probes):
                if end is not None and t>=end:break
                if t>r or same:assert winner(lines,t)==w
                if j+1<len(probes):assert winner(lines,(t+probes[j+1])/2)==w
            pieces+=1
            ties+=int(not same)
    return dict(rows=cases,certificates=pieces,point_right_differences=ties)

if __name__=="__main__":
    out=verify()
    Path(__file__).with_name("row-proof.json").write_text(json.dumps(out,indent=2)+"\n")
    print(out)
