"""Test the two execution routes, exact boundaries, ties and sampler policy."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
from base import (eligible, winners, lengths, pieces, db_score, F, np, point, old, native, invoke)
from search import sample


def smoke():
    assert [eligible(g) for g in [1,2,101,102]]==[False,True,True,False]
    for metric in ("silhouette","modularity","longest","davies_bouldin"):
        assert winners({"a":1,"b":2,"c":2},metric)==(["a"] if metric=="davies_bouldin" else ["b","c"])
    seg=[(F(0),F(1),True,False,"A"),(F(1),F(2),True,False,"A"),
         (F(2),F(2),True,True,"B"),(F(2),F(3),False,False,"A"),(F(3),None,True,False,"C")]
    widths=lengths(seg)
    assert widths["A"]==(2,"[0,2) | (2,3)") and widths["B"][0]==0 and widths["C"][0]==np.inf
    assert lengths(seg,F(2))["B"][0]==0 and lengths(seg,F(6))["C"][0]==3
    assert len(pieces([(F(0),F(1),True,False,"x"),(F(1),None,False,False,"x")]))==2
    trace,why=sample(list(map(F,range(7))),lambda r:r,10,True)
    assert [r for r,_ in trace[7:]]==["1/2","3/2","5/2"] and why=="budget exhausted"
    trace,why=sample([F(0),F(1)],lambda r:0,61,True)
    assert len(trace)==2 and why.startswith("no unequal")
    assert db_score(np.zeros((4,1)),np.array([0,0,1,1]))[1]=="coincident centroids"

    graph, ids, k = native.load_example()
    reference = native.verify_example("ten_cells", workers=4)
    full = invoke(graph,ids,k)
    assert reference.intervals.equals(full.intervals)
    assert reference.scores.equals(full.scores)
    assert reference.partitions.equals(full.partitions)
    window = invoke(graph,ids,k,"45/17")
    assert window.intervals.iloc[-1].lower==window.intervals.iloc[-1].upper=="45/17"
    assert window.intervals.iloc[-1].upper_closed
    segments=old.parse_intervals(full.intervals)
    points=sorted({F(6),F(45,17)}|{a for a,b,*_ in segments}|
                  {(a+b)/2 for a,b,*_ in segments if b is not None})
    for r,p in zip(points,old.query_grid(segments,points)):
        z,q=point(graph,ids,k,r)
        assert np.array_equal(z,old.canonical(full.partitions[p]))
        assert F(q)==F(full.scores.set_index("partition").at[p,"modularity_exact"])
    print("PASS",native.__version__,len(points),"point queries including isolated 45/17, Q and memberships")

if __name__=="__main__":
    smoke()
