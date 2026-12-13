import numpy as np
import pandas as pd
from sklearn.metrics import davies_bouldin_score, silhouette_score
from scipy.spatial.distance import cdist
from base import (CFG, OUT, DATA, PROC, REPO, F, old, native, perf_counter, db_score, eligible,
                  lengths, pieces, winners, make_graph, point, sha, save)
from search import sample


def pilot():
    manifest=old.read(DATA/"environment.json")
    assert old.file_hash(old.Path(native._lib._name))==manifest["backend_sha256"]
    assert old.file_hash(old.Path(native.__file__))==manifest["module_sha256"]
    assert native._lib.mml_version().decode()==manifest["engine"]
    for f,h in manifest["source_hashes"].items():
        assert old.file_hash(REPO/"pending/python-compact"/f)==h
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
    records=[]
    for case in [*CFG["cohorts"],"har_stride2"]:
        x,ids,_,graph,stats=make_graph(case,20)
        ref=DATA/case
        spec=old.read(ref/"members.json")
        members=old.CACHE/spec["file"]
        if not members.exists():
            print(case,"no V1 matrix, full regeneration requested")
            continue
        assert old.file_hash(members)==spec["sha256"]
        matrix=np.load(members,mmap_mode="r")
        candidates=pd.read_csv(ref/"candidates.csv")
        d=cdist(x,x)
        for g in (2,10,50,100):
            row=candidates.loc[(candidates.n_clusters-g).abs().idxmin()]
            z=matrix[row.matrix_row]
            start=perf_counter()
            db,status=db_score(x,z)
            elapsed=perf_counter()-start
            refdb=davies_bouldin_score(x,z)
            groups=[x[z==i] for i in np.unique(z)]
            centers=np.array([a.mean(axis=0) for a in groups])
            scatter=np.array([np.linalg.norm(a-c,axis=1).mean() for a,c in zip(groups,centers)])
            dist=cdist(centers,centers)
            np.fill_diagonal(dist,np.inf)
            direct=((scatter[:,None]+scatter)/dist).max(axis=1).mean()
            assert status=="ok" and abs(db-direct)<1e-12 and abs(db-refdb)<1e-7
            s=silhouette_score(d,z,metric="precomputed")
            assert abs(s-row.silhouette)<1e-12
            records.append(dict(dataset=case,clusters=int(row.n_clusters),db_seconds=elapsed,
                direct_error=abs(db-direct),db_abs_error=abs(db-refdb),silhouette_abs_error=abs(s-row.silhouette)))
        for r in [F(0),F(1),F(1,2)]:
            z,_=point(graph,ids,20,r)
            assert len(z)==len(ids)
    save(pd.DataFrame(records),OUT/"logs/pilot.csv")
    print("Pilot passed",len(records),"checks")
if __name__=="__main__":
    pilot()
