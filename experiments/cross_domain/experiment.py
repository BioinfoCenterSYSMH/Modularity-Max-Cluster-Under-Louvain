"""Run one cohort. Labels are first scored after blind_selection.csv is persisted."""
from __future__ import annotations
import hashlib
import sys
from fractions import Fraction
from time import perf_counter

import mml_native
import numpy as np
import pandas as pd
from scipy import sparse
from sklearn.datasets import load_digits
from sklearn.metrics import adjusted_rand_score

from common import (CACHE, GRIDS, RESULT, build_graph, canonical, digest, dump, features, file_hash,
                    har_file, parse_intervals, query_grid, reachable, scoring_plan, silhouette)


def run(case):
    out = RESULT / case
    bulky = CACHE / "intermediates" / case
    out.mkdir(parents=True, exist_ok=True)
    bulky.mkdir(parents=True, exist_ok=True)
    def log(stage):
        print(stage, flush=True)
        (out / "stage.txt").write_text(stage+"\n",encoding="utf-8")

    log("load features")
    x, ids, meta = features(case)
    names = list(map(str, ids))
    times = {}
    t = perf_counter()
    graph, neighbors, stats = build_graph(x, ids)
    times["graph_build_check"] = perf_counter()-t
    dump(out/"graph.json", {**stats, **meta})
    sparse.save_npz(bulky/"snn.npz",graph)
    np.save(bulky/"neighbors.npy", neighbors)
    pd.DataFrame({"sample_id":ids}).to_csv(out/"rows.csv",index=False)
    log("silhouette pilot")
    t = perf_counter()
    d, focal, plan = scoring_plan(x)
    times["distance_and_pilot"] = perf_counter()-t
    dump(out/"scoring_plan.json",plan)
    pd.DataFrame({"index":focal,"sample_id":ids[focal]}).to_csv(out/"focal.csv",index=False)

    log("complete MML path")
    opts = dict(weights="jaccard", k=20, cell_names=names, max_clusters=None, split_points="auto")
    t = perf_counter()
    result = mml_native.enumerate_louvain(graph, **opts, workers=4, lower="0", r_max="Inf")
    times["mml_call"]=perf_counter()-t
    st=result.settings
    assert st["weights"]=="jaccard" and st["k"]==20 and st["max_clusters"] is None
    assert (st["lower"],st["upper"],st["workers_requested"])==("0","Inf",4)
    dump(out/"mml_settings.json",st)
    assert result.partitions.cell.tolist()==names
    result.intervals.to_csv(out/"intervals.csv",index=False)
    result.recommendation.to_csv(out/"native_recommendation.csv",index=False)

    log("index memberships")
    t=perf_counter()
    segments=parse_intervals(result.intervals)
    scores=result.scores.set_index("partition")
    matrix=np.lib.format.open_memmap(bulky/"members.npy",mode="w+",dtype="<i4",shape=(len(scores),len(x)))
    representatives={}
    alias={}
    hashes=[]
    for j,p in enumerate(scores.index):
        z=canonical(result.partitions[p])
        assert z.max()+1==scores.at[p,"n_clusters"]
        matrix[j]=z
        h=digest(z,"<i4")
        first=representatives.setdefault(h,j)
        assert np.array_equal(matrix[first],z)
        alias[p]=scores.index[first]
        hashes.append(h)
    scores["sha256"]=hashes
    scores["matrix_row"]=np.arange(len(scores))
    matrix.flush()
    dump(out/"members.json",dict(file="intermediates/"+case+"/members.npy",shape=list(matrix.shape),
         dtype="<i4",order="C",sha256=file_hash(bulky/"members.npy"),index="candidates.csv: matrix_row"))
    del result
    times["index_export_members"]=perf_counter()-t
    unique=list(dict.fromkeys(alias.values()))
    assert set(unique)=={alias[s[-1]] for s in segments}
    log("score candidates")
    t=perf_counter()
    for p in unique:
        z=matrix[scores.at[p,"matrix_row"]]
        scores.at[p,"silhouette"]=silhouette(d,focal,z)
    times["silhouette_all_unique"]=perf_counter()-t
    del d
    for p,q in alias.items():
        if p!=q:
            scores.at[p,"silhouette"]=scores.at[q,"silhouette"]
    scores["representative"]=[alias[p] for p in scores.index]
    scores.to_csv(out/"candidates.csv")
    exact_q={p:Fraction(scores.at[p,"modularity_exact"]) for p in unique}

    log("rational replay and blind selection")
    t=perf_counter()
    queries=[]
    pools={}
    replay={}
    for method,points in GRIDS.items():
        start=perf_counter()
        ids_at=query_grid(segments,points)
        replay[method]=perf_counter()-start
        pools[method]={alias[p] for p in ids_at}
        queries.extend(dict(method=method,r=str(r),partition=alias[p],sha256=scores.at[p,"sha256"])
                       for r,p in zip(points,ids_at))
    window={alias[p] for p in reachable(segments)}
    pools.update(window=window, halfline=set(unique))
    times["grid_replay_sum"]=sum(replay.values())
    pd.DataFrame(queries).to_csv(out/"replay.csv",index=False)
    coverage=[]
    selected=[]
    for method,pool in pools.items():
        scope=len(unique) if method=="halfline" else len(window)
        valid=[p for p in pool if np.isfinite(scores.at[p,"silhouette"])]
        coverage.append(dict(method=method,queries=len(GRIDS.get(method,[])) or None,
                             candidates=len(pool),denominator=scope,missed=scope-len(pool),coverage=len(pool)/scope,
                             silhouette_eligible=len(valid),replay_s=replay.get(method)))
        for metric,eligible in (("silhouette",valid),("modularity",pool)):
            def selection_key(p):
                score=scores.at[p,"silhouette"] if metric=="silhouette" else exact_q[p]
                return (-score,scores.at[p,"sha256"])
            best=min(eligible,key=selection_key)
            selected.append(dict(method=method,criterion=metric,partition=best,**scores.loc[best,
                ["sha256","n_clusters","silhouette","modularity","modularity_exact"]].to_dict()))
    pd.DataFrame(coverage).to_csv(out/"coverage.csv",index=False)
    blind=pd.DataFrame(selected)
    blind.to_csv(out/"blind_selection.csv",index=False)
    dump(out/"blind_freeze.json",dict(files={f:file_hash(out/f) for f in (
        "graph.json","rows.csv","scoring_plan.json","focal.csv","intervals.csv","candidates.csv","blind_selection.csv")}))
    times["replay_and_select_export"]=perf_counter()-t
    dump(out/"timings.json",times)

    log("post hoc labels")
    t=perf_counter()
    if case=="digits":
        y=load_digits().target[ids]
        external={"digit":y}
    else:
        y=har_file("test/y_test.txt",int)[ids]
        external={"activity":y, "subject":har_file("test/subject_test.txt",int)[ids]}
    for col,labels in external.items():
        scores["ari_"+col]=[adjusted_rand_score(labels,matrix[j]) for j in range(len(scores))]
    ari_cols=["ari_"+s for s in external]
    scores[ari_cols].to_csv(out/"posthoc_candidates.csv")
    blind.join(scores[ari_cols],on="partition").to_csv(out/"selection.csv",index=False)
    main_ari=ari_cols[0]
    oracle=[]
    for method,pool in pools.items():
        p=min(pool,key=lambda p:(-scores.at[p,main_ari],scores.at[p,"sha256"]))
        oracle.append(dict(method=method,partition=p,**scores.loc[p,["n_clusters","sha256",*ari_cols]].to_dict()))
    pd.DataFrame(oracle).to_csv(out/"oracle.csv",index=False)
    chosen=blind[blind.criterion=="silhouette"].set_index("method").partition
    for p in dict.fromkeys(blind.partition):
        z=matrix[scores.at[p,"matrix_row"]]
        for name,labels in external.items():
            pd.crosstab(pd.Series(labels,name=name),pd.Series(z,name="cluster")).to_csv(out/f"composition_{name}_{p}.csv")
    if case=="digits":
        examples=[]
        for method in GRIDS:
            for scope in ("window","halfline"):
                p,q=chosen[method],chosen[scope]
                if p==q:
                    continue
                a,b=(matrix[scores.at[i,"matrix_row"]] for i in (p,q))
                changed=[j for j in range(len(ids)) if not np.array_equal(a==a[j],b==b[j])]
                for j in changed[:8]:
                    examples.append(dict(method=method,scope=scope,sample_id=ids[j],digit=y[j],grid_cluster=a[j],
                                         path_cluster=b[j],grid_partition=p,path_partition=q))
        pd.DataFrame(examples,columns=["method","scope","sample_id","digit","grid_cluster","path_cluster",
                                      "grid_partition","path_partition"]).to_csv(out/"image_examples.csv",index=False)
    times["posthoc_ari_and_composition"]=perf_counter()-t
    dump(out/"timings.json",times)

    log("independent grids")
    independent=[]
    indexed={(q["method"],q["r"]):q["partition"] for q in queries}
    for method,points in GRIDS.items():
        for r in points:
            start=perf_counter()
            single=mml_native.enumerate_louvain(graph,**opts,workers=1,lower=str(r),r_max=str(r))
            seconds=perf_counter()-start
            assert len(single.scores)==1 and single.partitions.cell.tolist()==names
            p=indexed[method,str(r)]
            v=canonical(single.partitions.P1)
            assert np.array_equal(v,matrix[scores.at[p,"matrix_row"]]), (method,r,p)
            assert Fraction(single.scores.loc[0,"modularity_exact"])==exact_q[p]
            independent.append(dict(method=method,r=str(r),partition=p,sha256=digest(v,"<i4"),seconds=seconds,
                                    workers=single.settings["workers_used"]))
        pd.DataFrame(independent).to_csv(out/"independent_grid.csv",index=False)
    times["independent_grid_calls"]={m:sum(q["seconds"] for q in independent if q["method"]==m) for m in GRIDS}
    dump(out/"timings.json",times)
    log("complete")


if __name__=="__main__":
    run(sys.argv[1])
