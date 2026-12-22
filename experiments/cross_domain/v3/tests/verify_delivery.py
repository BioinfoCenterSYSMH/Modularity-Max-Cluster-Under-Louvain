"""Independent cross-checks for the complete V3 deliverable, including the optional arms."""
import sys
from pathlib import Path
from xml.etree import ElementTree
import numpy as np
import pandas as pd
from PIL import Image
from sklearn.metrics import silhouette_score, davies_bouldin_score
from scipy.spatial.distance import cdist
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
from base import (OUT, CACHE, CFG, F, METRICS, SCOPE, old, csv, save, sha,
                  path_dir, case_id)



def verify():
    main=csv(OUT/"criterion_selection.csv")
    choices=main[main.eligibility==SCOPE]
    coverage=csv(OUT/"coverage_summary.csv")
    gaps=csv(OUT/"ari_gap_decomposition.csv")
    upper=csv(OUT/"oracle_ari.csv")
    graph=csv(OUT/"graph_sensitivity.csv")
    inputs=csv(OUT/"validation_summary.csv")
    assert len(coverage)==16 and len(graph)==6 and len(inputs)==11
    assert (inputs.status=="PASS").all() and len(gaps)==len(main)
    assert np.allclose(gaps.search_gap+gaps.selection_gap,gaps.total_gap,atol=5e-16,rtol=0)
    assert (gaps[["selection_gap","search_gap","total_gap"]]>=0).all().all()
    assert all(F(r.search_exact)+F(r.selection_exact)==F(r.total_exact) for r in gaps.itertuples())
    assert not choices.query("criterion=='longest' and method not in ['window','halfline']").shape[0]
    assert (choices.n_clusters.between(*CFG["eligibility"])).all()
    records=[]
    for key,group in choices.groupby("key"):
        m=path_dir(key)
        info=old.read(m/"manifest.json")
        p=csv(m/"candidates.csv").set_index("partition")
        mat=np.load(CACHE/key/"members.npy",mmap_mode="r")
        case=info["dataset"]
        g=info["graph"]
        assert len(p)==len(set(p.sha256))==len(mat)
        assert g["n"]==mat.shape[1] and info["max_clusters"]==g["n"]
        assert info["settings"]["max_clusters"]=="Inf" and info["settings"]["weight_model"]=="jaccard"
        assert (info["settings"]["r_max"],info["settings"]["effective_r_max"])==("Inf","Inf")
        assert info["settings"]["workers"]==CFG["workers"]
        pieces=old.parse_intervals(csv(m/"intervals.csv"))
        assert p.at[pieces[-1][-1],"n_clusters"]==g["n"]
        eligible=p.n_clusters.between(*CFG["eligibility"])
        assert eligible.sum()==info["eligible"]
        if not info["seed"]:
            assert (p.db_status[eligible]=="ok").all()
            x,ids,_=old.features(case)
            if case=="har" and info["k"]==20:
                winner=group.query("method=='halfline' and criterion=='silhouette'").iloc[0]
                pred=mat[p.at[winner.partition,"matrix_row"]]
                table=pd.crosstab(old.har_file("test/y_test.txt",int)[ids],pred)
                src=csv(OUT/"figure_source_data/c.csv")
                np.testing.assert_array_equal(table.to_numpy(),src.pivot(index="activity_id",columns="cluster",values="count").to_numpy())
            d=cdist(x,x)
            db_errors=[]
            sil_errors=[]
            for r in group.drop_duplicates("partition").itertuples():
                z=mat[p.at[r.partition,"matrix_row"]]
                assert sha(z)==r.sha256
                db_errors.append(abs(davies_bouldin_score(x,z)-float(p.at[r.partition,"davies_bouldin"])))
                sil_errors.append(abs(silhouette_score(d,z,metric="precomputed")-float(p.at[r.partition,"silhouette"])))
            assert max(db_errors)<1e-7 and max(sil_errors)<1e-12
        pool_table=csv(OUT/"blind"/key/"pools.csv")
        labels=csv(OUT/"posthoc"/(key+".csv")).set_index("partition")
        for method,sel in group.groupby("method"):
            pool=pool_table[pool_table.method==method].partition
            valid=p.loc[pool]
            valid=valid[valid.n_clusters.between(*CFG["eligibility"])]
            oracle=upper.query("key==@key and method==@method and eligibility==@SCOPE")
            best=max(F(v) for v in labels.loc[valid.index,"ari_exact"])
            assert {i for i,v in labels.loc[valid.index,"ari_exact"].items() if F(v)==best}==set(oracle.partition)
            for r in sel.itertuples():
                assert r.eligible==len(valid)
                if r.criterion=="modularity":
                    assert F(r.exact_value)==max(F(q) for q in valid.modularity_exact)
                elif r.criterion=="silhouette":
                    assert r.value==max(map(float,valid.silhouette))
                elif r.criterion=="davies_bouldin":
                    assert r.value==min(map(float,valid.davies_bouldin))
                else:
                    # Recompute the maximum by scanning raw segments and extending runs.
                    limit=F(6) if method=="window" else None
                    maxima={}
                    prev=None
                    for l,u,lc,uc,part in pieces:
                        if limit is not None and (l>limit or (l==limit and not lc)):
                            break
                        if part!=prev:
                            start=l
                        prev=part
                        if part not in valid.index:
                            continue
                        assert u is not None
                        w=(u if limit is None else min(u,limit))-start
                        maxima[part]=max(maxima.get(part,F(0)),w)
                    assert F(r.exact_value)==max(maxima.values())==maxima[r.partition]
        records.append(dict(key=key,paths_verified=True,oracle_optima=True,criterion_directions=True,
                           sklearn_db_winner_max_error=max(db_errors) if not info["seed"] else None,
                           sklearn_silhouette_winner_max_error=max(sil_errors) if not info["seed"] else None))
    for case in CFG["cohorts"]:
        for b in CFG["adaptive_budgets"]:
            path=OUT/"queries"/f"{case}_adaptive_{b}.csv"
            trace=csv(path)
            assert len(trace)<=b
            assert trace.equals(csv(OUT/"queries"/f"{case}_adaptive_601.csv").iloc[:len(trace)])
    for name in ["Supplementary_Figure_Sx",*"abcd"]:
        basename=name if len(name)>1 else "panel_"+name
        path=OUT/"figures"/basename
        assert path.with_suffix(".pdf").read_bytes().startswith(b"%PDF")
        ElementTree.parse(path.with_suffix(".svg"))
        with Image.open(path.with_suffix(".png")) as im:
            assert im.info["dpi"][0]>599 and im.width>2100
            im.verify()
    for name,expected in [("a",12),("b",10),("c",12),("d",6)]:
        assert len(csv(OUT/"figure_source_data"/(name+".csv")))==expected
    for name in ["a","b"]:
        assert len(csv(OUT/"tables"/f"Table_Sx_{name}.csv"))==8
    save(pd.DataFrame(records),OUT/"logs/delivery_checks.csv")
    print("Verified",len(records),"paths,",len(main),"selections,",inputs.verified_queries.sum(),"independent samples")


if __name__=="__main__":
    verify()
