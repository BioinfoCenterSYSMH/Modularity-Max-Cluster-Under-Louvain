"""Check frozen artifacts, replay endpoints of an independent closed-window MML run, and time scoring of each grid pool."""
from fractions import Fraction
from time import perf_counter

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.spatial.distance import cdist
import mml_native
from common import CACHE, GRIDS, RESULT, canonical, digest, dump, features, file_hash, parse_intervals, query_grid, read, silhouette


def audit(case):
    out=RESULT/case
    for name,sha in read(out/"blind_freeze.json")["files"].items():
        assert file_hash(out/name)==sha
    members=read(out/"members.json")
    matrix_path=CACHE/members["file"]
    assert file_hash(matrix_path)==members["sha256"]
    matrix=np.load(matrix_path,mmap_mode="r")
    scores=pd.read_csv(out/"candidates.csv").set_index("partition")
    for row in scores.itertuples():
        assert digest(matrix[row.matrix_row],"<i4")==row.sha256
    query=pd.read_csv(out/"replay.csv",dtype={"r":str})
    independent=pd.read_csv(out/"independent_grid.csv",dtype={"r":str})
    pd.testing.assert_frame_equal(query,independent[query.columns])
    sel=pd.read_csv(out/"selection.csv").set_index(["method","criterion"])
    assert len(query)==670
    x,ids,_=features(case)
    graph=sparse.load_npz(matrix_path.parent/"snn.npz")
    start=perf_counter()
    window=mml_native.enumerate_louvain(graph,k=20,weights="jaccard",cell_names=list(map(str,ids)),workers=4,
                                          max_clusters=None,lower="0",r_max="6",split_points="auto")
    window_seconds=perf_counter()-start
    assert window.partitions.cell.tolist()==list(map(str,ids))
    segments=parse_intervals(pd.read_csv(out/"intervals.csv",dtype={"lower":str,"upper":str},keep_default_na=False))
    limited=[(Fraction(r.lower),Fraction(r.upper),r.lower_closed,r.upper_closed,r.partition)
             for r in window.intervals.itertuples()]
    assert limited[0][0]==0 and limited[0][2] and limited[-1][1]==6 and limited[-1][3]
    by_hash={row.sha256:row.Index for row in scores.itertuples() if row.Index==row.representative}
    mapping={}
    for p in window.scores.partition:
        vec=canonical(window.partitions[p])
        main=by_hash[digest(vec,"<i4")]
        assert np.array_equal(matrix[scores.at[main,"matrix_row"]],vec)
        assert scores.at[main,"modularity_exact"]==window.scores.set_index("partition").at[p,"modularity_exact"]
        mapping[p]=main
    ends=sorted({v for segment in segments+limited for v in segment[:2] if v is not None and 0<=v<=6})
    probes=sorted(set(ends)|{(a+b)/2 for a,b in zip(ends,ends[1:])})
    full_answers=query_grid(segments,probes)
    window_answers=query_grid(limited,probes)
    assert [scores.at[p,"representative"] for p in full_answers]==[mapping[p] for p in window_answers]
    focal=pd.read_csv(out/"focal.csv")["index"].to_numpy()
    start=perf_counter()
    distances=cdist(x,x[focal],"euclidean")
    distance_s=perf_counter()-start
    rows=[]
    for method in [*GRIDS,"window"]:
        pool=set(mapping.values()) if method=="window" else set(query.loc[query.method==method,"partition"])
        eligible=sorted(p for p in pool if np.isfinite(scores.at[p,"silhouette"]))
        start=perf_counter()
        values=[silhouette(distances,focal,matrix[scores.at[p,"matrix_row"]]) for p in eligible]
        elapsed=perf_counter()-start
        assert np.allclose(values,scores.loc[eligible,"silhouette"],rtol=0,atol=2e-15)
        best=min(zip(values,eligible),key=lambda v:(-v[0],scores.at[v[1],"sha256"]))[1]
        assert best==sel.at[(method,"silhouette"),"partition"]
        rows.append(dict(method=method,eligible=len(eligible),silhouette_seconds=elapsed))
    pd.DataFrame(rows).to_csv(out/"pool_scoring_cost.csv",index=False)
    dump(out/"audit.json",dict(full_halfline_intervals=len(segments),isolated_full=sum(s[0]==s[1] for s in segments),
        isolated_window=sum(s[0]==s[1] and s[0]<=6 for s in segments),closed_window_intervals=len(limited),
        boundaries_and_interiors_verified=len(probes),window_unique=len(set(mapping.values())),
        independent_point_matches=len(query),closed_window_call_s=window_seconds,closed_window_settings=window.settings,
        distance_matrix_seconds=distance_s,persistent_intermediate_bytes=sum(p.stat().st_size for p in matrix_path.parent.iterdir() if p.is_file())))

if __name__=="__main__":
    import sys
    for cohort in sys.argv[1:]:
        audit(cohort)
