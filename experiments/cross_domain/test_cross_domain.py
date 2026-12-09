import gzip
import hashlib
import json
import os
import runpy
from fractions import Fraction
from pathlib import Path
from time import perf_counter

import mml_native
import numpy as np
import pandas as pd
import pytest
from scipy.spatial.distance import cdist
from sklearn.metrics import silhouette_samples
from common import build_graph, canonical, parse_intervals, query_grid, reachable, silhouette

ROOT = Path(os.environ["MML_SOURCE"]) if "MML_SOURCE" in os.environ else Path(__file__).resolve().parents[2]


def test_boundary_ties_and_all_jaccard_edges():
    ids = np.array([5,2,9,1,7,6])
    x = np.array([[0],[1],[-1],[1],[-1],[3]])
    graph, nn, stats = build_graph(x, ids, k=2)
    assert stats["boundary_tie_rows"] > 0
    assert ids[nn[0]].tolist() == [1,2]
    for i in range(len(x)):
        for j in range(len(x)):
            overlap = len(set(nn[i]) & set(nn[j]))
            assert graph[i,j] == (0 if i==j else overlap/(4-overlap))


def test_membership_and_silhouette():
    z = canonical([6,4,6,4,8,4])
    np.testing.assert_array_equal(z, canonical([0,8,0,8,1,8]))
    x = np.array([[0],[1],[0],[1],[1],[2]])
    d = cdist(x,x)
    expected = silhouette_samples(d,z,metric="precomputed")
    for ids in (np.arange(6), np.array([0,1,4])):
        assert silhouette(np.ascontiguousarray(d[:,ids]),ids,z) == pytest.approx(expected[ids].mean())
    assert np.isnan(silhouette(d,np.arange(6),np.arange(6)))


def test_endpoint_geometry_and_closed_clip():
    df = pd.DataFrame([["a","0","6",True,False],["b","6","6",True,True],
                       ["c","6","Inf",False,False]],columns=["partition","lower","upper","lower_closed","upper_closed"])
    seg = parse_intervals(df)
    assert reachable(seg) == {"a","b"}
    assert query_grid(seg,[Fraction(599,100),Fraction(6),Fraction(601,100)]) == ["a","b","c"]


@pytest.mark.parametrize("fixture", ["ten_cells","hesc"])
def test_upstream_reference(fixture):
    # Adapt the repository's verify_example assertions to the compact C ABI.
    path = ROOT / "python/src/mml_clustering/data"
    with np.load(path / (fixture+".npz"), allow_pickle=False) as data:
        n, k = len(data["cells"]), int(data["k"])
        i,j = data["i"],data["j"]
        names = data["cells"].tolist()
        weight = data["overlap"]/(2*k-data["overlap"])
        from scipy import sparse
        graph = sparse.csr_matrix((np.r_[weight,weight], (np.r_[i,j],np.r_[j,i])),shape=(n,n))
    with gzip.open(path / (fixture+".json.gz"),"rt",encoding="utf8") as f:
        expected=json.load(f)
    run = mml_native.enumerate_louvain(graph, k=k, cell_names=names, workers=4, max_clusters=None)
    assert run.partitions.cell.tolist()==names
    matrix = run.partitions.iloc[:,1:].to_numpy(dtype="<i4")
    assert hashlib.sha256(matrix.tobytes(order="F")).hexdigest()==expected["membership_sha256"]
    for field in ("scores","recommendation","intervals"):
        for key, values in expected[field].items():
            got=getattr(run,field)[key]
            if key == "modularity":
                assert hashlib.sha256(got.to_numpy(dtype="<f8").tobytes()).hexdigest()==expected["modularity_sha256"]
            elif key == "recommended_resolution_numeric":
                np.testing.assert_allclose(got,values,rtol=2e-15,atol=0)
            else:
                assert got.tolist()==values
    if fixture != "ten_cells":
        return
    segments=parse_intervals(run.intervals)
    for point in ("0","1","45/17","6"):
        single=mml_native.enumerate_louvain(graph, k=k, lower=point, r_max=point, workers=1, max_clusters=None)
        assert len(single.scores)==1
        name=query_grid(segments,[Fraction(point)])[0]
        np.testing.assert_array_equal(canonical(single.partitions.P1),canonical(run.partitions[name]))


def test_new_source_example_and_scoring_smoke():
    runpy.run_path(str(ROOT/"pending/python-compact/example_ten.py"),run_name="__main__")
    from common import features, scoring_plan
    x,ids,_ = features("digits")
    x,ids = x[:96],ids[:96]
    graph,_,_ = build_graph(x,ids)
    d,focal,plan = scoring_plan(x)
    out=mml_native.enumerate_louvain(graph, weights="jaccard", k=20, workers=4, max_clusters=None,lower="0",r_max="Inf")
    t=perf_counter()
    scores=[silhouette(d,focal,canonical(out.partitions[p])) for p in out.scores.partition]
    print("Smoke n=96, partitions",len(scores),"silhouette seconds",perf_counter()-t,plan)
    assert np.isfinite(scores).any()


def test_strict_encoding():
    with pytest.raises(ValueError,match="exact Jaccard"):
        mml_native.enumerate_louvain(np.array([[0,.36],[.36,0]]),weights="jaccard",k=2)
