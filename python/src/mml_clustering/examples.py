import gzip
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from scipy import sparse

from .core import enumerate_louvain


def load_example(name="ten_cells"):
    """Return (CSR adjacency, ordered cell names, construction k)."""
    if name not in ("ten_cells","hesc"):
        raise ValueError("Select ten_cells or hesc")
    with np.load(Path(__file__).with_name("data")/(name+".npz"),allow_pickle=False) as g:
        i,j,k,overlap = g["i"],g["j"],int(g["k"]),g["overlap"]
        cells = g["cells"].tolist()
        diag = np.arange(len(cells))
        w = overlap/(2*k-overlap)
        graph = sparse.csr_matrix((np.r_[w,w,g["diagonal"]],(np.r_[i,j,diag],np.r_[j,i,diag])),
                                  shape=(len(cells),len(cells)))
    return graph,cells,k


def verify_example(name="ten_cells", *, workers=None):
    """Enumerate and compare every membership, interval, score and recommendation with the frozen R reference."""
    graph,cells,k = load_example(name)
    result = enumerate_louvain(graph,cell_names=cells,k=k,max_clusters=math.inf,workers=workers)
    with gzip.open(Path(__file__).with_name("data")/(name+".json.gz"),"rt",encoding="utf8") as f:
        expected=json.load(f)
    def equal(actual,want,field):
        if actual!=want:
            raise AssertionError(f"{name}: {field} differs from the R reference")
    equal(result.partitions["cell"].tolist(),cells,"cell order")
    labels = result.partitions.iloc[:,1:].to_numpy(dtype="<i4").tobytes(order="F")
    equal(hashlib.sha256(labels).hexdigest(),expected["membership_sha256"],"memberships")
    bits = result.scores["modularity"].to_numpy(dtype="<f8").tobytes()
    equal(hashlib.sha256(bits).hexdigest(),expected["modularity_sha256"],"modularity")
    for field in ("intervals","scores","recommendation"):
        frame = getattr(result,field)
        for key,values in expected[field].items():
            if key=="modularity":
                continue
            if key=="recommended_resolution_numeric":
                np.testing.assert_allclose(frame[key],values,rtol=2e-15,atol=0)
            else:
                equal(frame[key].tolist(),values,field+"."+key)
    return result
