from fractions import Fraction
from numbers import Integral, Real
import math
import os

import numpy as np
import pandas as pd
from scipy import sparse
from ._rational import as_text


def integer(x, name, low=1, high=2**31 - 1):
    if isinstance(x, (bool, np.bool_)) or not isinstance(x, Real):
        raise ValueError(f"{name} must be an integer")
    if not isinstance(x, Integral) and (not math.isfinite(x) or int(x) != x):
        raise ValueError(f"{name} must be an integer")
    number = int(x)
    if not low <= number <= high:
        raise ValueError(f"{name} is outside its supported range")
    return number


def limit(x, name, allow_inf=False):
    if isinstance(x, (bool, np.bool_)) or x is None:
        raise ValueError(f"Invalid {name}")
    if isinstance(x, str):
        text = x.strip()
        if allow_inf and text.lower() in ("inf", "+inf", "infinity"):
            return "Inf"
        return text
    if isinstance(x, Fraction):
        return as_text(x)
    if isinstance(x, Integral):
        if int(x).bit_length()>2000:
            return as_text(Fraction(int(x)))
        return str(x)
    if isinstance(x, Real):
        if allow_inf and x == math.inf:
            return "Inf"
        if math.isfinite(x):
            return repr(float(x))
    raise ValueError(f"Invalid {name}; supply a number or an exact fraction string")


def sequence(x):
    if x is None:
        return []
    if isinstance(x, (str, Real)):
        return [x]
    return list(x)


def graph_arrays(data, graph, cell_names):
    if hasattr(data, "obsp") and hasattr(data, "obs_names"):
        if cell_names is not None:
            raise ValueError("AnnData supplies obs_names; omit cell_names")
        if graph is None:
            matches = [key for key in data.obsp if key.lower().endswith("snn")]
            if "RNA_snn" in matches:
                graph = "RNA_snn"
            elif len(matches) == 1:
                graph = matches[0]
            else:
                raise ValueError("Specify the SNN matrix key in adata.obsp using graph=")
        cell_names = data.obs_names
        data = data.obsp[graph]
    if np.iscomplexobj(data):
        raise ValueError("SNN weights must be real")
    g = sparse.csr_matrix(data, dtype=np.float64, copy=True)
    n = g.shape[0]
    if n < 1 or n != g.shape[1] or n >= 2**31:
        raise ValueError("Supply a nonempty square SNN matrix")
    if not np.isfinite(g.data).all() or np.any(g.data < 0):
        raise ValueError("Weights must be finite and nonnegative")
    g.sum_duplicates()
    if not np.isfinite(g.data).all():
        raise ValueError("Summed weights overflow binary64")
    g.eliminate_zeros()
    if (g != g.T).nnz:
        raise ValueError("The SNN graph must be symmetric")
    if cell_names is None:
        names = pd.Index(map(str, range(n)), dtype=object)
    else:
        names = pd.Index(cell_names)
        if names.hasnans:
            raise ValueError("Cell names must be present")
        names = pd.Index(names.astype(str), dtype=object)
    if len(names) != n or not names.is_unique:
        raise ValueError("Supply one unique cell name per graph row")
    edges = sparse.triu(g, k=1, format="coo")
    values, types = np.unique(edges.data, return_inverse=True)
    if len(values) >= 2**31:
        raise ValueError("Too many distinct edge weights")
    return names, (graph or "snn"), edges, values, types, g.diagonal()


def default_workers():
    return min(4, len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else (os.cpu_count() or 1))


def seurat_parameters(control, n, request):
    c = dict(control)
    def pop(primary, alias=None, default=None):
        if alias and alias in c:
            if primary in c:
                raise ValueError(f"Duplicate control {primary}")
            return c.pop(alias)
        return c.pop(primary, default)

    algorithm = c.pop("algorithm", 1)
    if isinstance(algorithm, str):
        algorithm = {"louvain": 1, "leiden": 4}.get(algorithm.lower(), algorithm)
    algorithm = integer(algorithm, "algorithm")
    if algorithm not in (1, 2, 4):
        raise ValueError("Use algorithm 1 or 2 for Louvain, or 4 for Leiden")
    fxn = integer(pop("modularity_fxn", "modularity.fxn", 1), "modularity_fxn", 1, 2)
    group = pop("group_singletons", "group.singletons", True)
    verbose = c.pop("verbose", False)
    if not all(isinstance(x, (bool, np.bool_)) for x in (group, verbose)):
        raise ValueError("group_singletons and verbose must be boolean")
    rs = [limit(x, "resolution") for x in sequence(c.pop("resolution", 0.8))]
    clusters = pop("cluster_name", "cluster.name")
    if clusters is not None:
        clusters = sequence(clusters)
        if len(clusters) != len(rs) or not all(isinstance(s,str) and s for s in clusters):
            raise ValueError("Provide one nonempty cluster name per queried resolution")
    request.update(algorithm=algorithm, fxn=fxn, group=bool(group), queries=rs,
                   starts=integer(pop("n_start", "n.start", 10), "n_start"),
                   iterations=integer(pop("n_iter", "n.iter", 10), "n_iter"),
                   seed=integer(pop("random_seed", "random.seed", 0), "random_seed", -(2**31-1)))
    initial = pop("initial_membership", "initial.membership")
    sizes = pop("node_sizes", "node.sizes")
    method = c.pop("leiden_method", None)
    objective = c.pop("leiden_objective_function", None)
    if algorithm != 4 and any(x is not None for x in (initial,sizes,method,objective)):
        raise ValueError("initial_membership, node_sizes and Leiden settings require algorithm=4")
    if method not in (None, "leidenbase") or objective not in (None,"modularity"):
        raise ValueError("Leiden uses the leidenbase RBConfiguration optimizer")
    temp = pop("temp_file_location", "temp.file.location")
    edge = pop("edge_file_name", "edge.file.name")
    if (temp is not None and not isinstance(temp,str)) or edge not in (None,"") or c.pop("method",None) is not None:
        raise ValueError("Use the supplied graph and select an optimizer with algorithm")
    if c:
        raise ValueError("Unknown Seurat control: " + ", ".join(c))

    def vector(x, high):
        arr = np.asarray(x)
        if arr.shape != (n,) or arr.dtype.kind not in "iuf" or not np.all((arr>=1)&(arr<=high)&(arr==np.floor(arr))):
            raise ValueError("Leiden vectors require one positive integer per graph vertex")
        return arr.astype(np.int32)
    extra = {}
    if algorithm == 4:
        extra["initial"] = np.arange(n,dtype=np.int32) if initial is None else vector(initial,n)-1
        extra["sizes"] = np.ones(n,dtype=np.int32) if sizes is None else vector(sizes,2**31-1)
    return clusters, extra, bool(verbose)
