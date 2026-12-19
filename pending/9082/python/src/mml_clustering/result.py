"""Tabular MML output. Exact fractions and interval endpoints are strings."""
from dataclasses import dataclass
import json
import numpy as np
import pandas as pd


@dataclass
class MMLResult:
    partitions: pd.DataFrame
    intervals: pd.DataFrame
    scores: pd.DataFrame
    recommendation: pd.DataFrame
    settings: dict
    auto_graph: object = None
    raw: dict | None = None
    queries: pd.DataFrame | None = None
    query_idents: pd.DataFrame | None = None

    def store(self, adata, key="mml"):
        """Store results in AnnData.uns[key], including H5AD-compatible tables."""
        if list(adata.obs_names) != self.partitions["cell"].tolist():
            raise ValueError("AnnData cell identities and order must match this result")
        def h5table(frame):
            copy = frame.copy(deep=False)
            copy.index = pd.Index([str(i) for i in frame.index], dtype=object)
            for col in frame:
                if pd.api.types.is_object_dtype(copy[col]) or pd.api.types.is_string_dtype(copy[col]):
                    copy[col] = pd.Categorical(frame[col])
            return copy
        output = {k:h5table(getattr(self,k)) for k in ("partitions","intervals","scores","recommendation")}
        output["settings_json"] = json.dumps(self.settings,ensure_ascii=False,allow_nan=False)
        if self.auto_graph is not None:
            output["auto_graph"] = self.auto_graph
        if self.raw is not None:
            output["raw"] = {k:h5table(v) for k,v in self.raw.items()}
            output["queries"] = h5table(self.queries)
            output["query_idents"] = h5table(self.query_idents)
        adata.uns[key] = output


def read_matrix(folder, meta):
    rows, cols = meta["rows"], meta["cols"]
    return np.fromfile(folder/meta["file"], dtype=np.int32).reshape((rows,cols),order="F")


def memberships(names, matrix, prefix, sizes=None):
    ids = [f"{prefix}{i+1}" for i in range(matrix.shape[1])]
    frame = pd.DataFrame(matrix,index=names,columns=ids,copy=False)
    frame.insert(0,"cell",names)
    return frame, ids, matrix.max(axis=0) if sizes is None else np.asarray(sizes,dtype=np.int32)


def references(column, ids):
    return [None if i is None else ids[i-1] for i in column]


def domains(record, ids, sizes):
    frame = pd.DataFrame(record,columns=["partition","lower","upper","lower_closed","upper_closed"])
    ix = frame["partition"].to_numpy(dtype=np.intp)-1
    frame["partition"] = [ids[i] for i in ix]
    frame["lower_closed"] = frame["lower_closed"].astype(bool)
    frame["upper_closed"] = frame["upper_closed"].astype(bool)
    frame["n_clusters"] = sizes[ix]
    return frame


def unique_names(names):
    occupied = set(names) | {"cell"}
    seen = {"cell"}
    out = []
    for x in names:
        candidate = x
        if candidate in seen:
            i = 1
            while f"{x}.{i}" in occupied:
                i += 1
            candidate = f"{x}.{i}"
            occupied.add(candidate)
        seen.add(candidate)
        out.append(candidate)
    return out


def result_tables(folder, record, names, settings, projected, headers, request):
    info=record["membership"]
    if "cluster_counts" in record and info["cols"]:
        mat=np.memmap(folder/info["file"],mode="r",shape=(info["rows"],info["cols"]),dtype=np.int32,order="F")
    else:
        mat=read_matrix(folder,info)
    parts, ids, sizes = memberships(names,mat,"P",record.get("cluster_counts"))
    intervals = domains(record["intervals"],ids,sizes)
    scores = pd.DataFrame(record["scores"],columns=["modularity","modularity_exact","is_max"])
    scores["modularity"] = np.asarray(scores["modularity"], dtype=float)
    scores["is_max"] = pd.array(scores["is_max"], dtype="boolean")
    scores.insert(0,"n_clusters",sizes)
    scores.insert(0,"partition",ids)
    rec_cols = ["status","recommended_resolution","recommended_resolution_numeric","partition",
                "infimum","representative_resolution","representative_partition"]
    rec = pd.DataFrame(record["recommendation"],columns=rec_cols)
    rec["recommended_resolution_numeric"] = np.asarray(rec["recommended_resolution_numeric"],dtype=float)
    for col in ("partition","representative_partition"):
        rec[col] = references(record["recommendation"][col],ids)
    result = MMLResult(parts,intervals,scores,rec,settings,projected)
    if "raw" in record:
        raw = record["raw"]
        parts, raw_ids, sizes = memberships(names,read_matrix(folder,raw["membership"]),"Raw")
        result.raw = {"partitions":parts, "intervals":domains(raw["intervals"],raw_ids,sizes)}
        q = record["queries"]
        queries = pd.DataFrame(q,columns=["resolution","status","raw_partition","partition"])
        queries["partition"] = references(q["partition"],ids)
        queries["raw_partition"] = references(q["raw_partition"],raw_ids)
        if headers is None:
            headers = [f"{settings['graph']}_res.{r}" for r in request["queries"]]
        headers = unique_names(headers)
        queries["cluster_name"] = headers
        result.queries = queries
        labels = read_matrix(folder,record["query_idents"])
        levels = np.arange(len(names)) + (request["algorithm"]==4)
        labels_map = np.asarray([None] + [str(x) for x in levels] + ["singleton"], dtype=object)
        cols = {"cell":names}
        for j,key in enumerate(headers):
            v = labels[:,j]
            cols[key] = labels_map[np.where(v==np.iinfo(np.int32).min,0,v+1)]
        result.query_idents = pd.DataFrame(cols,index=names)
    return result
