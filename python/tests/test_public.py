import ast
import codeop
import gzip
import csv
import hashlib
import json
import math
import re
from importlib.metadata import version
from pathlib import Path
import tempfile
import unittest
import warnings

import numpy as np
import pandas as pd
from scipy import sparse
from mml_clustering import __version__, enumerate_louvain, load_example, verify_example


def reference(name):
    with gzip.open(Path(__file__).with_name(name + ".json.gz"), "rt", encoding="utf8") as f:
        return json.load(f)


class Tutorial(unittest.TestCase):
    def test_interactive_blocks(self):
        examples = Path(__file__).resolve().parents[2] / "docs" / "examples"
        if not examples.is_dir():
            self.skipTest("The standalone Python distribution omits the repository tutorials")
        script = (examples / "first-run.py").read_text(encoding="utf-8")
        for name in ("python.md", "python.zh-CN.md"):
            with self.subTest(tutorial=name):
                text = (examples / name).read_text(encoding="utf-8")
                blocks = re.findall(r"^```python\n(.*?)^```$", text, re.MULTILINE | re.DOTALL)
                self.assertEqual(ast.dump(ast.parse("\n".join(blocks))), ast.dump(ast.parse(script)))
                # A script can parse even if a pasted block is missing a blank line after an if.
                for i, block in enumerate(blocks, 1):
                    pending = []
                    for line in block.splitlines() + [""]:
                        pending.append(line)
                        if codeop.compile_command("\n".join(pending), f"{name} block {i}") is not None:
                            pending.clear()
                    self.assertFalse(pending, f"Incomplete input in {name} block {i}")


class PublicAPI(unittest.TestCase):
    def test_package_version(self):
        self.assertEqual(__version__, version("mml-clustering"))
        graph, cells, k = load_example()
        for engine in ("simple", "seurat"):
            with self.subTest(engine=engine):
                result = enumerate_louvain(graph, cell_names=cells, k=k, louvain_engine=engine)
                self.assertEqual(result.settings["package_version"], __version__)

    def test_builtin_references(self):
        with Path(__file__).with_name("planner-from-r.tsv").open(encoding="utf-8-sig") as file:
            expected = list(csv.DictReader(file, delimiter="\t"))
        self.assertEqual([row["example"] for row in expected], ["ten_cells", "hesc"])
        for row in expected:
            name = row["example"]
            result=verify_example(name,workers=4)
            self.assertEqual((len(result.scores),len(result.intervals)),
                             (int(row["partitions"]),int(row["intervals"])))
            plan=result.settings["search_plan"]
            for field in ("root_threshold_stays","root_multicell_stays"):
                self.assertIs(type(plan[field]), int)
                self.assertGreaterEqual(plan[field],0)
            initial = plan["initial_plan"]
            self.assertEqual(initial["requested"],"auto")
            worker_count = plan["effective_workers"]
            if worker_count == int(row["workers"]):
                self.assertEqual(initial["strategy"], row["strategy"])
                self.assertEqual(",".join(initial["split_points"]), row["cuts"])
                self.assertEqual(initial["sampled_edges"], int(row["sampled_edges"]))
                self.assertEqual(initial["eligible_events"], int(row["eligible_events"]))
                self.assertEqual(",".join(map(str, initial["events_per_interval"])), row["buckets"])
            scheduler = plan["scheduler"]
            self.assertEqual(sum(scheduler["root_jobs"]), len(initial["split_points"])+1)
            self.assertEqual(len(scheduler["worker_busy_seconds"]), worker_count)
            self.assertTrue(all(0 <= s <= scheduler["pool_wall_seconds"] for s in scheduler["worker_busy_seconds"]))
            numeric=result.recommendation["recommended_resolution_numeric"].to_numpy(dtype="<f8").tobytes()
            self.assertEqual(hashlib.sha256(numeric).hexdigest(),row["recommendation_numeric_sha256"])
        graph,cells,k = load_example("hesc")
        self.assertEqual(len(enumerate_louvain(graph,cell_names=cells,k=k).scores),303)

    def test_manual_and_dynamic_schedules(self):
        graph,cells,k = load_example("ten_cells")
        opts = dict(cell_names=cells, k=k, max_clusters=math.inf)
        serial = enumerate_louvain(graph, workers=1, **opts)
        for cuts, expected in ((None, []), ([], []), (["1/2","45/17"], ["1/2","45/17"])):
            actual = enumerate_louvain(graph, workers=4, split_points=cuts, **opts)
            self.assertEqual(actual.settings["search_plan"]["initial_plan"]["requested"], "manual")
            self.assertEqual(actual.settings["split_points"], expected)
            for field in ("partitions", "scores", "intervals", "recommendation"):
                pd.testing.assert_frame_equal(getattr(actual,field), getattr(serial,field),check_exact=True)
        seurat = enumerate_louvain(graph, workers=2, louvain_engine="seurat", **opts)
        self.assertEqual(seurat.settings["split_points"], ["1/2","1","2"])

    def test_seurat_paths_and_queries(self):
        graph,cells,k=load_example()
        cases=reference("ten_seurat")
        for algorithm in (1,2,4):
            for group in (True,False):
                ref=cases[f"seurat_{algorithm}_{str(group).upper()}"]
                ctl=dict(algorithm=algorithm,n_start=2,n_iter=3,random_seed=3,group_singletons=group,
                         resolution=["0","1/2","1","2","3"],modularity_fxn=2 if algorithm==2 else 1)
                with self.subTest(algorithm=algorithm,group=group), self.assertWarns(UserWarning):
                    r=enumerate_louvain(graph,graph="RNA_snn",cell_names=cells,k=k,workers=2,
                                        max_clusters=6,r_max=2,louvain_engine="seurat",seurat_control=ctl)
                    for frame, key in ((r.partitions,"labels"),(r.raw["partitions"],"raw")):
                        np.testing.assert_array_equal(frame.iloc[:,1:],ref[key])
                    for frame,key in ((r.intervals,"intervals"),(r.raw["intervals"],"raw_intervals"),
                                      (r.scores,"scores"),(r.recommendation,"recommendation"),
                                      (r.queries,"queries"),(r.query_idents,"query_idents")):
                        for col,expected in ref[key].items():
                            if col in ("modularity","recommended_resolution_numeric"):
                                np.testing.assert_array_equal(frame[col],expected)
                            else:
                                observed = [None if pd.isna(value) else value for value in frame[col]]
                                self.assertEqual(observed,expected)

    def test_auto_projection(self):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore",UserWarning)
            for row in reference("projection"):
                x=np.array([float.fromhex(v) for v in row["raw_hex"]])
                n=math.ceil((1+math.sqrt(1+8*len(x)))/2)
                j,i=np.tril_indices(n,-1)
                i,j=i[:len(x)],j[:len(x)]
                g=sparse.csr_matrix((np.r_[x,x],(np.r_[i,j],np.r_[j,i])),shape=(n,n))
                r=enumerate_louvain(g,k=row["supplied"],workers=1,r_max=0)
                meta=r.settings["auto_weights"]
                self.assertEqual((meta["k_used"],meta["selection"]),(row["k"],row["selection"]))
                t=np.array(row["codes"])
                np.testing.assert_array_equal(np.asarray(r.auto_graph[i,j]).ravel(),t/(2*row["k"]-t))

    def test_input_and_boundary_cases(self):
        graph,cells,k=load_example()
        s=enumerate_louvain(graph,cell_names=cells,k=k,workers=1,seurat_control={"algorithm":"ignored"})
        with self.assertWarns(UserWarning):
            point=enumerate_louvain(graph,r_max="45/17",split_points=["45/17"],weights="jaccard",k=k)
        self.assertEqual(point.intervals.iloc[-1]["upper"],"45/17")
        self.assertTrue(point.intervals.iloc[-1]["upper_closed"])
        self.assertEqual(s.intervals.query("lower == upper")["lower"].tolist(),["45/17"])
        edges=sparse.csr_matrix([[0,.36],[.36,0]])
        r=enumerate_louvain(edges,weights="stored")
        self.assertEqual(r.settings["weight_model"],"stored")
        with self.assertRaises(ValueError):
            enumerate_louvain(edges,weights="jaccard",k=2)
        with self.assertRaises(ValueError):
            enumerate_louvain([[0,1],[0,0]])
        with self.assertRaises(ValueError):
            enumerate_louvain(graph,louvain_engine="seurat",seurat_control={"algorithm":3})
        empty=enumerate_louvain(sparse.csr_matrix((3,3)),max_clusters=1)
        self.assertTrue(empty.scores.empty)
        self.assertEqual(empty.recommendation.iloc[0]["status"],"no_eligible_partition")
        zero=enumerate_louvain(sparse.csr_matrix((3,3)))
        self.assertTrue(pd.isna(zero.scores.iloc[0]["modularity"]))
        self.assertEqual(zero.recommendation.iloc[0]["status"],"undefined_modularity")

    def test_anndata_roundtrip(self):
        try:
            import anndata as ad
        except ImportError:
            self.skipTest("Optional AnnData dependency")
        graph,cells,k=load_example()
        a=ad.AnnData(X=sparse.csr_matrix((len(cells),1)),obs=pd.DataFrame(index=cells))
        a.obsp["RNA_snn"]=graph
        r=enumerate_louvain(a,k=k,louvain_engine="seurat",seurat_control={"n_iter":2,"n_start":1})
        r.store(a)
        with tempfile.TemporaryDirectory() as d:
            file=Path(d)/"result.h5ad"
            a.write_h5ad(file)
            restored=ad.read_h5ad(file).uns["mml"]
            self.assertEqual(list(restored["intervals"]["lower"]),r.intervals["lower"].tolist())
            np.testing.assert_array_equal(restored["partitions"].iloc[:,1:],r.partitions.iloc[:,1:])
            self.assertEqual(list(restored["scores"]["modularity_exact"]),r.scores["modularity_exact"].tolist())
            settings = json.loads(restored["settings_json"])
            self.assertEqual(settings["k_used"], k)
            self.assertEqual(settings["package_version"], __version__)


if __name__=="__main__":
    unittest.main()
