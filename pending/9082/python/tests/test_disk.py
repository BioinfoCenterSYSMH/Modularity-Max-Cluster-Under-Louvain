"""Regression tests for resource-aware interval staging and exact assembly."""
import gc
import math
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
import warnings

import numpy as np
import pandas as pd
from scipy import sparse
from mml_clustering import enumerate_louvain, load_example, memory_plan, open_result
from mml_clustering.memory import Supervisor, _Pressure
from mml_clustering._limits import _linux_groups, _combine


def equal(left, right):
    for field in ("partitions","scores","intervals","recommendation"):
        pd.testing.assert_frame_equal(getattr(left,field),getattr(right,field),check_exact=True)
    if left.auto_graph is not None:
        assert right.auto_graph is not None and (left.auto_graph!=right.auto_graph).nnz==0


class Disk(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory(prefix="mml-test-")
        self.folder=Path(self.temp.name)
        self.graph,self.cells,self.k=load_example()

    def tearDown(self):
        gc.collect()
        self.temp.cleanup()

    def check(self,g,**kw):
        reference=enumerate_louvain(g,workers=1,storage="memory",**kw)
        result=enumerate_louvain(g,workers=2,storage="disk",disk_parts=4,output_dir=self.folder,**kw)
        equal(reference,result)
        reopened=open_result(result.settings["disk_directory"])
        equal(result,reopened)
        if len(result.scores):
            v=reopened.partitions["P1"].to_numpy(copy=False)
            self.assertFalse(v.flags.writeable)
            while v is not None and not isinstance(v,np.memmap):
                v=getattr(v,"base",None)
            self.assertIsInstance(v,np.memmap)
        return result

    def test_hesc(self):
        g,n,k=load_example("hesc")
        r=self.check(g,cell_names=n,k=k,max_clusters=math.inf)
        self.assertEqual((len(r.scores),len(r.intervals)),(975,992))
        self.assertTrue(r.settings["memory_plan"]["worker_guards"])
        self.assertGreater(r.settings["search_plan"]["root_threshold_stays"],0)
        self.assertEqual(r.settings["memory_plan"]["parts"],4)

    def test_point_gap_cap_storage(self):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore",UserWarning)
            opts=dict(k=self.k,cell_names=self.cells,split_points=["1/2","45/17"])
            for opt in ({},{"r_max":"45/17"},{"r_max":0},{"max_clusters":3}):
                with self.subTest(**opt):
                    r=self.check(self.graph,**opts,**opt)
                    if not opt:self.assertEqual(r.intervals.query("lower == upper").lower.tolist(),["45/17"])
            self.check(self.graph,weights="stored")
            for cap in (math.inf,1):
                self.check(sparse.csr_matrix((3,3)),max_clusters=cap)

    def test_history(self):
        g=self.graph
        opts=dict(output_dir=self.folder,workers=2)
        a=enumerate_louvain(g,storage="disk",disk_parts=5,**opts)
        hist=[a.settings["memory_plan"]]
        b=enumerate_louvain(g,history=hist,**opts)
        equal(a,b)
        self.assertEqual(b.settings["memory_plan"]["selection"],"fastest_measured")
        self.assertEqual(b.settings["search_plan"]["disk_strategy"],"observed_tile_cost")
        c=enumerate_louvain(g,history=hist,max_clusters=3,**opts)
        self.assertEqual(c.settings["memory_plan"]["history_runs"],0)
        d=enumerate_louvain(g,history=hist,storage="memory",**opts)
        self.assertEqual(d.settings["storage"],"memory")
        equal(a,d)

    def test_failed_initial_and_split(self):
        ref=enumerate_louvain(self.graph,workers=1)
        native=Supervisor.invoke
        failed=[]
        def pressure(s,ex,folder,req):
            mode=req.get("task","full")
            if mode=="full" or (mode=="tile" and "tile" not in failed):
                failed.append(mode)
                raise _Pressure("test fixture")
            return native(s,ex,folder,req)
        with patch.object(Supervisor,"invoke",pressure), self.assertWarns(RuntimeWarning):
            r=enumerate_louvain(self.graph,workers=1,disk_parts=2,output_dir=self.folder)
        equal(ref,r)
        self.assertEqual(failed,["full","tile"])
        self.assertEqual(r.settings["memory_plan"]["retries"],2)
        self.assertEqual(r.settings["storage"],"disk")

    def test_planner(self):
        n=1000
        a=memory_plan(n,45159,workers=3,expected_partitions=10,memory_limit_mb=128)
        b=memory_plan(n,45159,workers=3,expected_partitions=10**6,memory_limit_mb=128)
        self.assertEqual(a["storage"],"memory")
        self.assertEqual(b["storage"],"disk")
        self.assertTrue(b["alerts"])
        self.assertLessEqual(a["workers"],a["cpu_limit"])
        with self.assertRaisesRegex(ValueError,"Simple"):
            enumerate_louvain(self.graph,louvain_engine="seurat",storage="disk")
        with warnings.catch_warnings():
            warnings.simplefilter("ignore",RuntimeWarning)
            with self.assertRaises(MemoryError):
                enumerate_louvain(self.graph,memory_limit_mb=1)
        with self.assertWarns(RuntimeWarning):
            r=enumerate_louvain(self.graph,workers=2,memory_limit_mb=128,
                                expected_partitions=10**6,disk_parts=3,output_dir=self.folder)
        self.assertEqual(r.settings["storage"],"disk")
        equal(r,enumerate_louvain(self.graph,workers=1))

    def test_cgroup_parent_and_cpu_quota(self):
        fake={"/proc/self/cgroup":"0::/top/job",
              "/proc/self/mountinfo":"30 27 0:26 / /cgroup rw - cgroup2 cgroup rw",
              "/cgroup/top/memory.max":"200000000","/cgroup/top/memory.current":"50000000",
              "/cgroup/top/job/memory.max":"max","/cgroup/top/job/cpu.max":"250000 100000"}
        out=_combine(dict(physical_available_bytes=10**10,affinity_count=8,cgroups=list(_linux_groups(fake.get))))
        self.assertEqual(out["available_bytes"],150000000)
        self.assertEqual(out["logical_cpus"],2)


if __name__=="__main__":
    unittest.main()
