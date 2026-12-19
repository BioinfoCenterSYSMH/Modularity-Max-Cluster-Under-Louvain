"""Scheduling can only change the order and storage of exact computations."""
import sys
import math
import tempfile
import copy
import warnings
import gc
import unittest
from unittest.mock import patch
from fractions import Fraction
import numpy as np
import pandas as pd
from mml_clustering import enumerate_louvain, load_example, memory_plan
from mml_clustering.memory import Supervisor
from mml_clustering._rational import rational,as_text,exact_score


class Policy(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory(prefix="mml-policy-")
        self.g,self.names,self.k=load_example()
        self.opt={"k":self.k,"workers":2,"output_dir":self.temp.name,"cell_names":self.names}

    def tearDown(self):
        gc.collect()
        self.temp.cleanup()

    def same(self,a,b):
        for f in ("partitions","intervals","scores","recommendation"):
            pd.testing.assert_frame_equal(getattr(a,f),getattr(b,f),check_exact=True)

    def test_finite_scenario(self):
        with patch("mml_clustering.memory.snapshot",return_value={
            "available_bytes":64*2**30,"logical_cpus":8,"sources":{"bounds_bytes":{}}}):
            p=lambda **opts:memory_plan(20000,773743,workers=4,memory_limit_mb=2048,**opts)
            self.assertEqual(p(r_max=0)["scenario_partitions"],1)
            self.assertEqual(p(r_max="1/1")["scenario_partitions"],1100)
            self.assertEqual(p(r_max="1e0")["storage"],"memory")
            self.assertEqual(p(r_max=1)["workers"],4)
            self.assertEqual(p()["storage"],"disk")
            self.assertEqual(p(r_max=1,louvain_engine="seurat")["scenario_partitions"],100000)
            self.assertEqual(p(r_max=1,expected_partitions=500000)["storage"],"disk")
            self.assertEqual(p(r_max="1e10000")["scenario_partitions"],p()["scenario_partitions"])
            self.assertEqual(p(r_max="1e-10000")["scenario_partitions"],715)
            self.assertEqual(as_text(rational("000045/0017")),"45/17")
            self.assertEqual(rational(as_text(rational("1e-10000"))),Fraction(1,10**10000))
            for bad in ("1/0","-1e-6","1e999999999","2e-10001","nan"):
                with self.assertRaises(ValueError):p(r_max=bad)

    def test_forecast_never_truncates(self):
        ref=enumerate_louvain(self.g,**self.opt)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore",RuntimeWarning)
            for count in (0,1,10**6):
                trial=enumerate_louvain(self.g,**self.opt,expected_partitions=count,memory_limit_mb=128,disk_parts=4)
                self.same(ref,trial)

    def test_history_respects_contract(self):
        a=enumerate_louvain(self.g,**self.opt)
        record=a.settings["memory_plan"]
        incompatible=[]
        for key,v in (("storage","bad"),("engine","seurat"),("actual_workers",10**6),
                      ("elapsed_seconds",float("nan")),("observed_extra_bytes",0),
                      ("planner_version","unknown"),("n_edges",1),("runs",[])):
            incompatible.append(dict(record,**{key:v}))
        b=enumerate_louvain(self.g,**self.opt,history=incompatible)
        self.same(a,b)
        self.assertEqual(b.settings["memory_plan"]["history_runs"],0)
        low=enumerate_louvain(self.g,**self.opt,memory_limit_mb=128,
                              history=[dict(record,observed_extra_bytes=130*2**20)])
        self.assertEqual(low.settings["memory_plan"]["selection"],"estimated")
        self.same(a,low)
        d=enumerate_louvain(self.g,**self.opt,storage="disk",history=[record])
        self.assertEqual(d.settings["storage"],"disk")
        self.same(a,d)

    def test_exact_endpoint(self):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore",UserWarning)
            opts=dict(self.opt,split_points=["0","1/2","45/17","90/34"],r_max="045/017")
            a=enumerate_louvain(self.g,**opts)
            b=enumerate_louvain(self.g,**opts,storage="disk",disk_parts=3)
            self.same(a,b)
            self.assertEqual(b.intervals.iloc[-1]["lower"],"45/17")
            self.assertTrue(b.intervals.iloc[-1]["lower_closed"])
            self.assertTrue(b.intervals.iloc[-1]["upper_closed"])

    def test_tight_estimate_and_feedback(self):
        p=memory_plan(1000,45159,memory_limit_mb=64,workers=2)
        self.assertEqual(p["storage"],"disk")
        self.assertLess(p["parts"],32)
        sup=Supervisor(128)
        p.update(workers_requested=4,estimated_graph=35*2**20,estimated_per_worker=20*2**20)
        with patch.object(sup,"limits",return_value=(80*2**20,4,None)):
            self.assertEqual(sup.choose(p),1)
            sup.last_fit=(21*2**20,1)
            sup.tile_peak=21*2**20
            self.assertEqual(sup.choose(p),2)
            sup.last_fit=(24*2**20,2)
            sup.tile_peak=24*2**20
            self.assertEqual(sup.choose(p),3)
            sup.pressure(2)
            self.assertEqual(sup.choose(p),1)

    def test_tile_memory_pressure(self):
        a=enumerate_louvain(self.g,**self.opt)
        real=Supervisor.invoke
        attempts=[]
        def run(s,exe,folder,req):
            if req.get("task")=="tile":
                attempts.append(req["workers"])
                if len(attempts)==1:raise MemoryError("simulated worker pressure")
            return real(s,exe,folder,req)
        with patch.object(Supervisor,"invoke",run):
            b=enumerate_louvain(self.g,**self.opt,storage="disk",disk_parts=4)
        self.assertTrue(all(w==1 for w in attempts[1:]))
        self.assertEqual(b.settings["memory_plan"]["retries"],1)
        self.same(a,b)

    def test_decimal_and_fraction_limits(self):
        before=getattr(sys,"get_int_max_str_digits",lambda:None)()
        with warnings.catch_warnings():
            warnings.simplefilter("ignore",UserWarning)
            for end in ("1e-5000","1e5000",Fraction(1,10**5000)):
                options=dict(self.opt,r_max=end)
                a=enumerate_louvain(self.g,**options)
                b=enumerate_louvain(self.g,storage="disk",disk_parts=3,**options)
                self.same(a,b)
                self.assertEqual(rational(b.intervals.upper.iloc[-1]),rational(end))
        self.assertEqual(exact_score("-1"+"0"*5000+"/"+"3"+"0"*5000),Fraction(-1,3))
        self.assertEqual(before,getattr(sys,"get_int_max_str_digits",lambda:None)())

    def test_neighbours_that_round_to_one_double(self):
        q=Fraction(45,17)
        eps=Fraction(1,10**100)
        self.assertEqual(float(q-eps),float(q+eps))
        opts=dict(self.opt,split_points=[q+eps,q,q-eps,q,0])
        with warnings.catch_warnings():
            warnings.simplefilter("ignore",UserWarning)
            for high,has_point in ((q-eps,False),(q,True),(q+eps,True)):
                a=enumerate_louvain(self.g,r_max=high,**self.opt)
                b=enumerate_louvain(self.g,r_max=high,storage="disk",disk_parts=2,**opts)
                self.same(a,b)
                d=b.intervals
                self.assertEqual(bool(((d.lower=="45/17")&(d.upper=="45/17")).any()),has_point)

    def test_corrupt_tile_history_is_ignored(self):
        a=enumerate_louvain(self.g,storage="disk",disk_parts=5,**self.opt)
        invalid=[]
        for field,value in (("lower","1/0"),("lower","-1"),("upper","1e9999999999"),
                            ("seconds",float("nan")),("columns",-1),("peak_rss",2**62)):
            r=copy.deepcopy(a.settings["memory_plan"])
            r["runs"][1][field]=value
            invalid.append(r)
        b=enumerate_louvain(self.g,storage="disk",history=invalid,**self.opt)
        self.same(a,b)
        self.assertEqual(b.settings["memory_plan"]["history_runs"],0)
        self.assertEqual(b.settings["search_plan"]["disk_strategy"],"thresholds_and_width")
