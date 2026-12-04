# MML 0.3.1.9076 research progress monitor

[中文与详细使用说明](README.zh-CN.md)

This independent build instruments the 9062 Simple engine. It reports three quantities separately: exact covered resolution length, completed initial jobs, and an optional forecast of remaining wall time. All required component paths must cover a point before it counts globally. The lifted endpoint representation retains isolated points and open seams; a missing singleton can leave the length percentage at 100%. The chart also shows mathematically solved ranges, reported active bounds, discovered ranges and unlocated work. A second view uses log(1+r). Worker donation preserves the original job identity. Root closure follows the native join. Completed output requires successful construction of the final object, and optional RDS publication.

```r
remotes::install_github("BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain",
  ref="pending/mml-9048", subdir="pending/9076/MML", upgrade="never")
x <- MML::MMLMonitored(obj, "monitor-run01", graph="RNA_snn", k=20L,
  max_clusters=Inf, workers=4L, save_result=TRUE)
system.file("engineering", package="MML")
```

In a second terminal run `python "<engineering>/mml_watch.py" progress monitor-run01 --every 10 --html coverage.html --json progress.json`. Python 3.9+ is sufficient; psutil adds process resource sampling. Existing Linux sidecars can supply `--status path/to/status.json`. The original Linux watch command remains available. Passing an older 9062 sidecar directory displays its recorded activity and leaves unobserved completion fields empty. For a new run, the reader batches and tails the journal and merges exact ranges in memory. Phase and exact coverage remain available without a forecast.

For prediction, export profiles from at least two completed comparable runs using `--save-profile ref.json --family GROUP`. Concatenate their JSON arrays. Pass `--history profiles.json --family GROUP` to the new run. Choose the same graph preparation, workload and hardware class. The reader additionally checks dates, software version, worker count, caps, domain and size. It estimates wall time from empirical elapsed and remaining times, and native enumeration CPU independently from the charged CPU profiles. Displayed ranges are exploratory empirical ranges. An empty forecast is appropriate for unfamiliar workloads.

Validation used completed 1- and 4-worker runs on HESC, the ten-cell fixture, and two independent 1,000-cell NormalFibro samples. All four result tables matched with monitoring on/off. On the held-out 1,000-cell graph the 4-worker means were 4.675/4.700 s off/on and the 1-worker means 17.285/17.960 s. A separate public 1/10-worker regression, 42 endpoint cases and 608 seam cases also passed. Fifteen completed journals reconstructed full coverage even after removing every root-closure event. Cap exclusions, the zero-length domain, matching components, a saved RDS, and an interrupted call were tested separately.

At 10/20/40/60/80% of true elapsed wall time, historical records from the same data family gave median absolute relative remaining-time error 10.5% and empirical interval coverage 57/60. The held-out fibro graph used different cells. HESC and the smallest fixture used repeated executions. Cross-family transfer missed all 36 issued intervals, so it is disabled in the user interface. A separate chronological baseline using 94 completed eight-worker 9017 runs issued 259/470 forecasts, with median relative error 10.6%. Those logs did not contain per-case internal progress. Current Özel 9062 production jobs have no native interval-closure journal. They were observed read-only.
