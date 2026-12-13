# Monitor a Simple Louvain run

To observe an invocation, create an empty writable directory, set `MML_ENGINEERING_DIR` to it, and call MML normally. An unset variable disables the native recorder. Use a fresh directory for each long run.

For a Linux full-path run, bind the R process to the allocated compute CPUs with `taskset`. Set `workers=10L`, `max_clusters=Inf`, `r_max=Inf` in `EnumerateLouvain`, and limit BLAS/OpenMP to one thread. Give R and its two monitor processes one common container memory budget. Start the monitor in the same PID namespace, with affinity permitting both of its reserved CPUs. Replace each list with the physical CPUs allocated to the job.

```sh
python3 mml_watch.py watch --pid "$R_PID" --compute-cpus "$COMPUTE_CPUS" --monitor-cpus "$MONITOR_CPUS" --native-dir "$MML_ENGINEERING_DIR" --out "$NEW_MONITOR_DIR" --interval 2
python3 mml_watch.py report --out "$NEW_MONITOR_DIR"
```

The native recorder writes two alternating snapshots in a 2,112-byte file per worker and one for the calling thread. The reader also accepts the 2,048-byte MML1 records from earlier engineering versions. The four MML2 journal counters record refreshed rows, edits applied, prior positive groups, and temporary new destinations. The monitor reads Linux thread CPU time and per-core activity on one reserved CPU. A separate helper reads the native snapshots on the other reserved CPU. The output includes current status, cumulative counters and a bounded recent sampling history. A reader can inspect the last complete native snapshots and completed samples after an interrupt. These files preserve observations, not the full search state for resuming a calculation.

* **CPU**. Use successive per-thread CPU times to identify actual computation. Affinity and a worker's last CPU indicate where a thread is allowed to run and where it was last scheduled. A monitor CPU can remain mostly idle between samples.
* **Wide arithmetic**. Threshold comparisons count certified word comparisons, exact multiword comparisons and remaining arbitrary-precision comparisons separately. Endpoint comparisons count accepted numerical filters and exact fallbacks, including their cause. Selected exact comparisons record a bit-width bound and a location. Graph width, raw degree visits and executed arbitrary-precision comparisons are separate quantities. Intersection construction and final modularity scoring have stage markers; individual operations in these stages are not exhaustively counted.
* **Memory and scheduling**. Correlate whole-cgroup peak usage, limit events, memory stalls when available, and major page faults with the worker's phase, queue and wait counters. A recorded native allocation failure identifies an allocation problem. A cgroup OOM event identifies a group-level event. Overlap of waiting and memory pressure is an observation that needs investigation. An idle worker can simply be waiting for a branch.
* **Location**. Snapshots include OS thread ID, stage, component, initial interval, current node or progress index and current level size where applicable. Resolution strings of exceptional length are marked as truncated. The ring contains recent samples; cumulative counters summarize earlier work. The output identifies observable events up to the latest published sample.
