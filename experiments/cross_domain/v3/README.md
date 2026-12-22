# Cross-domain regression for Supplementary Fig. 7

This directory records the local rerun of deterministic Simple Louvain on Digits and the official UCI HAR test cohort. The frozen design comes from [V2 at fd5785f](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/tree/fd5785f388fa3a618cfd72321fe0d2d4fdeb34e2/experiments/cross_domain/v2). The tested MML source is [2483410](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/tree/2483410daa53d1ca23625c5baee610152559d36a/python).

- [Validation report](REGRESSION_VALIDATION.md) covers methodology, comparisons and limits.
- [Partition comparisons](results/partition_comparison.csv) and [exact resolution sets](results/interval_comparison.csv) cover all 11 full paths and both closed windows.
- [Panel source data](results/figure_source_data/) and [supplementary tables](results/tables/) contain the scientific results.
- [Machine-readable checks](results/regression_summary.csv) distinguish PASS, FAIL and NOT VERIFIED. [Run metadata](results/run_manifest.json) identifies the production environment, source and binaries.

## Reproduce on Windows

Use PowerShell 7 in this directory with Git, CPython 3.12, a C++17 MinGW-w64 compiler and Boost headers. The recorded build used WinLibs GCC 14.2.0 (UCRT POSIX) and Boost 1.86.0. The Git object database must contain both pinned commits and the release tag. A shallow or main-only clone may need the historical branch and tags fetched first. Keep the current Python source unchanged.

The following commands assume access to the authenticated V2 supplements described below. Set the paths for your machine. The example uses a dedicated build environment and a separate runtime environment. The build environment can be prepared offline if the required packages are already available.

```powershell
$env:MML_V2_HOME = Join-Path $HOME '.mml-cross-domain'
$env:MML_V3_HOME = Join-Path $HOME '.mml-regression-v3-replay'
$buildEnv = Join-Path $HOME '.mml-wheel-builder'
py -3.12 -m venv $buildEnv
$builder = Join-Path $buildEnv 'Scripts/python.exe'
& $builder -m pip install setuptools==84.2.1 wheel==0.48.0
.\run.ps1 setup -Builder $builder
.\run.ps1 all
```

`setup` requires an unused output directory. The offline route checks hashed package files against their installed distribution records, copies only the 24 pinned non-MML packages, then builds both executables locally. It never imports the historical binding. Supply `-InstallFromIndex` to install the pins with pip on another system. Without `-Builder`, setup installs the two build packages in the new environment. Supply `-Cxx`, `-Boost` and `-HarArchive` to override the default locations under the historical home. The outer [UCI HAR archive](https://archive.ics.uci.edu/static/public/240/human+activity+recognition+using+smartphones.zip) must match the archived hash. Digits is bundled with scikit-learn 1.7.2.

For staged execution replace `all` with the following sequence.

```powershell
.\run.ps1 test
.\run.ps1 smoke
.\run.ps1 primary
.\run.ps1 validate-primary
.\run.ps1 sensitivity
.\run.ps1 validate-all
.\run.ps1 recheck
```

The first validation freezes the two primary choices before evaluation. The second freezes the complete analysis and rebuilds the tables and figures. Search sees only the graph and answers to its own point queries. The full analysis reads reference labels for ARI and composition only after verifying the blind selections. Each validation writes a snapshot under the run directory. A failing scientific comparison preserves evidence and stops automatic progression for diagnosis.

## Evidence and recovery

All generated output goes under `MML_V3_HOME`. The checked-in results are a curated copy of the production run. In the published manifest, `MML_V2_HOME`, `MML_V3_HOME`, `REPO` and `BUILDER` stand for the two data directories, the source checkout and the wheel builder. The manifest retains checksums for locally regenerated files, including figures and per-candidate tables that are omitted from Git. The commands leave the checked-in results untouched.

| Location | Contents |
|---|---|
| `build/` and `venv/` | Copied MML sources, local wheel, compiler logs, single-point executable, installed public worker and environment |
| `data/` and `reference/lf/` | Verified HAR archives and a Git extraction with automatic line-ending conversion disabled |
| `run/paths/<key>/` | Vertex order, exact intervals, candidate scores, probes and manifest. Each primary graph has a separate `window/` subdirectory |
| `cache/<key>/` | Canonical integer memberships in original sample order, nearest neighbors, unpermuted weighted graph and per-partition comparison rows |
| `run/queries/`, `run/blind/`, `run/posthoc/` | Ordered search traces, frozen selections and pools, exact ARIs |
| `run/primary/`, `run/final/`, `run/logs/` | Primary and combined snapshots, retry history, errors, test and timing records |
| `run/figure_source_data/`, `run/tables/`, `run/figures/` | Rebuilt panels a–d, both supplementary tables and the original V2 plot layout |

Repeat the interrupted stage in the same home. Each completed query policy and graph task is a checkpoint. An interrupted native call restarts. The launcher retries a failed job once and appends both attempts to the log. A changed source, binary, data fingerprint or runtime requires a fresh home. `recheck` authenticates the saved outputs, repeats the delivery checks and reruns the comparisons. It leaves the original measured path and query timings intact.

Git alone does not contain the complete V2 member matrices. The local evidence comprises `v2/5265aefa31d7/<key>/members.npy`, `v2-verified/paths/<key>/candidates.csv`, `v2-verified/blind/<key>/pools.csv` and `v2-verified/posthoc/<key>.csv` under `MML_V2_HOME`. The committed manifests authenticate the first three. The comparator checks the post hoc ARIs against the authenticated members and labels. Optional direct graph and Digits archive checks use `intermediates/` and the historical scikit-learn data file. Missing evidence results in NOT VERIFIED for the corresponding checks. To regenerate private V2 artifacts, follow the pinned V2 instructions in a separate checkout and home, then provide those files in the layout above. Never copy them into the V3 computation cache.

The default path and query settings are in [design.json](configs/design.json). See [point.cpp](scripts/point.cpp) and [point.py](scripts/point.py) for the independent point interface. The two [path](scripts/compare_paths.py) and [scientific](scripts/compare_science.py) comparators are separate from the sampling and selection code.
