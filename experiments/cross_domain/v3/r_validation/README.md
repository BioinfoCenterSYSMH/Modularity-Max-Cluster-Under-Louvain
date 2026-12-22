# Exact R and Python paths on the V3 graphs

[Validation report](R_CROSS_IMPLEMENTATION_VALIDATION.md) · [Check ledger](results/validation_summary.csv) · [Run manifest](results/run_manifest.json) · [Independent replay](results/replay/byte_comparison.csv)

This supplement tests deterministic Simple Louvain on the two original-order, k = 20 graphs. The R process receives graph inputs only. Both full and restricted paths are enumerated from scratch. Only after the four R runs finish does a separate process open the Python paths or generate fresh Python paths.

## Inspect the stored evidence

From this directory, use Python 3.12 to verify file digests, the per-partition match tables and the exported R record counts. This offline check requires only the standard library. A fresh enumeration is needed to inspect the underlying membership vectors.

```powershell
py -3.12 -B scripts/verify_results.py
```

## Reproduce without historical caches

Use PowerShell 7 on x64 Windows and a full Git checkout containing this directory, the V3 parent commit `0df2da0f0fdad60b06be0ff14ae8c2a84562108d` and tag `v0.3.1.9080`. Fetch the tag if needed. Run the commands here. Use a new working directory outside the repository. The recorded machine used R 4.6.2, CPython 3.12.7, WinLibs GCC 14.2.0 (UCRT POSIX) and Boost 1.86.0. Adjust paths to the local compiler, headers and R executable. See [runtime versions](results/r_session_info.txt) and the [dependency pins](../requirements.txt).

```powershell
$root = Join-Path $HOME 'mml-r-cross-check'
New-Item -ItemType Directory -Path $root -ErrorAction Stop
$lib = Join-Path $root 'library'
New-Item -ItemType Directory -Path $lib
$r = 'C:\Program Files\R\R-4.6.2\bin\x64\Rscript.exe'
$zip = Join-Path $root 'MML_0.3.1.9080.zip'
$url = 'https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/releases/download/v0.3.1.9080'
Invoke-WebRequest "$url/MML_0.3.1.9080.zip" -OutFile $zip
if ((Get-FileHash -LiteralPath $zip).Hash -ne 'cf1cf579a6dd0a93386726f3a2842a20a0da1796f1ebdb96779addc429aff3ef') { throw 'Wrong release archive' }
$env:R_LIBS_USER = $lib
& $r --vanilla -e 'install.packages(c("Matrix","SeuratObject","Rcpp","parallelly","digest","filelock","withr","jsonlite"), repos="https://cloud.r-project.org", lib=Sys.getenv("R_LIBS_USER"), type="binary")'
& $r --vanilla -e 'install.packages(commandArgs(TRUE)[1], repos=NULL, lib=Sys.getenv("R_LIBS_USER"), type="win.binary")' $zip

$venv = Join-Path $root 'venv'
py -3.12 -m venv $venv
$py = Join-Path $venv 'Scripts/python.exe'
& $py -m pip install -r ../requirements.txt
$env:CXX = 'C:\mingw64\bin\g++.exe'
$env:BOOST_INCLUDEDIR = 'C:\boost_1_86_0'
git diff --exit-code 2483410daa53d1ca23625c5baee610152559d36a -- ../../../../python
if ($LASTEXITCODE -ne 0) { throw 'Use the pinned Python source' }
& $py -m pip install --no-deps ../../../../python
& $py -B -m pytest -q -p no:cacheprovider tests
```

The R binary must match every file in the release ZIP, including the active DLL. Changes to CRAN dependencies can affect the environment. Use the versions recorded in the manifest when reconstructing the original environment. SeuratObject supplies the container. The full Seurat package is optional. No Seurat clustering or preprocessing is run.

```powershell
$run = Join-Path $root 'run'
$params = @{ Python=$py; Rscript=$r; Library=$lib; ReleaseZip=$zip; Workers=4 }
.\run.ps1 @params -Work $run
& $py -B scripts/verify_results.py (Join-Path $run 'comparison/results')
```

The default run uses scikit-learn's bundled Digits and downloads the [official UCI HAR archive](https://archive.ics.uci.edu/static/public/240/human+activity+recognition+using+smartphones.zip). Supply `-HarZip <path>` to use a local copy of the outer or inner archive. Data, source, row, neighbor and graph digests must match the committed V3 fingerprints. The recorded cache-free replay used the outer archive. Each run includes the synthetic smoke test. Use `-SmokeOnly` with a separate unused work directory to run just that test.

With no local supplements, the driver regenerates B using the installed Python library after R finishes. The comparisons involving A are marked NOT VERIFIED in that mode. The [replay ledger](results/replay/validation_summary.csv) illustrates the distinction. The original V2 files are unnecessary for the primary R versus Python checks.

## Compare archived Python paths

Optionally set `-V3Home` to a completed [V3 workspace](../README.md) to verify its graph caches and consume its authenticated Python matrices, full candidate tables and independent windows. Set `-V2Home` for the direct historical comparison. The Git object database must then contain [fd5785f](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/tree/fd5785f388fa3a618cfd72321fe0d2d4fdeb34e2/experiments/cross_domain/v2). For each key `digits_k20` and `har_k20`, supply the following files under the respective homes.

| Home | Required files |
|---|---|
| V3 | `data/uci-har.zip` or `-HarZip`, `cache/<key>/{neighbors.npy,snn.npz,members.npy,window.npy}`, `run/paths/<key>/candidates.csv` |
| V2 | `v2/5265aefa31d7/<key>/members.npy`, `v2-verified/paths/<key>/candidates.csv` |

V2 regeneration must use the historical checkout in a separate directory. Use its original full-path matrices and candidate tables only if they match the committed V2 manifest digests. The validator checks all supplied supplements. It never substitutes fresh Python outputs for an unavailable historical matrix.

```powershell
$primary = Join-Path $root 'primary'
.\run.ps1 @params -Work $primary -V3Home $v3 -V2Home $v2
```

Set `$v3` and `$v2` to your local paths first. Graph interchange files, the verified Seurat object, complete R results, matrices and logs stay under `-Work`. The default comparison output is `<Work>/comparison/results`. Existing work and comparison directories are protected. To repeat only comparison after four successful R calls, use an unused stage directory. To collect the two runs as in this archive, use the optional bundle command.

```powershell
$stage = Join-Path $root 'archive-comparison'
.\run.ps1 -Python $py -Work $primary -CompareOnly -Stage $stage -V3Home $v3 -V2Home $v2
& $py -B scripts/bundle.py --work $primary --stage $stage --replay-stage (Join-Path $run 'comparison') --out (Join-Path $root 'public-tables')
```

The optional byte comparison records the worker binary digest as well as the scientific outputs. A different compiler may produce a different executable even when every partition agrees. The primary comparison uses exact memberships and rational supports. Timing, filesystem paths and session metadata vary by run.

## Table conventions

A denotes V2 Python, B denotes V3 Python and C denotes R. The left side of each pair is the reference. `clip` means exact intersection of a full path with the closed window. `halfline` ends at positive infinity. `window` includes both 0 and 6. The files in [details](results/details/) join each pair by a canonical membership digest. The reported equality uses the complete vectors. Each [R export](results/paths/) contains exact rational text and Boolean endpoint flags, cluster counts, row indices, Q₁ and search settings. Preserve the text fields when importing them. Large matrices, downloaded packages, binaries and Seurat objects stay outside Git.
