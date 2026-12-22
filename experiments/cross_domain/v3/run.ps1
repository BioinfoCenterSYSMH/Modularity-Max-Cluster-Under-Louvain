[CmdletBinding()]
param(
    [ValidateSet('setup','test','smoke','primary','validate-primary','sensitivity','validate-all','recheck','all')]
    [string]$Stage = 'all',
    [string]$V3Home = $env:MML_V3_HOME,
    [string]$V2Home = $env:MML_V2_HOME,
    [string]$Builder,
    [string]$Cxx,
    [string]$Boost,
    [string]$HarArchive,
    [switch]$InstallFromIndex
)
$ErrorActionPreference = 'Stop'
$PSNativeCommandUseErrorActionPreference = $true
$repo = (Resolve-Path -LiteralPath "$PSScriptRoot/../../..").Path
$parent = Split-Path $repo
if (!$V2Home) { $V2Home = Join-Path $parent '.mml-cross-domain' }
if (!$V3Home) { $V3Home = Join-Path $parent '.mml-regression-v3-replay' }
$env:MML_V2_HOME = $V2Home = [IO.Path]::GetFullPath($V2Home)
$env:MML_V3_HOME = $V3Home = [IO.Path]::GetFullPath($V3Home)
if ($V3Home -eq $V2Home -or $V3Home.StartsWith($V2Home.TrimEnd('\')+'\',[StringComparison]::OrdinalIgnoreCase)) {
    throw 'Use a separate V3 home outside the historical evidence folder.'
}
if (!$HarArchive) { $HarArchive = "$V2Home/uci-har.zip" }
if (!$Cxx) { $Cxx = "$V2Home/mingw64/bin/g++.exe" }
if (!$Boost) { $Boost = "$V2Home/boost_1_86_0" }
$py = "$V3Home/venv/Scripts/python.exe"
$env:PYTHONNOUSERSITE = '1'
$env:PYTHONPATH = ''
$env:PYTHONUTF8 = '1'
$env:OMP_NUM_THREADS = $env:OPENBLAS_NUM_THREADS = $env:MKL_NUM_THREADS = $env:NUMEXPR_NUM_THREADS = '1'
$env:TEMP = $env:TMP = "$V3Home/tmp"
$env:MPLCONFIGDIR = "$V3Home/mpl"
$env:PIP_DISABLE_PIP_VERSION_CHECK = '1'
Push-Location -LiteralPath $PSScriptRoot
try {
    if ($Stage -eq 'setup') {
        if (Test-Path -LiteralPath $V3Home) { throw 'Setup requires a new directory. Resume with all or a named stage.' }
        $cfg = Get-Content -Raw configs/design.json | ConvertFrom-Json
        git -C $repo diff --exit-code $cfg.source_commit -- python MML/DESCRIPTION
        New-Item -ItemType Directory -Path "$V3Home/build","$V3Home/tmp","$V3Home/data","$V3Home/cache","$V3Home/reference" | Out-Null
        git -C $repo -c core.autocrlf=false archive --format=zip --output="$V3Home/reference/lf.zip" $cfg.reference experiments/cross_domain
        Expand-Archive -LiteralPath "$V3Home/reference/lf.zip" -DestinationPath "$V3Home/reference/lf"
        Copy-Item -LiteralPath $HarArchive -Destination "$V3Home/data/uci-har.zip"
        $ref = Get-Content -Raw "$V3Home/reference/lf/experiments/cross_domain/results/environment.json" | ConvertFrom-Json
        if ((Get-FileHash "$V3Home/data/uci-har.zip").Hash -ne $ref.archives_sha256.'uci-har.zip') { throw 'HAR SHA-256 mismatch' }
        tar -xf "$V3Home/data/uci-har.zip" -C "$V3Home/data" 'UCI HAR Dataset.zip'
        py -3.12 -m venv "$V3Home/venv"
        if ($InstallFromIndex) {
            & $py -I -m pip install -r requirements.txt
        } else {
            & $py -I scripts/offline_deps.py
        }
        if (!$Builder) {
            $Builder = $py
            & $py -I -m pip install 'setuptools==84.2.1' 'wheel==0.48.0'
        }
        $env:CXX = (Get-Command $Cxx -CommandType Application).Source
        $env:BOOST_INCLUDEDIR = (Resolve-Path -LiteralPath $Boost).Path
        $env:PATH = (Split-Path $env:CXX)+';'+$env:PATH
        Copy-Item -LiteralPath "$repo/python" -Destination "$V3Home/build/python" -Recurse
        & $Builder -I -c 'import sys,setuptools,wheel; print(sys.executable,sys.version,setuptools.__version__,wheel.__version__)' |
            Set-Content "$V3Home/build/builder.txt"
        & $Builder -I -m pip wheel --no-index --no-build-isolation --no-deps --wheel-dir "$V3Home/build" "$V3Home/build/python" 2>&1 |
            Tee-Object -FilePath "$V3Home/build/wheel.log"
        $wheel = (Get-ChildItem "$V3Home/build/mml_clustering*.whl").FullName
        & $py -I -m pip install --no-index --no-deps $wheel
        & $py -I -m pip check
        & ./scripts/build_point.ps1 -Cxx $env:CXX -Boost $env:BOOST_INCLUDEDIR -V3Home $V3Home
        return
    }
    if (!(Test-Path -LiteralPath $py)) { throw "Run setup for $V3Home first." }
    if ($Stage -in @('test','all')) {
        New-Item -ItemType Directory -Force -Path "$V3Home/run/logs" | Out-Null
        $stamp = [DateTime]::UtcNow.ToString('yyyyMMddTHHmmssfffZ')
        & $py -m pytest -q tests ../../../python/tests/test_public.py -p no:cacheprovider -rs 2>&1 |
            Tee-Object -FilePath "$V3Home/run/logs/tests_$stamp.log"
        if ($Stage -eq 'test') { return }
    }
    $stages = @($Stage)
    if ($Stage -eq 'all') {
        $stages = @('smoke','primary','validate-primary','sensitivity','validate-all','recheck')
    }
    & $py -u scripts/run.py @stages 2>&1 | Tee-Object -FilePath "$V3Home/run_history.log" -Append
} finally {
    Pop-Location
}
