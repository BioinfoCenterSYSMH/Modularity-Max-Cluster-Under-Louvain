[CmdletBinding()]
param(
    [ValidateSet('all','digits','har','har_stride2','plots','test','setup')] [string]$Target='all',
    [string]$Cache='F:\MMLProj\.mml-cross-domain',
    [string]$Results=(Join-Path $PSScriptRoot 'results')
)
$ErrorActionPreference='Stop'
$PSNativeCommandUseErrorActionPreference=$true
$env:MML_SOURCE=(Resolve-Path (Join-Path $PSScriptRoot '../..')).Path
$env:MML_CACHE=[IO.Path]::GetFullPath($Cache)
$env:MML_RESULTS=[IO.Path]::GetFullPath($Results)
$env:OPENBLAS_NUM_THREADS='1'
$env:MKL_NUM_THREADS='1'
$env:OMP_NUM_THREADS='1'
$env:NUMEXPR_NUM_THREADS='1'
$env:PYTHONUTF8='1'
$python=Join-Path $env:MML_CACHE 'venv/Scripts/python.exe'
$source=Join-Path $env:MML_SOURCE 'pending/python-compact'
New-Item -ItemType Directory -Force $env:MML_CACHE,$env:MML_RESULTS | Out-Null

function Get-Archive([string]$Name,[string]$Url,[string]$Sha) {
    $dest=Join-Path $env:MML_CACHE $Name
    if (!(Test-Path -LiteralPath $dest)) { curl.exe -fLsS --retry 2 -o $dest $Url }
    if ((Get-FileHash -LiteralPath $dest).Hash -ne $Sha) {throw "Archive hash mismatch for $Name"}
}

Push-Location -LiteralPath $env:MML_CACHE
try {
    if ($Target -eq 'setup') {
        Get-Archive 'winlibs.zip' 'https://github.com/brechtsanders/winlibs_mingw/releases/download/14.2.0posix-18.1.8-12.0.0-ucrt-r1/winlibs-x86_64-posix-seh-gcc-14.2.0-mingw-w64ucrt-12.0.0-r1.zip' '403380C3C125B5BA565D6B29D1F4AA9E18E6080F048DA97BEE841979D520B4C4'
        Get-Archive 'boost.tar.bz2' 'https://archives.boost.io/release/1.86.0/source/boost_1_86_0.tar.bz2' '1BED88E40401B2CB7A1F76D4BAB499E352FA4D0C5F31C0DBAE64E24D34D7513B'
        Get-Archive 'uci-har.zip' 'https://archive.ics.uci.edu/static/public/240/human+activity+recognition+using+smartphones.zip' 'C00B803081A5C797CD5E4B83700A9810B38D53D9D84E01917E090E1FDBC81031'
        if (!(Test-Path 'mingw64/bin/g++.exe')) {tar -xf winlibs.zip}
        if (!(Test-Path 'boost_1_86_0/boost/version.hpp')) {tar -xf boost.tar.bz2 boost_1_86_0/boost}
        tar -xf uci-har.zip 'UCI HAR Dataset.zip'
        if (!(Test-Path $python)) {py -3.12 -m venv venv}
        & $python -m pip install --only-binary=:all: -r (Join-Path $PSScriptRoot 'requirements.lock.txt')
        & $python -m pip check
        $env:CXX=Join-Path $env:MML_CACHE 'mingw64/bin/g++.exe'
        $env:MML_BOOST_INCLUDE=Join-Path $env:MML_CACHE 'boost_1_86_0'
        $build=Join-Path $env:MML_CACHE 'build/python-compact'
        New-Item -Type Directory -Path $build -Force | Out-Null
        Copy-Item -Path "$source/*" -Destination $build -Recurse -Force
        & $python (Join-Path $build 'rebuild.py')
        Copy-Item -LiteralPath (Join-Path $build 'mml9044.dll'),(Join-Path $build 'mml_native.py') -Destination 'venv/Lib/site-packages' -Force
        & $python -I (Join-Path $PSScriptRoot 'environment.py')
    } elseif ($Target -eq 'test') {
        & $python -I (Join-Path $PSScriptRoot 'environment.py')
        & $python -m pytest -q -s --rootdir $PSScriptRoot --confcutdir $PSScriptRoot (Join-Path $PSScriptRoot 'test_cross_domain.py')
    } else {
        & $python (Join-Path $PSScriptRoot 'run.py') $Target
    }
} finally {
    Pop-Location
}
