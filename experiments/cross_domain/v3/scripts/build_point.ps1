param(
    [string]$Cxx = $env:CXX,
    [string]$Boost = $env:BOOST_INCLUDEDIR,
    [string]$V3Home = $env:MML_V3_HOME
)
$ErrorActionPreference = 'Stop'
$repo = (Resolve-Path -LiteralPath "$PSScriptRoot/../../../..").Path
$native = Join-Path $repo 'python/native'
if (!$V3Home) { $V3Home = Join-Path (Split-Path $repo) '.mml-regression-v3' }
if (!$Cxx) { $Cxx = 'g++.exe' }
$compiler = (Get-Command $Cxx -CommandType Application).Source
$build = Join-Path $V3Home 'build'
New-Item -ItemType Directory -Force -Path $build | Out-Null
$dest = Join-Path $build 'mml-point.exe'
$source = Join-Path $PSScriptRoot 'point.cpp'
$started = [DateTime]::UtcNow
$log = Join-Path $build ("point_build_" + $started.ToString('yyyyMMddTHHmmssfffZ') + '.log')
$env:PATH = (Split-Path $compiler) + ';' + $env:PATH
$flags = @('-std=c++17','-O2','-pthread','-DBOOST_ALL_NO_LIB','-static','-s',
           '-Wl,--no-insert-timestamp','-I',$native)
if ($Boost) { $flags += @('-I',(Resolve-Path -LiteralPath $Boost).Path) }
$flags += @($source,"$native/path.cpp",'-o',$dest)
$version = & $compiler --version
$version | Set-Content -LiteralPath $log
@($compiler) + $flags | Add-Content -LiteralPath $log
& $compiler @flags 2>&1 | Tee-Object -FilePath $log -Append
if ($LASTEXITCODE -ne 0) { throw "Point build failed. See $log" }
$inputs = @{}
Get-ChildItem -File -LiteralPath $native | ForEach-Object {
    $inputs[$_.Name] = (Get-FileHash -LiteralPath $_.FullName).Hash.ToLowerInvariant()
}
$record = [ordered]@{
    started_utc = $started.ToString('o')
    finished_utc = [DateTime]::UtcNow.ToString('o')
    compiler = $compiler
    version = $version[0]
    arguments = $flags
    log = $log
    commit = (git -C $repo rev-parse HEAD)
    native_sha256 = $inputs
    adapter_sha256 = (Get-FileHash -LiteralPath $source).Hash.ToLowerInvariant()
    binary = $dest
    sha256 = (Get-FileHash -LiteralPath $dest).Hash.ToLowerInvariant()
}
$record | ConvertTo-Json -Depth 4 | Set-Content -LiteralPath "$build/point_build.json" -Encoding utf8
Write-Output "Built $dest ($($record.sha256))"
