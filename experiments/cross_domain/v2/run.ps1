[CmdletBinding()]
param(
    [ValidateSet('setup','test','all','p0','digits','har','job','blind','evaluate','plots')] [string]$Target='all',
    [string]$Job='',
    [string]$Cache='F:\MMLProj\.mml-cross-domain',
    [string]$Results='',
    [string]$Repository=(Join-Path $PSScriptRoot '../../..')
)
$ErrorActionPreference='Stop'
$PSNativeCommandUseErrorActionPreference=$true
$env:MML_SOURCE=(Resolve-Path -LiteralPath $Repository).Path
$env:MML_CACHE=[IO.Path]::GetFullPath($Cache)
$env:MML_V2_RESULTS=if ($Results) {[IO.Path]::GetFullPath($Results)} elseif ($Target -eq 'plots') {
    Join-Path $PSScriptRoot 'results'
} else {
    $scope=if ($Target -in 'job','blind','evaluate') {'all'} else {$Target}
    Join-Path $env:MML_CACHE "v2-reproduction/$scope"
}
$env:OPENBLAS_NUM_THREADS='1'
$env:OMP_NUM_THREADS='1'
$env:MKL_NUM_THREADS='1'
$env:NUMEXPR_NUM_THREADS='1'
$env:PYTHONUTF8='1'
$env:PYTHONDONTWRITEBYTECODE='1'
$python=Join-Path $env:MML_CACHE 'venv/Scripts/python.exe'
if ($Target -eq 'setup') {
    $installer=Join-Path $env:MML_SOURCE 'experiments/cross_domain/run.ps1'
    & $installer setup -Cache $env:MML_CACHE -Results (Join-Path $env:MML_CACHE 'setup-validation')
    return
}
if (!(Test-Path -LiteralPath $python)) { throw 'Run .\run.ps1 setup with the same -Cache first.' }
& $python (Join-Path $PSScriptRoot 'scripts/pipeline.py') $Target $Job
