[CmdletBinding()]
param(
    [Parameter(Mandatory)][string]$Python,
    [Parameter(Mandatory)][string]$Work,
    [string]$Rscript,
    [string]$Library,
    [string]$ReleaseZip,
    [string]$HarZip,
    [string]$V3Home,
    [string]$V2Home,
    [int]$Workers = 4,
    [switch]$SmokeOnly,
    [switch]$CompareOnly,
    [string]$Stage
)
$ErrorActionPreference = 'Stop'
if ($SmokeOnly -and $CompareOnly) { throw 'Choose one stage.' }
if (-not $Stage) { $Stage = Join-Path $Work 'comparison' }
$common = @('--work', $Work)
if ($V3Home) { $common += @('--v3-home', $V3Home) }
if (-not $CompareOnly) {
    if (-not ($Rscript -and $Library -and $ReleaseZip)) {
        throw 'Supply -Rscript, -Library and -ReleaseZip for R enumeration.'
    }
    $run = @('--rscript', $Rscript, '--library', $Library, '--release-zip', $ReleaseZip, '--workers', $Workers)
    if ($HarZip) { $run += @('--har-zip', $HarZip) }
    if ($SmokeOnly) { $run += '--smoke-only' }
    & $Python -B (Join-Path $PSScriptRoot 'scripts/execute.py') @common @run
    if ($LASTEXITCODE -ne 0) { throw 'R stage failed. Keep the work directory and inspect the logs.' }
    if ($SmokeOnly) { return }
}
$compare = @('--stage', $Stage)
if ($V2Home) { $compare += @('--v2-home', $V2Home) }
& $Python -B (Join-Path $PSScriptRoot 'scripts/validate.py') @common @compare
if ($LASTEXITCODE -ne 0) { throw 'Validation failed. Keep the stage directory and inspect the evidence.' }
Write-Output (Join-Path $Stage 'results')
