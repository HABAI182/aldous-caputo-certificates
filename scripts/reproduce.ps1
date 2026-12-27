# One-click verification on Windows.  Arguments are passed to reproduce.py, e.g.  .\scripts\reproduce.ps1 --group all
$ErrorActionPreference = 'Stop'
Set-Location (Join-Path $PSScriptRoot '..')
$venv = 'work\venv\Scripts\python.exe'
if (-not (Test-Path $venv)) {
    py -3.12 -m venv work\venv
    if ($LASTEXITCODE) { exit $LASTEXITCODE }
    & $venv -m pip install -q -r scripts\requirements.lock
    if ($LASTEXITCODE) { exit $LASTEXITCODE }
}
& $venv scripts\reproduce.py @args
exit $LASTEXITCODE
