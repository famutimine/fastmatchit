# fastmatchit vs R MatchIt benchmark (Windows PowerShell 5+ or PowerShell 7)
# Usage (from this folder):  powershell -ExecutionPolicy Bypass -File run_benchmark.ps1
# Extra arguments are passed to benchmark\run_benchmark.py, e.g. --sizes 1000 10000
$ErrorActionPreference = "Continue"
Set-Location (Resolve-Path (Join-Path $PSScriptRoot "..\.."))   # repository root
if (-not (Get-Command uv -ErrorAction SilentlyContinue)) { Write-Host "uv is required: https://docs.astral.sh/uv/"; exit 1 }
if (-not (Test-Path ".venv\Scripts\python.exe")) { cmd /c "uv venv .venv --python 3.12 2>&1" }
cmd /c "uv pip install --python .venv\Scripts\python.exe -e . -r benchmark\requirements-bench.txt 2>&1"
if ($LASTEXITCODE -ne 0) { Write-Host "Python package install failed"; exit 1 }
$r = Get-ChildItem "C:\Program Files\R\R-*\bin\Rscript.exe" -ErrorAction SilentlyContinue | Sort-Object FullName | Select-Object -Last 1
if (-not $r) {
  Write-Host "R not found; running fastmatchit only"
  .venv\Scripts\python.exe benchmark\run_benchmark.py --skip-r @args
  exit
}
& $r.FullName benchmark\install_r_packages.R
.venv\Scripts\python.exe benchmark\run_benchmark.py --rscript $r.FullName @args
