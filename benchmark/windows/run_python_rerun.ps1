# Rerun the fastmatchit side of the main benchmark with the release version in package\,
# keeping the R MatchIt results already measured. The previous results are copied to
# benchmark\results_before_<date> first.
$ErrorActionPreference = "Continue"
Set-Location (Resolve-Path (Join-Path $PSScriptRoot "..\.."))   # repository root
$py = ".venv\Scripts\python.exe"
cmd /c "uv pip install --python $py -e . 2>&1"
& $py benchmark\run_benchmark.py --reuse-r
