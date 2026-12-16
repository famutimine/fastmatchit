# Step 2 of the benchmark (run after run_benchmark.bat has finished):
#  (1) fastmatchit-only scale test: 2,000,000 treated and 20,000,000 control units, 20 covariates
#      (results: benchmark\big\results_big\)
#  (2) wait until 10:00 PM, then rerun only the R MatchIt cells that hit the 15-minute limit,
#      once each with a 3-hour limit, plus larger sizes skipped after a timeout
#      (results: benchmark\results\r_rerun.md)
# Close this window to cancel.
$ErrorActionPreference = "Continue"
Set-Location (Resolve-Path (Join-Path $PSScriptRoot "..\.."))   # repository root
$py = ".venv\Scripts\python.exe"
cmd /c "uv pip install --python $py -e . psutil 2>&1"
Write-Host "=== Scale test started $(Get-Date -Format 'yyyy-MM-dd HH:mm') ==="
& $py benchmark\big\run_big.py
Write-Host "=== Scale test finished $(Get-Date -Format 'yyyy-MM-dd HH:mm') ==="
$start = (Get-Date).Date.AddHours(22)
if ((Get-Date) -lt $start) {
  Write-Host "Waiting until $start to start the R rerun"
  Start-Sleep -Seconds ([int](($start - (Get-Date)).TotalSeconds))
}
$r = Get-ChildItem "C:\Program Files\R\R-*\bin\Rscript.exe" -ErrorAction SilentlyContinue | Sort-Object FullName | Select-Object -Last 1
Write-Host "=== R rerun started $(Get-Date -Format 'yyyy-MM-dd HH:mm') ==="
& $py benchmark\rerun_r_timeouts.py --rscript $r.FullName --timeout 10800 --include-skipped
Write-Host "=== R rerun finished $(Get-Date -Format 'yyyy-MM-dd HH:mm') ==="
