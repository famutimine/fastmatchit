# Compare Python matching libraries (fastmatchit, pymatchit-causal, cohortmatch, psmpy, pysmatch, causalml,
# match-stream) on the benchmark data, in a separate environment (.venv-pylibs). Results:
# benchmark\pylibs\results_pylibs\
$ErrorActionPreference = "Continue"
Set-Location (Resolve-Path (Join-Path $PSScriptRoot "..\.."))   # repository root
$py = ".venv-pylibs\Scripts\python.exe"
if (-not (Test-Path $py)) { cmd /c "uv venv .venv-pylibs --python 3.12 2>&1" }
cmd /c "uv pip install --python $py -e . -r benchmark\pylibs\requirements-pylibs.txt 2>&1"
& $py -m ensurepip 2>&1 | Out-Null
# pysmatch 2.3.0 ships a wheel with a duplicated file that uv refuses; pip installs it
& $py -m pip install --disable-pip-version-check pysmatch==2.3.0 2>&1
& $py benchmark\pylibs\fix_pysmatch_windows.py
cmd /c "uv pip freeze --python $py > benchmark\pylibs\python_packages_pylibs.txt 2>&1"
& $py benchmark\pylibs\run_pylibs.py --r-raw benchmark\results\raw
exit $LASTEXITCODE
