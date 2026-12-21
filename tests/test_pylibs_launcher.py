"""The comparison launcher must fail on missing packages or inputs, classify failures and
replace only the rerun cells when appending (referee round 4, gates B4 and B5)."""
import pathlib
import shutil
import subprocess
import sys

import pandas as pd
import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
PY = ROOT / "benchmark" / "pylibs"
STORED = ROOT / "benchmark" / "results_paper" / "pylibs"
DATA = ROOT / "benchmark" / "data_v2" / "sim_1000.csv"
pytestmark = pytest.mark.skipif(not (PY / "run_pylibs.py").exists(),
                                reason="benchmark scripts not available")


def _run(args, env=None, cwd=None):
    return subprocess.run([sys.executable, str(PY / "run_pylibs.py"), *args],
                          capture_output=True, text=True, env=env, cwd=cwd, timeout=600)


def test_missing_input_fails_with_its_key(tmp_path):
    r = _run(["--libs", "fastmatchit", "--sizes", "777", "--out", str(tmp_path)])
    assert r.returncode == 2 and "n=777" in r.stdout


def test_missing_package_fails_with_its_name(tmp_path):
    fake = tmp_path / "shadow"
    fake.mkdir()
    (fake / "match_stream.py").write_text("raise ImportError('polars missing')\n")
    import os
    env = dict(os.environ, PYTHONPATH=str(fake))
    r = _run(["--libs", "match-stream", "--sizes", "1000", "--out", str(tmp_path / "o")], env=env)
    assert r.returncode == 2 and "match-stream" in r.stdout and "import" in r.stdout


def test_failure_classes():
    sys.path.insert(0, str(PY))
    sys.path.insert(0, str(ROOT / "benchmark"))
    from run_pylibs import classify
    cm = ("ValueError: Matching 27,779 x 72,221 units needs ~16.0 GB for the dense distance "
          "matrix (limit 4.0 GB). Set caliper='auto' ... or raise memory_limit_gb")
    assert classify("error", "", cm) == "declined by the package (memory limit)"
    assert classify("out of memory", "", "Unable to allocate 14.9 GiB") == \
        "out of memory (failed allocation)"
    assert classify("timeout", "", "") == "timeout"
    assert classify("error", "ModuleNotFoundError: polars", "").startswith("failed")


@pytest.mark.skipif(not STORED.exists(), reason="stored results are in the repository archive")
def test_append_replaces_only_rerun_cells(tmp_path):
    if not DATA.exists():  # deterministic input, generated as in the replication driver
        subprocess.run([sys.executable, str(ROOT / "benchmark" / "make_data.py"),
                        str(DATA.parent), "1000"], check=True, capture_output=True)
    out = tmp_path / "pylibs"
    shutil.copytree(STORED, out)
    read = lambda f: pd.read_csv(f, dtype=str, keep_default_na=False)  # noqa: E731
    b, pb = read(out / "results.csv"), read(out / "per_process.csv")
    r = _run(["--libs", "fastmatchit", "--methods", "nearest", "--sizes", "1000",
              "--processes", "2", "--steady", "0", "--append", "--out", str(out),
              "--r-raw", str(tmp_path / "none")])
    assert r.returncode == 0, r.stdout + r.stderr
    a, pa = read(out / "results.csv"), read(out / "per_process.csv")
    K = ["library", "method", "n"]
    rer = (b.library == "fastmatchit") & (b.method == "nearest") & (b.n == "1000")
    assert len(a) == len(b)
    m = a.merge(b[~rer], on=K, suffixes=("", "_o"))
    assert len(m) == (~rer).sum()
    for c in b.columns:
        if c not in K:
            assert (m[c] == m[c + "_o"]).all(), c
    rp = (pb.library == "fastmatchit") & (pb.method == "nearest") & (pb.n == "1000")
    mp = pa.merge(pb[~rp], on=K + ["process", "attempt"], suffixes=("", "_o"))
    assert len(mp) == (~rp).sum() and len(pa) == (~rp).sum() + 2
    for c in pb.columns:
        if c not in K + ["process", "attempt"]:
            assert (mp[c] == mp[c + "_o"]).all(), c
