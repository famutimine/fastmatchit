"""The replication driver must report failures that happen inside a successful worker run."""
import importlib.util
import json
import pathlib
import types

import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[1]


def _load():
    spec = importlib.util.spec_from_file_location("replication", ROOT / "replication" / "replication.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _fake_run(rows):
    def run(part, cmd, logfile):
        res = pathlib.Path(cmd[cmd.index("--results") + 1])
        res.mkdir(parents=True, exist_ok=True)
        pd.DataFrame(rows).to_csv(res / "results.csv", index=False)
        return types.SimpleNamespace(returncode=0)
    return run


def _rows(status_r="ok", drop=None):
    keys = json.loads((ROOT / "benchmark" / "methods.json").read_text())["methods"]
    rows = [dict(n=n, method=k, py_status="ok", r_status=status_r if (n, k) == (10000, "full") else "ok")
            for n in (1000, 10000) for k in keys]
    return [r for r in rows if (r["n"], r["method"]) != drop]


def test_worker_timeout_is_a_failure(tmp_path, monkeypatch):
    rep = _load()
    monkeypatch.setattr(rep, "OUT", tmp_path)
    monkeypatch.setattr(rep, "find_rscript", lambda: "Rscript")
    monkeypatch.setattr(rep, "run", _fake_run(_rows("timeout")))
    rep.part4([1000, 10000], 900, 1)
    assert any("timeout" in f for f in rep.FAILURES)


def test_missing_cell_is_a_failure(tmp_path, monkeypatch):
    rep = _load()
    monkeypatch.setattr(rep, "OUT", tmp_path)
    monkeypatch.setattr(rep, "find_rscript", lambda: "Rscript")
    monkeypatch.setattr(rep, "run", _fake_run(_rows(drop=(1000, "nearest"))))
    rep.part4([1000, 10000], 900, 1)
    assert any("missing" in f for f in rep.FAILURES)


def test_clean_run_has_no_failures(tmp_path, monkeypatch):
    rep = _load()
    monkeypatch.setattr(rep, "OUT", tmp_path)
    monkeypatch.setattr(rep, "find_rscript", lambda: "Rscript")
    monkeypatch.setattr(rep, "run", _fake_run(_rows()))
    rep.part4([1000, 10000], 900, 1)
    assert rep.FAILURES == []


def test_competitor_launcher_runs_and_writes_its_schema(tmp_path):
    """Exercise benchmark/pylibs/run_pylibs.py end to end on the smallest size (fastmatchit
    only, so no competitor package is needed) and check the output schema."""
    import subprocess
    import sys
    bench = ROOT / "benchmark"
    if not (bench / "data_v2" / "sim_1000.csv").exists():
        subprocess.run([sys.executable, str(bench / "make_data.py"), str(bench / "data_v2"), "1000"],
                       check=True)
    out = tmp_path / "pyl"
    r = subprocess.run([sys.executable, str(bench / "pylibs" / "run_pylibs.py"), "--sizes", "1000",
                        "--libs", "fastmatchit", "--processes", "1", "--steady", "1",
                        "--out", str(out)], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr[-2000:]
    df = pd.read_csv(out / "results.csv")
    keys = set(json.loads((bench / "methods.json").read_text())["methods"])
    assert set(df["method"]) <= keys and len(df) == 10
    assert (df["status"] == "ok").all(), df[["method", "status"]]
    for c in ("first_seconds", "steady_seconds", "n_matched", "max_abs_smd", "max_weight"):
        assert c in df.columns and df[c].notna().all(), c
