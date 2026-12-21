"""The replication driver must report failures that happen inside a successful worker run."""
import importlib.util
import json
import pathlib
import types

import pandas as pd
import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]


def _load():
    spec = importlib.util.spec_from_file_location("replication", ROOT / "replication" / "replication.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _fake_run(rows, preflight_ok=True):
    def run(part, cmd, logfile):
        if str(cmd[-1]).endswith("check_r_packages.R"):
            return types.SimpleNamespace(returncode=0 if preflight_ok else 1)
        res = pathlib.Path(cmd[cmd.index("--results") + 1])
        res.mkdir(parents=True, exist_ok=True)
        pd.DataFrame(rows).to_csv(res / "results.csv", index=False)
        return types.SimpleNamespace(returncode=0)
    return run


def _rows(status_r="ok", drop=None, dup=None, bad_time=None):
    keys = json.loads((ROOT / "benchmark" / "methods.json").read_text())["methods"]
    rows = [dict(n=n, method=k, py_status="ok", r_status=status_r if (n, k) == (10000, "full") else "ok",
                 py_first_seconds=0.5, py_steady_seconds=0.1, r_first_seconds=1.0, r_steady_seconds=0.5)
            for n in (1000, 10000) for k in keys]
    rows = [r for r in rows if (r["n"], r["method"]) != drop]
    if dup is not None:
        rows.append(dict(next(r for r in rows if (r["n"], r["method"]) == dup)))
    if bad_time is not None:
        for r in rows:
            if (r["n"], r["method"]) == bad_time[:2]:
                r[bad_time[2]] = float("nan")
    return rows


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


def _part4(tmp_path, monkeypatch, rows, preflight_ok=True):
    rep = _load()
    monkeypatch.setattr(rep, "OUT", tmp_path)
    monkeypatch.setattr(rep, "find_rscript", lambda: "Rscript")
    monkeypatch.setattr(rep, "run", _fake_run(rows, preflight_ok))
    rep.part4([1000, 10000], 900, 1)
    return rep.FAILURES


def test_duplicate_cell_is_a_failure(tmp_path, monkeypatch):
    f = _part4(tmp_path, monkeypatch, _rows(dup=(1000, "nearest")))
    assert any("duplicate" in x for x in f)


def test_nonfinite_successful_time_is_a_failure(tmp_path, monkeypatch):
    f = _part4(tmp_path, monkeypatch, _rows(bad_time=(10000, "full", "r_first_seconds")))
    assert any("invalid time" in x and "full" in x for x in f)


def test_zero_python_time_is_a_failure_and_zero_r_time_is_censored(tmp_path, monkeypatch):
    rows = _rows()
    for r in rows:
        if (r["n"], r["method"]) == (1000, "nearest"):
            r["py_first_seconds"] = 0.0
    f = _part4(tmp_path, monkeypatch, rows)
    assert any("invalid time" in x and "nearest" in x and "Python" in x for x in f)
    rows = _rows()
    for r in rows:
        if (r["n"], r["method"]) == (1000, "nearest"):
            r["r_first_seconds"] = 0.0
    assert not _part4(tmp_path, monkeypatch, rows)


def test_missing_r_package_is_a_failure(tmp_path, monkeypatch):
    f = _part4(tmp_path, monkeypatch, _rows(), preflight_ok=False)
    assert any("R packages missing" in x for x in f)


def _stochastic_rows():
    rows = []
    for ds in ("lalonde", "lalonde_dw", "nuclearplants"):
        for seed in range(1, 31):
            rows.append(dict(dataset=ds, method="genetic", setting=float(seed), seconds=1.0,
                             matched_treated=5, matched_control=5, ess_control=4.0,
                             max_abs_smd=0.1, mean_abs_smd=0.05, max_ecdf=0.2, status=None))
        for tol in (0.1, 0.05, 0.01):
            err = ds == "nuclearplants" and tol == 0.01
            rows.append(dict(dataset=ds, method="cardinality", setting=tol,
                             seconds=None if err else 1.0, matched_treated=None if err else 5,
                             matched_control=None if err else 5,
                             ess_control=None if err else 4.0,
                             max_abs_smd=None if err else 0.01, mean_abs_smd=None if err else 0.01,
                             max_ecdf=None if err else 0.1,
                             status=("error: no units were matched; the balance constraints "
                                     "cannot be met by any nonempty sample") if err else "optimal"))
    return pd.DataFrame(rows)


def test_stochastic_records_are_checked():
    rep = _load()
    good = _stochastic_rows()
    assert rep.check_stochastic(good, "python") == []
    # an exception serialized as a row of a successful process
    bad = good.copy()
    bad.loc[3, "status"] = "error: singular matrix"
    assert any("singular" in m for m in rep.check_stochastic(bad, "python"))
    # a missing case, a repeated case, a nonfinite result
    assert rep.check_stochastic(good.drop(index=5), "python")
    assert rep.check_stochastic(pd.concat([good, good.iloc[[0]]]), "python")
    bad = good.copy()
    bad.loc[7, "max_abs_smd"] = float("inf")
    assert any("nonfinite" in m for m in rep.check_stochastic(bad, "python"))
    # the documented empty design must stay an error
    bad = good.copy()
    i = bad.index[(bad.dataset == "nuclearplants") & (bad.setting == 0.01)][0]
    bad.loc[i, ["status", "seconds", "matched_treated", "matched_control", "max_abs_smd",
                "mean_abs_smd"]] = ["optimal", 1, 1, 1, 0.1, 0.1]
    assert any("documented error" in m for m in rep.check_stochastic(bad, "python"))


def test_stochastic_mutations_fail_by_key():
    """Mutations from the round-4 review: each must fail and name its case."""
    rep = _load()
    good = _stochastic_rows()
    i0 = good.index[(good.dataset == "lalonde") & (good.setting == 3.0)][0]
    nuc = good.index[(good.dataset == "nuclearplants") & (good.setting == 0.01)][0]
    muts = {}
    m = good.copy(); m.loc[i0, "dataset"] = "invented"; muts["wrong dataset"] = (m, "invented")
    m = good.copy(); m.loc[i0, "max_ecdf"] = None; muts["missing eCDF"] = (m, "max_ecdf")
    m = good.copy(); m.loc[i0, "ess_control"] = None; muts["missing ESS"] = (m, "ess_control")
    m = good.copy(); m.loc[i0, "seconds"] = -1.0; muts["negative time"] = (m, "invalid time")
    m = good.copy(); m.loc[i0, "seconds"] = 0.0; muts["zero Python time"] = (m, "invalid time")
    m = good.copy(); m.loc[nuc, "status"] = "error: No module named 'scipy'"
    muts["unrelated error"] = (m, "nuclearplants")
    m = good.drop(columns="max_ecdf"); muts["metric column absent"] = (m, "max_ecdf")
    m = good.copy(); m.loc[good.index[good.method == "cardinality"][0], "status"] = "time limit"
    muts["wrong solver status"] = (m, "status")
    for name, (frame, token) in muts.items():
        msgs = rep.check_stochastic(frame, "python")
        assert msgs and any(token in x for x in msgs), name
    r = good.copy()
    r.loc[good.method == "cardinality", "status"] = "not reported by MatchIt"
    r.loc[nuc, "status"] = "error: missing value where TRUE/FALSE needed"
    assert rep.check_stochastic(r, "r") == []
    r.loc[i0, "seconds"] = 0.0          # R clock resolution: censored, not failed
    assert rep.check_stochastic(r, "r") == []


@pytest.mark.skipif(not (ROOT / "benchmark" / "results_paper").exists(),
                    reason="stored results are in the repository archive, not in the sdist")
def test_stored_stochastic_results_pass_the_checks():
    rep = _load()
    for side in ("python", "r"):
        df = pd.read_csv(ROOT / "benchmark" / "results_paper" / "stochastic" / f"stochastic_{side}.csv")
        assert rep.check_stochastic(df, side) == []
