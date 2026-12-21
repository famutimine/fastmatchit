"""Regression tests for recoding, inference, failed workers and archive export."""
import importlib.util
import json
from pathlib import Path
import shutil
import subprocess
import sys
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest
import fastmatchit as fm
import fastmatchit._effect as effect

ROOT = Path(__file__).resolve().parents[1]


@pytest.mark.parametrize("estimand", ["ATT", "ATC", "ATE"])
@pytest.mark.parametrize("blocked", [False, True])
def test_weighted_recoding(estimand, blocked, monkeypatch):
    if blocked:
        monkeypatch.setattr(effect, "_LARGE", 10)
    t = np.repeat([1, 0], 40)
    z = np.arange(80) % 2
    if estimand != "ATE":
        z[t == (estimand == "ATT")] = 0
    y = np.random.default_rng(15).normal(size=80)
    w = np.linspace(0.25, 1.75, len(t))
    ref = None
    for x in (z, 1 - z, z + 0.1, z * 1e-9):
        d = pd.DataFrame(dict(t=t, x=x, y=y))
        m = fm.matchit("t ~ x", data=d, distance=np.zeros(80), s_weights=w)
        r = m.estimate_effect("y", estimand=estimand)
        a = m.match_data()
        target = np.ones(len(a), bool) if estimand == "ATE" else a.t == (estimand == "ATT")
        a["z"] = z[a.index]
        def avg(frame):
            return np.average(frame.y, weights=frame.weights)
        # Standardize saturated cell means over the analysis-weighted target.
        expected = sum(g.weights.sum() * (avg(a[(a.t == 1) & (a.z == v)]) -
                                           avg(a[(a.t == 0) & (a.z == v)]))
                       for v, g in a[target].groupby("z")) / a[target].weights.sum()
        assert r.estimate == pytest.approx(expected, abs=1e-10)
        got = np.array([r.estimate, r.std_error, r.df])
        assert np.isfinite(got).all()
        if ref is None:
            ref = got
        np.testing.assert_allclose(got, ref, rtol=1e-6, atol=1e-9)


def test_nuisance_se_unavailable_but_effect_supported():
    d = pd.DataFrame(dict(t=np.repeat([1, 0], 40), x=(np.arange(80) == 41).astype(float),
                          y=np.random.default_rng(15).normal(size=80)))
    m = fm.matchit("t ~ x", data=d, distance=np.zeros(80))
    with pytest.warns(UserWarning, match="unsupported coefficients"):
        r = m.estimate_effect("y")
    assert r.std_error > 0
    assert r.coefficients.loc["t", "std_error"] == pytest.approx(r.std_error)
    assert np.isnan(r.coefficients.loc["x", "std_error"])
    assert r.diagnostics["coefficient_lost_variance_shares"]["x"] == pytest.approx(39 / 40)


@pytest.mark.parametrize("field,bad", [
    ("first_seconds", -1), ("first_seconds", float("inf")), ("first_seconds", True),
    ("steady_seconds", [0, 0]), ("steady_seconds", [1, float("nan")]),
    ("steady_seconds", [1]), ("steady_seconds", [1, 2, 3]), ("first_cpu", -1),
    ("steady_cpu", [0., -1.]), ("steady_cpu", [1., float("inf")]),
    ("steady_cpu", None), ("steady_cpu", [1.]),
    ("n_matched", 101), ("n_matched", 0), ("n_matched", 1.2), ("missing", None),
    ("malformed", None), ("exit", None), ("data", None), ("valid", None)])
def test_python_only_driver(tmp_path, field, bad):
    spec = importlib.util.spec_from_file_location("driver", ROOT / "replication/replication.py")
    driver = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(driver)
    driver.OUT = tmp_path
    row = dict(first_seconds=1., steady_seconds=[2., 4.], first_cpu=0., steady_cpu=[0., 1.],
               n_matched=50)
    (tmp_path / "part5_nearest_100.json").write_text(json.dumps(row))
    csv = tmp_path / "table6_fastmatchit_n100.csv"
    csv.write_text("stale")
    def fake(part, cmd, logfile):
        if "make_data" in str(cmd[1]):
            return SimpleNamespace(returncode=int(field == "data"))
        record = row.copy()
        if cmd[3] == "nearest":
            if field in ("missing", "exit"):
                return SimpleNamespace(returncode=int(field == "exit"))
            record[field] = bad
        cmd[4].write_text("{" if field == "malformed" and cmd[3] == "nearest"
                          else json.dumps(record))
        return SimpleNamespace(returncode=0)
    driver.run = fake
    driver.part5(100)
    if field == "valid":
        frame = pd.read_csv(csv)
        assert not driver.FAILURES and len(frame) == 16 and (frame.steady_seconds == 3).all()
    else:
        assert not csv.exists()
        assert any("n=100" in msg and ("nearest" in msg or field == "data")
                   for msg in driver.FAILURES)


@pytest.mark.skipif(not (ROOT / "benchmark/results_paper").exists(), reason="needs archive")
def test_stored_cli(tmp_path):
    for folder in ("replication", "benchmark"):
        shutil.copytree(ROOT / folder, tmp_path / folder,
                        ignore=shutil.ignore_patterns("output", "data_v2", "__pycache__"))
    subprocess.run([sys.executable, "replication/replication.py", "--tables-only"],
                   cwd=tmp_path, check=True)
    out = tmp_path / "replication/output"
    assert not json.loads((out / "session_info.json").read_text())["failures"]
    assert len(list(out.glob("table*.csv"))) == 14
    assert (out / "figure3_speed.pdf").stat().st_size > 1000
    big = pd.read_csv(out / "table7_22M.csv")
    assert big[big.method == "estimate_effect"].effect_vcov.tolist() == ["CR2"]
