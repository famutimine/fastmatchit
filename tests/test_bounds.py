"""Lower bounds reported in solver_info are checked against independent optima.

For full matching with min_controls = 1/r and max_controls = k the optimum equals that of
the edge linear program on the complete bipartite graph with treated degrees in [1, k] and
control degrees in [1, r]: with nonnegative distances redundant edges can be pruned to stars
without raising the cost, and the bipartite incidence matrix makes the LP integral. Pair
matching is checked against a dense assignment.
"""
import warnings

import numpy as np
import pandas as pd
import pytest
from scipy.optimize import linear_sum_assignment, linprog

import fastmatchit as fm


def edge_lp(D, t_deg, c_deg):
    """Optimum (in the units of D) of the complete-graph edge LP with degree bounds."""
    nt, nc = D.shape
    s = float(D.max()) if D.max() > 0 else 1.0
    rows = []
    for i in range(nt):
        r = np.zeros((nt, nc))
        r[i, :] = 1
        rows.append(r.ravel())
    for j in range(nc):
        r = np.zeros((nt, nc))
        r[:, j] = 1
        rows.append(r.ravel())
    A = np.array(rows)
    lo = np.r_[np.full(nt, t_deg[0]), np.full(nc, c_deg[0])]
    hi = np.r_[np.full(nt, t_deg[1]), np.full(nc, c_deg[1])]
    res = linprog((D / s).ravel(), A_ub=np.vstack([A, -A]), b_ub=np.r_[hi, -lo],
                  bounds=(0, 1), method="highs",
                  options=dict(primal_feasibility_tolerance=1e-10,
                               dual_feasibility_tolerance=1e-10))
    assert res.status == 0
    x = np.round(res.x).reshape(nt, nc) > 0.5
    return float(D[x].sum())


def brute_full(D, kmax):
    """Exact optimum of full matching with 1/kmax to kmax controls per treated unit by
    enumerating edge sets (small problems only): every unit has degree 1 to kmax and every
    edge has an endpoint of degree one (the components are stars). Sums of the chosen
    distances are exact up to rounding, whatever their dynamic range."""
    nt, nc = D.shape
    E = [(i, j) for i in range(nt) for j in range(nc)]
    best = np.inf
    for mask in range(1, 1 << len(E)):
        x = np.array([(mask >> k) & 1 for k in range(len(E))], bool).reshape(nt, nc)
        dt, dc = x.sum(1), x.sum(0)
        if dt.min() < 1 or dc.min() < 1 or dt.max() > kmax or dc.max() > kmax:
            continue
        if (x & (dt[:, None] > 1) & (dc[None, :] > 1)).any():
            continue
        best = min(best, float(D[x].sum()))
    return best


def brute_slots(D, kmax):
    """Exact optimum when every control joins one treated unit and each treated unit takes
    1 to kmax controls (enumeration of the control-to-treated maps)."""
    import itertools
    nt, nc = D.shape
    best = np.inf
    for f in itertools.product(range(nt), repeat=nc):
        cnt = np.bincount(f, minlength=nt)
        if cnt.min() < 1 or cnt.max() > kmax:
            continue
        best = min(best, float(D[list(f), range(nc)].sum()))
    return best


def design_cost(m, D, nt):
    lab = np.asarray(m.subclass)
    used = (lab[:nt, None] == lab[None, nt:]) & pd.notna(lab[:nt, None])
    return float(D[used].sum()), used


def check_record(si, opt):
    """The bound may not exceed the optimum, and the returned cost must be within the
    stated allowance of it."""
    scale = max(1e-300, abs(opt), abs(si["objective"]))
    assert si["lower_bound"] is not None
    assert si["lower_bound"] <= opt + 64 * np.finfo(float).eps * scale
    assert si["objective"] - si["lower_bound"] == pytest.approx(si["duality_gap"], abs=1e-12 * scale + 1e-300)
    assert si["objective"] - opt <= si["allowance"]


def test_referee_dense_flow_bound():
    """Known optimum zero (feasible zero diagonal, nonnegative distances) with one distance
    1e9 times the smallest positive one: the bound must not exceed zero."""
    d = pd.DataFrame({"t": [1] * 4 + [0] * 4, "x": range(8)})
    C = 1e-9 * np.array([[0, 8, 7, 1e9], [8, 0, 4, 5], [5, 3, 0, 8], [1, 8, 7, 0]])
    m = fm.matchit("t ~ x", data=d, distance=C, method="full", min_controls=0.5, max_controls=2)
    si = m.solver_info[0]
    value, used = design_cost(m, C, 4)
    assert ((used.sum(0) >= 1) & (used.sum(0) <= 2)).all()
    assert ((used.sum(1) >= 1) & (used.sum(1) <= 2)).all()
    assert si["lower_bound"] <= 1e-12
    assert abs(value - si["objective"]) <= 1e-12
    assert value - si["lower_bound"] <= si["allowance"]
    assert si["status"].startswith("optimal")


@pytest.mark.parametrize("s", [1.0, 1e-8, 1e-16])
def test_dense_slot_assignment_keeps_small_costs(s):
    """Both bounds one: a zero-cost pairing exists at every s; no common bonus may swamp it."""
    x = np.array([0, s, 1, s, 0, 1.0])
    d = pd.DataFrame(dict(t=[1, 1, 1, 0, 0, 0], x=x))
    m = fm.matchit("t ~ x", data=d, distance=x, method="full", min_controls=1, max_controls=1)
    si = m.solver_info[0]
    assert si["objective"] == 0.0
    assert si["lower_bound"] is None and "no LP lower bound" in si["certificate"]


@pytest.mark.parametrize("seed", range(30))
def test_flow_bounds_against_complete_graph_lp(seed):
    """Constrained full matching (0.5 to 2 controls per treated) on dense matrices with
    ordinary and wide dynamic ranges, and on scalar scores (sparse route), against an exact
    enumeration (which agrees with the edge LP at its own tolerance)."""
    rng = np.random.default_rng(seed)
    nt = int(rng.integers(2, 4))
    nc = int(rng.integers(nt, min(2 * nt, 5) + 1))
    d = pd.DataFrame({"t": [1] * nt + [0] * nc, "x": rng.random(nt + nc)})
    for kind in ("dense", "wide", "scores"):
        if kind == "scores":
            x = d["x"].to_numpy()
            D = np.abs(x[:nt, None] - x[None, nt:])
            dist = x
        else:
            D = rng.random((nt, nc))
            if kind == "wide":
                D = D * 10.0 ** rng.integers(-12, 1, size=(nt, nc))
            dist = D
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            m = fm.matchit("t ~ x", data=d, distance=dist, method="full",
                           min_controls=0.5, max_controls=2)
        si = m.solver_info[0]
        opt = brute_full(D, 2)
        assert opt == pytest.approx(edge_lp(D, (1, 2), (1, 2)), rel=1e-6, abs=1e-6 * D.max())
        value, _ = design_cost(m, D, nt)
        assert value == pytest.approx(si["objective"], rel=1e-12, abs=1e-300)
        if si["status"].startswith("optimal"):
            check_record(si, opt)
        else:                                   # an uncertified result must not claim a bound
            assert si["lower_bound"] is None or si["lower_bound"] <= opt + 1e-12 * max(opt, 1e-300)


@pytest.mark.parametrize("seed", range(20))
def test_pair_bounds_against_dense_assignment(seed):
    rng = np.random.default_rng(seed)
    nt = int(rng.integers(3, 8))
    nc = int(rng.integers(nt, 12))
    d = pd.DataFrame({"t": [1] * nt + [0] * nc, "x": rng.random(nt + nc),
                      "z": rng.random(nt + nc)})
    for dist in ("euclidean", "matrix"):
        if dist == "matrix":
            D = rng.random((nt, nc)) * 10.0 ** rng.integers(-10, 1, size=(nt, nc))
            m = fm.matchit("t ~ x + z", data=d, distance=D, method="optimal")
        else:
            Z = d[["x", "z"]].to_numpy()
            D = np.sqrt(((Z[:nt, None, :] - Z[None, nt:, :]) ** 2).sum(-1))
            m = fm.matchit("t ~ x + z", data=d, distance="euclidean", method="optimal")
        r, c = linear_sum_assignment(D)
        opt = float(D[r, c].sum())
        si = m.solver_info[0]
        assert si["lower_bound"] <= opt + 64 * np.finfo(float).eps * max(opt, 1e-300)
        assert si["objective"] - opt <= si["n_required"] * si["tolerance"] + 1e-12 * opt


@pytest.mark.parametrize("seed", range(20))
def test_unconstrained_full_bounds_against_edge_cover_lp(seed):
    rng = np.random.default_rng(seed)
    nt = int(rng.integers(2, 7))
    nc = int(rng.integers(2, 9))
    d = pd.DataFrame({"t": [1] * nt + [0] * nc, "x": rng.random(nt + nc)})
    D = rng.random((nt, nc)) * 10.0 ** rng.integers(-8, 1, size=(nt, nc))
    m = fm.matchit("t ~ x", data=d, distance=D, method="full")
    opt = edge_lp(D, (1, nc), (1, nt))
    si = m.solver_info[0]
    assert si["lower_bound"] <= opt + 64 * np.finfo(float).eps * max(opt, 1e-300)
    assert si["objective"] - opt <= si["n_rows"] * si["tolerance"] + 1e-12 * opt


@pytest.mark.parametrize("seed", range(15))
def test_slot_assignment_matches_lp(seed):
    """min_controls = 1, max_controls = 2 with every control used: the exact slot solve
    must reach the edge-LP optimum."""
    rng = np.random.default_rng(seed)
    nt = int(rng.integers(2, 5))
    nc = int(rng.integers(nt, min(2 * nt, 7) + 1))
    d = pd.DataFrame({"t": [1] * nt + [0] * nc, "x": rng.random(nt + nc)})
    D = rng.random((nt, nc)) * 10.0 ** rng.integers(-12, 1, size=(nt, nc))
    m = fm.matchit("t ~ x", data=d, distance=D, method="full", min_controls=1, max_controls=2)
    si = m.solver_info[0]
    opt = brute_slots(D, 2)
    assert si["status"] == "optimal (exact assignment)"
    assert si["objective"] == pytest.approx(opt, rel=1e-12, abs=1e-300)


# ------------------------------------------------------------ public gap of the returned design

def _cost_from_subclasses(m, x, nt):
    g = m.subclass.cat.codes.to_numpy()
    used = (g[:nt, None] == g[nt:]) & (g[:nt, None] >= 0)
    return float(np.abs(x[:nt, None] - x[nt:])[used].sum())


@pytest.mark.parametrize("s", [1e-10, 1e-13])
def test_full_gap_is_final_cost_minus_reported_bound(s):
    """Scores (0,0,s,1) versus (0,s,s,1): a zero-cost cover exists. The reported gap must be
    the cost of the returned design minus the reported lower bound."""
    x = np.array([0, 0, s, 1, 0, s, s, 1])
    d = pd.DataFrame(dict(t=[1] * 4 + [0] * 4, x=x))
    m = fm.matchit("t ~ x", data=d, distance=x, method="full")
    info = m.solver_info[0]
    val = _cost_from_subclasses(m, x, 4)
    assert info["lower_bound"] <= 1e-15
    assert abs(val - info["objective"]) <= 1e-15
    assert abs(val - info["lower_bound"] - info["duality_gap"]) <= 1e-15
    assert info["duality_gap"] >= val - 1e-15
    assert "assignment_residual" in info


@pytest.mark.parametrize("seed", range(10))
@pytest.mark.parametrize("kw", [dict(method="full"),
                                dict(method="full", min_controls=1, max_controls=3),
                                dict(method="optimal"), dict(method="optimal", ratio=2)])
def test_every_record_gap_matches_its_objective_and_bound(seed, kw):
    rng = np.random.default_rng(seed)
    nt, nc = 12, 30
    x = np.r_[rng.normal(0.5, 1, nt), rng.normal(0, 1, nc)]
    d = pd.DataFrame(dict(t=[1] * nt + [0] * nc, x=x))
    m = fm.matchit("t ~ x", data=d, distance=x, **kw)
    for info in m.solver_info:
        if info.get("lower_bound") is None:
            continue
        assert info["duality_gap"] == pytest.approx(info["objective"] - info["lower_bound"],
                                                    abs=0, rel=0)
        assert info["lower_bound"] <= info["objective"] + 1e-12


def test_stored_flow_example_record_reproduces():
    """The quantities quoted in Section 3.4 come from this stored record."""
    import json, pathlib, sys
    root = pathlib.Path(__file__).resolve().parents[1]
    stored = root / "benchmark/results_paper/certificates/flow_example.json"
    if not stored.exists():
        pytest.skip("repository data not available")
    sys.path.insert(0, str(root / "benchmark/certificates"))
    from flow_example import run
    rec, old = run(), json.loads(stored.read_text())
    assert rec["status"] == old["status"]
    for k in ("objective", "allowance", "flow_cap"):
        assert rec[k] == pytest.approx(old[k], rel=1e-9)
    assert rec["lower_bound"] == pytest.approx(old["lower_bound"], rel=1e-6)
    assert rec["duality_gap"] == rec["objective"] - rec["lower_bound"]
    assert rec["largest_distance"] / rec["smallest_positive_distance"] == pytest.approx(1e9)
