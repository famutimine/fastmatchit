"""Optimality, scale invariance and diagnostics of the optimal and full matching solvers.

Small problems are checked against exhaustive enumeration of all subclass partitions;
larger ones against an independent edge-variable linear program solved by HiGHS.
"""
import itertools
import warnings

import numpy as np
import pandas as pd
import pytest
from scipy.optimize import linprog
from scipy import sparse

import fastmatchit as fm

warnings.filterwarnings("ignore", category=UserWarning)


# ------------------------------------------------------------------ helpers

def _partitions(items):
    if not items:
        yield []
        return
    first, rest = items[0], items[1:]
    for p in _partitions(rest):
        for i in range(len(p)):
            yield p[:i] + [[first] + p[i]] + p[i + 1:]
        yield [[first]] + p


def _block_cost(block, t, x, mnc, mxc, mxr):
    """Cost of a full-matching subclass, or None if not a valid star."""
    tr = [i for i in block if t[i] == 1]
    co = [i for i in block if t[i] == 0]
    if not tr or not co:
        return None
    if len(tr) == 1 and mnc <= len(co) <= mxc:
        return sum(abs(x[tr[0]] - x[j]) for j in co)
    if len(co) == 1 and len(tr) <= mxr:
        return sum(abs(x[i] - x[co[0]]) for i in tr)
    return None


def brute_full(t, x, mnc=1, mxc=np.inf, mxr=np.inf):
    best = np.inf
    for p in _partitions(list(range(len(t)))):
        tot = 0.0
        for b in p:
            c = _block_cost(b, t, x, mnc, mxc, mxr)
            if c is None:
                tot = np.inf
                break
            tot += c
        best = min(best, tot)
    return best


def cost_from_subclass(t, x, sub):
    tot = 0.0
    for s in np.unique(sub[sub >= 0]):
        idx = np.nonzero(sub == s)[0]
        tr = idx[t[idx] == 1]
        co = idx[t[idx] == 0]
        if len(tr) == 1:
            tot += np.abs(x[tr[0]] - x[co]).sum()
        else:
            assert len(co) == 1, "subclass is not a star"
            tot += np.abs(x[tr] - x[co[0]]).sum()
    return tot


def sub_of(m):
    s = pd.to_numeric(m.subclass.astype(object), errors="coerce")
    return np.asarray(s.fillna(-1), int)


def same_partition(a, b):
    """Equal subclasses up to relabeling."""
    if ((a < 0) != (b < 0)).any():
        return False
    pairs = set(zip(a[a >= 0], b[b >= 0]))
    return len(pairs) == len(set(a[a >= 0])) == len(set(b[b >= 0]))


def run(t, x, **kw):
    d = pd.DataFrame(dict(t=t, x=x))
    m = fm.matchit("t ~ x", data=d, distance=np.asarray(x, float), **kw)
    return m, sub_of(m)


# ------------------------------------------------------------------ scale example

@pytest.mark.parametrize("scale", [1.0, 1e-13, 1e-300 * 1e290, 1e6, 1e12])
def test_full_matching_scale_invariant(scale):
    t = np.array([1, 1, 1, 0, 0, 0])
    x = np.array([0, 0, 1, 0, 1, 1]) * scale
    m, sub = run(t, x, method="full")
    assert m.weights.tolist() == [1.0, 1.0, 1.0, 2.0, 0.5, 0.5]
    assert cost_from_subclass(t, x, sub) == 0.0
    assert m.solver_info[0]["status"] in ("optimal", "optimal (dense)")


@pytest.mark.parametrize("method,kw", [("full", {}), ("full", dict(max_controls=2)),
                                       ("optimal", {}), ("optimal", dict(ratio=2))])
def test_rescaling_gives_identical_subclasses(method, kw):
    rng = np.random.default_rng(1)
    t = (rng.random(300) < 0.3).astype(int)
    x = np.round(rng.random(300), 2)          # many duplicated scores
    _, base = run(t, x, method=method, **kw)
    # powers of two rescale every distance exactly, so ties are preserved bit for bit
    for s in (2.0 ** -30, 2.0 ** -10, 8.0, 2.0 ** 17):
        _, sub = run(t, x * s, method=method, **kw)
        assert same_partition(sub, base)


# ------------------------------------------------------------------ exhaustive comparisons

def _cases(n_cases, nmax, seed):
    rng = np.random.default_rng(seed)
    for _ in range(n_cases):
        nt = int(rng.integers(1, nmax))
        nc = int(rng.integers(1, nmax))
        t = np.r_[np.ones(nt, int), np.zeros(nc, int)]
        if rng.random() < 0.5:
            x = rng.integers(0, 3, nt + nc).astype(float)     # heavy ties
        else:
            x = rng.random(nt + nc)
        yield t, x


@pytest.mark.parametrize("seed", range(6))
def test_unconstrained_full_matches_exhaustive_optimum(seed):
    for t, x in _cases(12, 5, seed):
        _, sub = run(t, x, method="full")
        assert (sub >= 0).all()
        assert cost_from_subclass(t, x, sub) == pytest.approx(brute_full(t, x), abs=1e-12)


@pytest.mark.parametrize("seed", range(4))
def test_constrained_full_matches_exhaustive_optimum(seed):
    for t, x in _cases(10, 5, seed + 100):
        nt, nc = int(t.sum()), int((1 - t).sum())
        for mx in (1, 2, 3):
            if nt * mx < nc:
                continue
            _, sub = run(t, x, method="full", max_controls=mx)
            best = brute_full(t, x, mnc=1, mxc=mx)
            if np.isfinite(best):
                # a complete design exists: no unit may disappear and the cost must match
                assert (sub >= 0).all()
                assert cost_from_subclass(t, x, sub) == pytest.approx(best, abs=1e-12)


@pytest.mark.parametrize("seed", range(4))
def test_pair_matching_matches_exhaustive_optimum(seed):
    rng = np.random.default_rng(seed)
    for _ in range(15):
        nt = int(rng.integers(1, 5))
        nc = int(rng.integers(nt, 7))
        t = np.r_[np.ones(nt, int), np.zeros(nc, int)]
        x = rng.integers(0, 4, nt + nc).astype(float) if rng.random() < 0.5 else rng.random(nt + nc)
        best = min(sum(abs(x[i] - x[nt + p[i]]) for i in range(nt))
                   for p in itertools.permutations(range(nc), nt))
        d = pd.DataFrame(dict(t=t, x=x))
        # line algorithm (scalar distance) and sparse assignment (Euclidean on x, same costs)
        for kw in (dict(distance=x), dict(distance="euclidean")):
            m = fm.matchit("t ~ x", data=d, method="optimal", **kw)
            assert cost_from_subclass(t, x, sub_of(m)) == pytest.approx(best, abs=1e-12)


# ------------------------------------------------------------------ independent LP, larger problems

def _edge_lp_pair(xt, xc, ratio):
    """Pair/fixed-ratio matching as an edge-variable LP on the complete bipartite graph."""
    nt, nc = len(xt), len(xc)
    D = np.abs(xt[:, None] - xc[None, :]).ravel()
    r = np.repeat(np.arange(nt), nc)
    c = np.tile(np.arange(nc), nt)
    e = np.arange(nt * nc)
    Aeq = sparse.csr_matrix((np.ones(nt * nc), (r, e)), shape=(nt, nt * nc))
    Aub = sparse.csr_matrix((np.ones(nt * nc), (c, e)), shape=(nc, nt * nc))
    res = linprog(D, A_eq=Aeq, b_eq=np.full(nt, ratio), A_ub=Aub, b_ub=np.ones(nc),
                  bounds=(0, 1), method="highs")
    assert res.status == 0
    return res.fun


@pytest.mark.parametrize("ratio", [1, 2])
@pytest.mark.parametrize("tied", [False, True])
def test_pair_matching_matches_edge_lp(ratio, tied):
    rng = np.random.default_rng(ratio + 10 * tied)
    nt, nc = 60, 200
    t = np.r_[np.ones(nt, int), np.zeros(nc, int)]
    x = rng.normal(t * 0.8, 1)
    if tied:
        x = np.round(x, 1)
    lp = _edge_lp_pair(x[:nt], x[nt:], ratio)
    for kw in (dict(), dict(antiexact=None)):
        m, sub = run(t, x, method="optimal", ratio=ratio)
        assert cost_from_subclass(t, x, sub) == pytest.approx(lp, rel=1e-9, abs=1e-12)
    # the sparse (multivariate) path: one covariate, Euclidean distance on x
    d = pd.DataFrame(dict(t=t, x=x))
    m = fm.matchit("t ~ x", data=d, method="optimal", ratio=ratio, distance="euclidean")
    sub = sub_of(m)
    assert cost_from_subclass(t, x, sub) == pytest.approx(lp, rel=1e-9, abs=1e-12)
    assert m.solver_info[0]["status"] in ("optimal", "optimal (exact algorithm)")


def test_full_matching_sparse_path_matches_line_path():
    rng = np.random.default_rng(5)
    t = (rng.random(2000) < 0.3).astype(int)
    x = rng.normal(t * 0.5, 1)
    _, sub1 = run(t, x, method="full")
    d = pd.DataFrame(dict(t=t, x=x))
    m2 = fm.matchit("t ~ x", data=d, method="full", distance="euclidean")
    sub2 = sub_of(m2)
    assert cost_from_subclass(t, x, sub2) == pytest.approx(cost_from_subclass(t, x, sub1), rel=1e-9)
    assert m2.solver_info[0]["status"] == "optimal"


# ------------------------------------------------------------------ diagnostics and failure paths

def test_solver_info_fields():
    l = fm.load_lalonde()
    m = fm.matchit("treat ~ age + educ + re74", data=l, method="full", distance="mahalanobis")
    info = m.solver_info[0]
    for k in ("status", "objective", "rounds", "graph_edges", "min_reduced_cost",
              "duality_gap", "tolerance", "tie_break"):
        assert k in info
    assert info["min_reduced_cost"] >= -info["tolerance"]
    # the public gap is the returned cost minus the reported bound (within the allowance);
    # the residual of the intermediate assignment is reported separately
    assert info["duality_gap"] == info["objective"] - info["lower_bound"]
    assert -1e-12 <= info["duality_gap"] <= info["n_rows"] * info["tolerance"] + 1e-9
    assert abs(info["assignment_residual"]) <= 1e-9 * max(1.0, info["objective"])


def test_uncertified_subproblem_warns(monkeypatch):
    from fastmatchit import _optimal
    rng = np.random.default_rng(2)
    t = (rng.random(400) < 0.4).astype(int)
    d = pd.DataFrame(dict(t=t, a=rng.normal(size=400), b=rng.normal(size=400)))
    # pretend the certificate always finds a violation: the solver must report it, not hide it
    monkeypatch.setattr(_optimal, "_violations",
                        lambda *a, **k: (np.array([0], np.int64), np.array([0], np.int64)))
    monkeypatch.setattr(_optimal.full_match_unconstrained, "__defaults__",
                        (None, 3, "optimal full matching"))
    with pytest.warns(fm.CertificationWarning):
        m = fm.matchit("t ~ a + b", data=d, method="full", distance="mahalanobis")
    assert m.solver_info[0]["status"] == "not certified"


def test_infeasible_constrained_full_is_reported():
    t = np.array([1, 1, 1, 1, 0])
    x = np.array([0., 1, 2, 3, 4])
    d = pd.DataFrame(dict(t=t, x=x))
    with pytest.raises(ValueError, match="No matches"):
        fm.matchit("t ~ x", data=d, method="full", distance=x, min_controls=2, max_controls=3)


# ------------------------------------------------------------------ tie-break and feasibility examples

def _full(a, b, **kw):
    d = pd.DataFrame(dict(t=[1] * len(a) + [0] * len(b), x=list(a) + list(b)))
    return fm.matchit("t ~ x", data=d, distance=d.x.to_numpy(float), method="full", **kw)


def test_tie_break_never_raises_the_cost():
    """Treated (0, 0, 1e-10, 1), controls (0, 1e-10, 1e-10, 1): a zero-cost cover exists.
    The fewest-edge tie break must not trade it for four pairs costing 1e-10."""
    m = _full([0, 0, 1e-10, 1], [0, 1e-10, 1e-10, 1])
    si = m.solver_info[0]
    assert si["status"] == "optimal"
    assert si["objective"] == 0.0
    assert si["objective"] <= si["primary_objective"]
    assert si["objective"] >= si["lower_bound"]


def test_tie_break_scope_is_the_candidate_graph():
    """All 16 units at zero: every cover costs zero; the secondary search is limited to the
    candidate graph, which the diagnostics say. The design must still be a valid zero-cost
    cover of every unit."""
    m = _full([0.0] * 8, [0.0] * 8)
    si = m.solver_info[0]
    assert si["objective"] == 0.0 and si["status"] == "optimal"
    assert "candidate graph" in si["tie_break"]
    assert (sub_of(m) >= 0).all()


@pytest.mark.parametrize("s", [1.0, 2.0 ** -30, 2.0 ** -60, 2.0 ** 60])
def test_dense_constrained_full_is_scale_invariant(s):
    """Treated (0, s), controls (s, 0), one control each: the zero-cost pairing must be
    found at every power-of-two scale (the mandatory-slot bonus used to swamp small costs)."""
    d = pd.DataFrame(dict(t=[1, 1, 0, 0], x=np.array([0, 1, 1, 0]) * s))
    m = fm.matchit("t ~ x", data=d, method="full", min_controls=1, max_controls=1,
                   distance=d.x.to_numpy())
    assert m.solver_info[0]["objective"] == 0.0
    assert sub_of(m).tolist() == [0, 1, 1, 0] or same_partition(sub_of(m), np.array([0, 1, 1, 0]))


def _lex_reference(D):
    """Maximum-cardinality, then minimum-cost assignment of rows to columns of D (inf =
    forbidden), by an independent dense solve with a forbidden-pair penalty."""
    from scipy.optimize import linear_sum_assignment
    fin = np.isfinite(D)
    big = (np.abs(D[fin]).sum() + 1.0) * (D.shape[0] + 1) if fin.any() else 1.0
    C = np.where(fin, D, big)
    r, c = linear_sum_assignment(C)
    ok = fin[r, c]
    return int(ok.sum()), float(D[r[ok], c[ok]].sum())


def test_hall_violation_returns_maximum_partial_matching():
    """Example: rows 1 and 2 can only use control 4 (antiexact). No complete pair
    matching exists; the result must be flagged and be a maximum matching of minimum cost:
    (2,4) and (3,5), cost 4."""
    d = pd.DataFrame(dict(t=[1, 1, 1, 0, 0, 0], a=[0, 0, 1, 1, 0, 0]))
    with pytest.warns(UserWarning, match="impossible"):
        m = fm.matchit("t ~ a", data=d, method="optimal",
                       distance=np.arange(6, dtype=float), antiexact=["a"])
    si = m.solver_info[0]
    assert si["status"] == "optimal (maximum partial matching)"
    assert si["n_matched"] == 2 and si["n_required"] == 3
    assert si["objective"] == pytest.approx(4.0)
    sub = sub_of(m)
    assert sub[0] < 0 and sub[5] < 0 and sub[1] == sub[3] and sub[2] == sub[4]


def test_constrained_full_reports_unfillable_slots():
    d = pd.DataFrame(dict(t=[1, 1, 1, 0, 0, 0], a=[0, 0, 1, 1, 0, 0]))
    with pytest.warns(UserWarning, match="cannot be made"):
        m = fm.matchit("t ~ a", data=d, method="full", min_controls=1, max_controls=1,
                       distance=np.arange(6, dtype=float), antiexact=["a"])
    assert m.solver_info[0]["status"].startswith("infeasible")


def _deficient_draws():
    """The 125 random antiexact problems (5 seeds x 25 draws) used below, with their
    independent lexicographic optimum (number of pairs, cost)."""
    out = []
    for seed in range(5):
        rng = np.random.default_rng(seed)
        for _ in range(25):
            nt = int(rng.integers(2, 6))
            nc = int(rng.integers(nt, 8))
            t = np.r_[np.ones(nt, int), np.zeros(nc, int)]
            a = rng.integers(0, 2, nt + nc)
            x = rng.random(nt + nc)
            D = np.abs(x[:nt, None] - x[None, nt:])
            D[a[:nt, None] == a[None, nt:]] = np.inf            # antiexact forbids equal a
            n_ref, c_ref = _lex_reference(D)
            out.append((seed, nt, t, a, x, n_ref, c_ref))
    return out


def test_deficient_subsets_match_independent_lexicographic_optimum():
    """Random antiexact patterns (often violating Hall's condition without isolated
    vertices): the number matched and the cost must equal an independent dense solve.
    The denominators are fixed: 125 distinct problems, of which 77 admit a complete pair
    matching, 46 only a partial one and 2 no pair at all; each is solved through two
    distance interfaces (246 solves with at least one pair, 92 of them partial, plus 4
    solves of the no-pair problems)."""
    draws = _deficient_draws()
    kinds = {"complete": 0, "partial": 0, "none": 0}
    solves = {"complete": 0, "partial": 0, "none": 0}
    for seed, nt, t, a, x, n_ref, c_ref in draws:
        kind = "none" if n_ref == 0 else ("partial" if n_ref < nt else "complete")
        kinds[kind] += 1
        d = pd.DataFrame(dict(t=t, a=a, x=x))
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            for kw in (dict(distance=x), dict(distance="euclidean")):
                solves[kind] += 1
                if kind == "none":
                    # no allowed pair: the run stops, as MatchIt does, after flagging every
                    # required match as impossible
                    with pytest.raises(ValueError, match="No matches were found"):
                        fm.matchit("t ~ x", data=d, method="optimal", antiexact=["a"], **kw)
                    continue
                m = fm.matchit("t ~ x", data=d, method="optimal", antiexact=["a"], **kw)
                sub = sub_of(m)
                si = m.solver_info[0]
                assert si["n_matched"] == n_ref
                partial = si["status"] == "optimal (maximum partial matching)"
                assert partial == (n_ref < nt)
                assert cost_from_subclass(t, x, sub) == pytest.approx(c_ref, abs=1e-12)
                assert si["lower_bound"] <= c_ref + 1e-12
    assert len(draws) == 125
    assert kinds == {"complete": 77, "partial": 46, "none": 2}
    assert solves == {"complete": 154, "partial": 92, "none": 4}
