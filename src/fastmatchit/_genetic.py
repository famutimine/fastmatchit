# SPDX-License-Identifier: GPL-3.0-only
# Translates the genetic search of GenMatch from the R package Matching (GPL-3); see docs/PROVENANCE.md.
"""Genetic matching (method = 'genetic'), after Diamond & Sekhon's GenMatch.

A genetic algorithm searches covariate weights W (diagonal, in [min_weight, max_weight])
for the distance d(i, j)^2 = sum_k W_k (z_ik - z_jk)^2 on standardized covariates,
maximizing balance lexically: the sorted vector of balance p-values (paired t-tests and
KS tests on every covariate), smallest first. Each fitness evaluation is one full
nearest-neighbour match run by the compiled kernel, so populations evaluate quickly.
"""
from __future__ import annotations

import numpy as np
from scipy import stats

from . import _design as D
from ._nearest import nn_match, nn_order
from ._weights import weights_from_mm, weights_from_subclass, subclass_from_mm


def _balance_pvals(B, t, w, sort_idx, is_bin, ks=True):
    """t-test and KS p-values for every column of B (matched sample with weights w)."""
    i1, i0 = t == 1, t == 0
    w1, w0 = w * i1, w * i0
    s1, s0 = w1.sum(), w0.sum()
    if s1 <= 0 or s0 <= 0:
        return np.zeros(1)
    m1 = (B * w1[:, None]).sum(0) / s1
    m0 = (B * w0[:, None]).sum(0) / s0
    v1 = (w1[:, None] * (B - m1) ** 2).sum(0) / s1
    v0 = (w0[:, None] * (B - m0) ** 2).sum(0) / s0
    n1 = s1 ** 2 / np.sum(w1 ** 2)
    n0 = s0 ** 2 / np.sum(w0 ** 2)
    se = np.sqrt(v1 / max(n1 - 1, 1) + v0 / max(n0 - 1, 1))
    with np.errstate(divide="ignore", invalid="ignore"):
        tstat = (m1 - m0) / se
    p_t = np.where(se > 0, 2 * stats.t.sf(np.abs(tstat), df=max(min(n1, n0) - 1, 1)),
                   np.where(np.abs(m1 - m0) > 1e-12, 0.0, 1.0))
    out = [p_t]
    if ks:
        cols = np.nonzero(~is_bin)[0]
        if len(cols):
            ne = n1 * n0 / (n1 + n0)
            pk = np.empty(len(cols))
            for a, j in enumerate(cols):
                o = sort_idx[:, j]
                x = B[o, j]
                c1 = np.cumsum(w1[o]) / s1
                c0 = np.cumsum(w0[o]) / s0
                last = np.r_[np.diff(x) != 0, True]
                Dst = np.max(np.abs(c1 - c0)[last])
                pk[a] = stats.kstwobign.sf(Dst * np.sqrt(ne)) if Dst > 0 else 1.0
            out.append(pk)
    return np.sort(np.concatenate(out))


def _lexical_better(a, b, tol=1e-12):
    for x, y in zip(a, b):
        if x > y + tol:
            return True
        if x < y - tol:
            return False
    return False


def genmatch(Zs, t01, eligible, ratio, reuse_max, ord_, B, strata=None, cov_cal_mat=None,
             cov_cal_w=None, ps_caliper=None, distance=None, antiexact=None,
             pop_size=100, max_generations=100, wait_generations=4, min_weight=0.0,
             max_weight=1000.0, starting_values=None, ks=True, rng=None, verbose=False,
             hard_generation_limit=False):
    rng = rng or np.random.default_rng()
    k = Zs.shape[1]
    sort_idx = np.argsort(B, axis=0, kind="stable")
    is_bin = np.all((B == 0) | (B == 1), axis=0)
    nf = int((t01 == 1).sum())
    ratio_vec = np.full(nf, int(ratio), np.int64)
    focal_idx = np.nonzero(t01 == 1)[0]
    cache = {}

    def fitness(wv):
        key = tuple(np.round(wv, 6))
        if key in cache:
            return cache[key]
        M = Zs * np.sqrt(np.maximum(wv, 0) + 1e-12)
        mm, fidx = nn_match(t01, eligible, ratio_vec, reuse_max, "data", mahcovs=M,
                            distance=distance, strata=strata, ps_caliper=ps_caliper,
                            cov_cal_mat=cov_cal_mat, cov_cal_w=cov_cal_w, antiexact=antiexact,
                            ord_=ord_)
        try:
            w = weights_from_mm(mm, fidx, t01)
        except ValueError:
            f = np.zeros(1)
            cache[key] = (f, mm)
            return cache[key]
        f = _balance_pvals(B, t01, w, sort_idx, is_bin, ks=ks)
        cache[key] = (f, mm)
        return cache[key]

    start = np.ones(k) if starting_values is None else np.asarray(starting_values, float)
    pop = rng.uniform(min_weight, max_weight, size=(pop_size, k))
    pop[0] = np.clip(start, min_weight, max_weight)
    fits = [fitness(p)[0] for p in pop]

    def best_index(fs):
        bi = 0
        for i in range(1, len(fs)):
            if _lexical_better(fs[i], fs[bi]):
                bi = i
        return bi

    bi = best_index(fits)
    best, best_fit = pop[bi].copy(), fits[bi]
    no_improve = 0
    gen = 0
    history = [best_fit[0]]
    while True:
        gen += 1
        if gen > max_generations and (hard_generation_limit or no_improve >= wait_generations):
            break
        if no_improve >= wait_generations:
            break
        # rank population lexically
        order = sorted(range(pop_size), key=lambda i: tuple(fits[i]), reverse=True)
        n_elite = max(2, pop_size // 10)
        new = [pop[i].copy() for i in order[:n_elite]]
        new_f = [fits[i] for i in order[:n_elite]]
        rank = np.empty(pop_size, int)
        rank[order] = np.arange(pop_size)

        def pick():
            a, b = rng.integers(0, pop_size, 2)
            return pop[a] if rank[a] < rank[b] else pop[b]

        while len(new) < pop_size:
            op = rng.random()
            p1 = pick()
            if op < 0.35:      # arithmetic / heuristic crossover
                p2 = pick()
                lam = rng.random()
                child = lam * p1 + (1 - lam) * p2
            elif op < 0.55:    # simple (one-point) crossover
                p2 = pick()
                cut = rng.integers(1, k) if k > 1 else 1
                child = np.r_[p1[:cut], p2[cut:]]
            elif op < 0.75:    # non-uniform mutation (shrinking with generations)
                child = p1.copy()
                j = rng.integers(0, k)
                span = (max_weight - min_weight) * (1 - gen / (max_generations + 1)) ** 2
                child[j] += rng.normal(0, max(span, 1e-6) / 4)
            elif op < 0.90:    # uniform mutation
                child = p1.copy()
                child[rng.integers(0, k)] = rng.uniform(min_weight, max_weight)
            else:              # boundary mutation
                child = p1.copy()
                child[rng.integers(0, k)] = min_weight if rng.random() < 0.5 else max_weight
            child = np.clip(child, min_weight, max_weight)
            new.append(child)
            new_f.append(fitness(child)[0])
        pop = np.array(new)
        fits = new_f
        bi = best_index(fits)
        if _lexical_better(fits[bi], best_fit):
            best, best_fit = pop[bi].copy(), fits[bi]
            no_improve = 0
        else:
            no_improve += 1
        history.append(best_fit[0])
        if verbose:
            print(f"generation {gen}: min p-value {best_fit[0]:.4f}")
    return best, best_fit, gen, history


class GenMatchResult:
    def __init__(self, par, value, generations, history):
        self.par, self.value, self.generations, self.history = par, value, generations, history
        self.Weight_matrix = np.diag(par)

    def __repr__(self):
        return f"<GenMatch: {self.generations} generations, min balance p-value {self.value[0]:.4f}>"


def matchit2genetic(ctx):
    est = ctx.estimand
    if est not in ("ATT", "ATC"):
        raise ValueError("estimand must be 'ATT' or 'ATC' for method = 'genetic'")
    focal = 0 if est == "ATC" else 1
    t01 = (ctx.treat == focal).astype(np.int8)
    n = len(t01)
    kw = ctx.kwargs
    discarded = ctx.discarded.copy()
    distance = ctx.distance
    m_order = ctx.m_order
    if distance is None:
        m_order = m_order or "data"
    elif m_order is None:
        m_order = "smallest" if est == "ATC" else "largest"
    replace = bool(ctx.replace)
    reuse_max = 2 ** 31 - 1 if replace else 1
    ratio = int(ctx.ratio)

    B = D.covs_matrix(ctx.covs).values if ctx.covs.shape[1] else None
    if B is None or B.shape[1] == 0:
        raise ValueError("covariates must be specified in the input formula to use genetic matching")
    if ctx.mahcovs_frame is not None:
        X = D.covs_matrix(ctx.mahcovs_frame).values
    elif ctx.is_full_mahalanobis or distance is None:
        X = B
    else:
        X = np.column_stack([B, distance])
    sd = X.std(0, ddof=1)
    sd[sd < 1e-12] = 1.0
    Zs = (X - X.mean(0)) / sd

    strata = None
    if ctx.exact is not None:
        ex = ctx.exact
        cc = np.intersect1d(ex[t01 == 1], ex[t01 == 0])
        if len(cc) == 0:
            raise ValueError("no matches were found")
        discarded |= ~np.isin(ex, cc)
        strata = ex
    cal = ctx.caliper or {}
    ps_cal = cal.get("")
    cov_names = [c for c in cal if c != ""]
    cov_mat = ctx.caliper_covs[cov_names].values if cov_names else None
    cov_w = np.array([cal[c] for c in cov_names]) if cov_names else None

    ord_ = nn_order(m_order, t01, distance, discarded, ctx.rng) if m_order not in ("closest", "farthest") \
        else nn_order("data", t01, distance, discarded, ctx.rng)
    use_genetic = kw.get("use_genetic", True)
    if use_genetic:
        par, val, gens, hist = genmatch(
            Zs, t01, ~discarded, ratio, reuse_max, ord_, B, strata=strata, cov_cal_mat=cov_mat,
            cov_cal_w=cov_w, ps_caliper=ps_cal, distance=distance, antiexact=ctx.antiexact,
            pop_size=int(kw.get("pop_size", 100)), max_generations=int(kw.get("max_generations", 100)),
            wait_generations=int(kw.get("wait_generations", 4)),
            min_weight=float(kw.get("min_weight", 0.0)), max_weight=float(kw.get("max_weight", 1000.0)),
            starting_values=kw.get("starting_values"), ks=bool(kw.get("ks", True)), rng=ctx.rng,
            verbose=ctx.verbose, hard_generation_limit=bool(kw.get("hard_generation_limit", False)))
        obj = GenMatchResult(par, val, gens, hist)
        M = Zs * np.sqrt(par + 1e-12)
    else:
        obj = None
        C = np.corrcoef(X, rowvar=False)
        from ._distance import _ginv, _mahalanobize
        M = _mahalanobize(Zs, _ginv(np.atleast_2d(C)))
    nf = int(t01.sum())
    mm, fidx = nn_match(t01, ~discarded, np.full(nf, ratio, np.int64), reuse_max, "data",
                        mahcovs=M, distance=distance, strata=strata, ps_caliper=ps_cal,
                        cov_cal_mat=cov_mat, cov_cal_w=cov_w, antiexact=ctx.antiexact, ord_=ord_)
    if replace:
        sub = None
        w = weights_from_mm(mm, fidx, t01)
    else:
        sub = subclass_from_mm(mm, fidx, n)
        w = weights_from_subclass(sub, t01, "ATT")
    return dict(match_matrix=mm, focal_idx=fidx, subclass=sub, weights=w, obj=obj)
