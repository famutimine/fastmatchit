"""Trace generalized full matching, k:k CEM and Cauchit decisions on the reference grid."""
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np
import pandas as pd

from grid import DATASETS
from fastmatchit import matchit
from fastmatchit import _quick as q
from fastmatchit._design import covs_matrix
from fastmatchit._distance import transform_covariates

HERE = Path(__file__).resolve().parent
FIX = HERE.parent / "fixtures"
WITNESS = FIX / "tie_replay.npz"
DATA = ("lalonde", "lalonde_dw", "ggi")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def build(rscript):
    from ledger import data
    evidence = {}
    for ds in DATA:
        f = DATASETS[ds]["formula"]
        d = data(ds)
        with tempfile.TemporaryDirectory() as temp:
            def read(name):
                return np.fromfile(Path(temp) / name, dtype="<f8")

            def run(step):
                subprocess.run([rscript, "--vanilla", HERE / "witness.R", ds, f,
                                FIX / "data" / (ds + ".csv"), step], cwd=temp, check=True)

            if ds == "ggi":
                score = matchit(f, data=d, link="cauchit").distance
                np.asarray(score, dtype="<f8").tofile(Path(temp) / "python")
                evidence["python"] = np.asarray(score)
            run("graph")
            nn = read("nn").astype(int)
            seeds = q.find_seeds_inwards_updating(np.arange(len(nn)+1), nn, len(nn))
            seeds.astype("<f8").tofile(Path(temp) / "seeds")
            run("seeds")
            for name in ("nn", "score", "join"):
                evidence[ds+"_"+name] = read(name)
            if ds == "ggi":
                for name in ("cauchit", "fit", "cross", "strata", "coordinates"):
                    evidence[name] = read(name)
    np.savez_compressed(WITNESS, **evidence)


def canonical(labels):
    return pd.factorize(np.asarray(labels))[0]


def check_weights(labels, t, estimand, actual):
    # Independent subclass count formulas, normalized within each treatment arm.
    num = np.bincount(labels)
    nt = np.bincount(labels, weights=t)
    nc = num - nt
    require(np.all((nc > 0) & (nt > 0)), "empty treatment arm in subclass")
    expected = np.empty(len(t))
    for k, denom in enumerate((nc, nt)):
        rows = t == k
        expected[rows] = ((nt if estimand == "ATT" else num) / denom)[labels[rows]]
        expected[rows] /= expected[rows].mean()
    np.testing.assert_allclose(expected, actual, atol=1e-10, rtol=0)


def graph(x, t, nn=None, join=None):
    n = len(x)
    ids = np.arange(n)
    own = np.empty(n, dtype=int)
    for k in (0, 1):
        u, v = ids[t == k], ids[t != k]
        own[u] = q._nearest_in(x[u, None], x[v, None], v)[1]
        # Check the actual minimum independently of the search implementation.
        for start in range(0, len(u), 256):
            rows = u[start:start+256]
            best = np.abs(x[rows, None]-x[v]).min(axis=1)
            np.testing.assert_array_equal(best, np.abs(x[rows]-x[own[rows]]))
    if nn is None:
        nn = own
    require(np.all((nn >= 0) & (nn < n)) and np.all(t[nn] != t), "invalid arc")
    np.testing.assert_array_equal(x[own], x[nn])
    seeds = q.find_seeds_inwards_updating(np.arange(n+1), nn, n)
    lab = np.full(n, -1)
    lab[seeds] = lab[nn[seeds]] = np.arange(len(seeds))
    un = ids[lab < 0]
    nearest = q._nearest_in(x[un, None], x[seeds, None], seeds)[1]
    if join is None:
        target = nearest
    else:
        target = join[un]
        require(np.isin(target, seeds).all(), "invalid seed")
        np.testing.assert_array_equal(x[nearest], x[target])
    for start in range(0, len(un), 256):
        sl = slice(start, start+256)
        best = np.abs(x[un[sl], None]-x[seeds]).min(axis=1)
        np.testing.assert_array_equal(best, np.abs(x[un[sl]]-x[target[sl]]))
    lab[un] = lab[target]
    return canonical(lab), len(seeds), int((nn != own).sum()), int((target != nearest).sum())


def verify_quick(ds, m, ref, t, est):
    with np.load(WITNESS) as z:
        x = z[ds+"_score"]
        np.testing.assert_allclose(x, ref["distance"], atol=1e-13, rtol=0)
        py, _, _, _ = graph(x, t)
        replay, ns, arcs, joins = graph(x, t, z[ds+"_nn"].astype(int), z[ds+"_join"].astype(int))
    np.testing.assert_array_equal(py, canonical(m.subclass))
    np.testing.assert_array_equal(replay, canonical(ref["subclass"]))
    check_weights(py, t, est, m.weights)
    check_weights(replay, t, est, ref["weights"])
    require(arcs + joins > 0, "no tied choices")
    return dict(seeds=ns, tied_arcs=arcs, tied_joins=joins)


def verify_cem(d, t, py, r):
    cols = DATASETS["ggi"]["formula"].split("~")[1].strip().split(" + ")
    a = covs_matrix(d[cols], factor_scale=1/np.sqrt(2)).values
    mp = transform_covariates(a, treat=t)
    with np.load(WITNESS) as z:
        mr = z["coordinates"].reshape(len(t), -1, order="F")
        strata = z["strata"]
    plain = matchit(DATASETS["ggi"]["formula"], data=d, method="cem")
    np.testing.assert_array_equal(canonical(strata), canonical(plain.subclass))
    require(set(py) == set(r) == set(np.flatnonzero(t)), "different focal rows")
    used = [set(), set()]
    gaps = []
    changes = []
    for i in sorted(py):
        if py[i] != r[i]:
            changes.append(i)
        for side, mapping in enumerate((py, r)):
            eligible = np.flatnonzero((t == 0) & (strata == strata[i]))
            eligible = np.array([k for k in eligible if k not in used[side]], int)
            if not len(eligible):
                require(not mapping[i], "match without available controls")
                continue
            require(len(mapping[i]) == 1 and mapping[i][0] in eligible, "invalid control")
            pick = mapping[i][0]
            for mat in (mp, mr):
                distances = np.linalg.norm(mat[eligible]-mat[i], axis=1)
                gaps.append(float(distances[eligible == pick][0] - distances.min()))
                if py[i] != r[i]:
                    for other in (py[i], r[i]):
                        require(len(other) == 1 and other[0] in eligible, "different eligibility")
                        gaps.append(float(distances[eligible == other[0]][0] - distances.min()))
            used[side].add(pick)
    require(len(changes) > 0 and max(gaps) <= 1e-12, "nonminimal control")
    return dict(tied_choices=len(changes), max_regret=max(gaps),
                focal_rows=" ".join(str(int(k)+1) for k in changes))


if __name__ == "__main__":
    build(sys.argv[1])

