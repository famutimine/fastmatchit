"""estimate_effect() against R: lm() + sandwich + g-computation (avg_comparisons).

tests/fixtures/effect_reference.json holds R results on fastmatchit's own matched sets
(written by tests/effect_export.py, computed by tests/effect_reference.R with R 4.6.1,
sandwich and marginaleffects; versions are stored in the file). The constants in R below are
the earlier references for the nearest-neighbor cases (R 4.6.1, MatchIt 4.8.2, sandwich 3.1.3,
contrast computed by hand on R's own matches, which equal fastmatchit's here).
"""
import json
import pathlib
import sys
import numpy as np
import pandas as pd
import pytest
import scipy.stats as st

import fastmatchit as fm
import fastmatchit._effect as effect_mod

sys.path.insert(0, str(pathlib.Path(__file__).parent))
from effect_cases import CASES, matched  # noqa: E402

REF_FILE = pathlib.Path(__file__).parent / "fixtures" / "effect_reference.json"
F = "treat ~ age + educ + race + married + nodegree + re74 + re75"
R = {  # (estimate, std_error)
    "nearest_cluster": (1121.17723044, 752.4192805),
    "nearest_nocov": (894.36748027, 705.2297641),
    "replace_hc3": (1919.84671553, 952.9889970),
    "replace_matches_2way": (1919.84671553, 861.9473018),
    "nearest_hc1": (1121.17723044, 807.4426390),
    "nearest_const": (1121.17723044, 837.4478053),
}


@pytest.fixture(scope="module")
def d():
    return fm.load_lalonde()


def close(r, key):
    est, se = R[key]
    assert r.estimate == pytest.approx(est, rel=1e-8)
    assert r.std_error == pytest.approx(se, rel=1e-7)


def test_nearest(d):
    m = fm.matchit(F, data=d)
    close(m.estimate_effect("re78", vcov="cluster"), "nearest_cluster")
    close(m.estimate_effect("re78", covariates=False, vcov="cluster"), "nearest_nocov")
    close(m.estimate_effect("re78", vcov="HC1"), "nearest_hc1")
    close(m.estimate_effect("re78", vcov="const"), "nearest_const")


def test_replacement(d):
    mr = fm.matchit(F, data=d, replace=True, ratio=2)
    r = mr.estimate_effect("re78")
    assert r.vcov == "HC3"
    close(r, "replace_hc3")
    r2 = mr.estimate_effect("re78", data=mr.get_matches())
    assert r2.cluster == ["subclass", "id"]
    close(r2, "replace_matches_2way")


@pytest.mark.skipif(not REF_FILE.exists(), reason="R effect reference not generated")
@pytest.mark.parametrize("name", list(CASES))
def test_against_r_on_identical_matched_sets(name, d):
    ref = json.loads(REF_FILE.read_text())[name]
    m, md, ek = matched(name, d)
    r = m.estimate_effect("re78", data=md if CASES[name][1] else None, **ek)
    assert r.estimate == pytest.approx(ref["manual_estimate"], rel=1e-8)
    assert r.std_error == pytest.approx(ref["manual_se"], rel=1e-7 if CASES[name][5] != "CR2" else 2e-6)
    if CASES[name][5] == "CR2":
        assert r.vcov == "CR2"
        assert r.estimate == pytest.approx(ref["cr2_estimate"], rel=1e-8)
        # the full-matching ATE design has a weighted cross-product matrix with condition
        # number about 4e10; two different factorizations in Python agree to 1e-9, and the
        # largest relative difference from clubSandwich is 8e-7 (both quantities)
        assert r.std_error == pytest.approx(ref["cr2_se"], rel=2e-6)
        assert r.df == pytest.approx(ref["cr2_df"], rel=2e-6)
    if "me_estimate" in ref:
        assert r.estimate == pytest.approx(ref["me_estimate"], rel=1e-7)
        assert r.std_error == pytest.approx(ref["me_se"], rel=1e-6)


def test_result_object(d):
    m = fm.matchit(F, data=d)
    r = fm.estimate_effect(m, "re78", conf_level=0.9)
    df = r.to_frame()
    assert list(df.columns[:3]) == ["estimand", "estimate", "std_error"]
    assert r.conf_low < r.estimate < r.conf_high
    assert "ATT" in repr(r) and "(Intercept)" in r.coefficients.index
    assert r.n == int((m.weights > 0).sum())


def test_ate_full_and_subclass(d):
    for kw in (dict(method="full", estimand="ATE"), dict(method="subclass", estimand="ATE")):
        m = fm.matchit(F, data=d, **kw)
        r = m.estimate_effect("re78")
        assert np.isfinite(r.estimate) and r.std_error > 0
    assert fm.matchit(F, data=d, method="subclass").estimate_effect("re78").vcov == "HC3"


def test_errors(d):
    m = fm.matchit(F, data=d)
    with pytest.raises(ValueError):
        m.estimate_effect("not_a_column")
    with pytest.raises(ValueError):
        m.estimate_effect("re78", vcov="HC9")


# ---------------------------------------------------------------- inference guards

def test_single_cluster_is_rejected():
    import fastmatchit as fm
    l = fm.load_lalonde()
    l["only"] = 1
    m = fm.matchit("treat ~ age + educ + race + married + nodegree + re74 + re75", data=l)
    with pytest.raises(ValueError, match="at least two clusters"):
        m.estimate_effect("re78", vcov="cluster", cluster="only")


def test_few_clusters_warn_and_are_reported():
    import fastmatchit as fm
    l = fm.load_lalonde()
    l["g"] = np.arange(len(l)) % 5
    m = fm.matchit("treat ~ age + educ + race + married + nodegree + re74 + re75", data=l)
    with pytest.warns(UserWarning, match="few clusters"):
        e = m.estimate_effect("re78", vcov="cluster", cluster="g")
    assert e.n_clusters == {"g": 5}
    assert np.isfinite(e.std_error)


def test_negative_contrast_variance_gives_no_inference(monkeypatch):
    import fastmatchit as fm
    from fastmatchit import _effect
    l = fm.load_lalonde()
    m = fm.matchit("treat ~ age + educ", data=l)
    monkeypatch.setattr(_effect, "_vcov", lambda X, *a, **k: -np.eye(X.shape[1]))
    with pytest.warns(UserWarning, match="negative"):
        e = m.estimate_effect("re78", vcov="cluster")
    assert np.isnan(e.std_error) and np.isnan(e.conf_low) and np.isnan(e.p_value)


def test_no_residual_degrees_of_freedom():
    import fastmatchit as fm
    d = pd.DataFrame(dict(t=[1, 0, 1, 0], x=[0.1, 0.2, 0.3, 0.5], y=[1., 2., 3., 4.]))
    m = fm.matchit("t ~ x", data=d, distance=d.x.to_numpy())
    with pytest.raises(ValueError, match="degrees of freedom"):
        m.estimate_effect("y", vcov="HC1")


def test_contrast_vector_is_target_mean_of_design_difference():
    import fastmatchit as fm
    l = fm.load_lalonde()
    m = fm.matchit("treat ~ age + educ", data=l, method="full")
    e = m.estimate_effect("re78")
    md = m.match_data()
    tr = md[md.treat == 1]
    wt = tr.weights / tr.weights.sum()
    assert e.contrast["treat"] == 1.0
    assert e.contrast["treat:age"] == pytest.approx((wt * tr.age).sum())
    assert e.contrast["age"] == 0.0


def test_reference_file_covers_every_case():
    ref = json.loads(REF_FILE.read_text())
    assert set(k for k in ref if not k.startswith("_")) == set(CASES)


def test_nonestimable_contrast_is_refused():
    """Example: x = t*x on every row, so (0,0,1,-1) is in the null space of
    (1, t, x, t:x) and has inner product -0.5 with the ATT contrast."""
    d = pd.DataFrame(dict(t=[1, 1, 0, 0] * 20, x=[0, 1, 0, 0] * 20))
    d["y"] = np.random.default_rng(15).standard_normal(80)
    m = fm.matchit("t ~ x", data=d, distance=np.zeros(80), method="nearest")
    with pytest.raises(ValueError, match="not estimable"):
        m.estimate_effect("y")
    # a common slope identifies the effect
    assert np.isfinite(m.estimate_effect("y", interaction=False).estimate)


def test_estimable_rank_deficiency_is_accepted(d):
    """A duplicated covariate is aliased but leaves the contrast identified."""
    d = d.copy()
    d["age2"] = 2 * d["age"]
    m = fm.matchit(F, data=d)
    r1 = m.estimate_effect("re78", covariates=["age", "educ"])
    r2 = m.estimate_effect("re78", covariates=["age", "age2", "educ"])
    assert r2.estimate == pytest.approx(r1.estimate, rel=1e-10)
    assert r2.std_error == pytest.approx(r1.std_error, rel=1e-8)


def test_cr2_reduces_to_hc2_for_singletons_without_weights():
    rng = np.random.default_rng(3)
    n = 200
    d = pd.DataFrame(dict(t=rng.integers(0, 2, n), x=rng.normal(size=n)))
    d["y"] = d.t + d.x + rng.normal(size=n)
    m = fm.matchit("t ~ x", data=d, method=None)
    md = m.match_data()
    md["one"] = np.arange(n)
    a = m.estimate_effect("y", data=md, vcov="CR2", cluster="one", estimand="ATE")
    b = m.estimate_effect("y", data=md, vcov="HC2", estimand="ATE")
    assert a.std_error == pytest.approx(b.std_error, rel=1e-10)


# ------------------------------------------------------------------ units, singular CR2 blocks

def _alias_design(s):
    return pd.DataFrame({"t": [1, 1, 0, 0] * 20, "x": np.tile([0, 1, 0, 0], 20) * s,
                         "y": np.random.default_rng(15).normal(size=80)})


@pytest.mark.parametrize("blocked", [False, True])
@pytest.mark.parametrize("s", [1.0, 1e-5, 1e-7, 1e-8, 1e-10, 1e8])
def test_nonestimable_contrast_refused_in_any_units(s, blocked, monkeypatch):
    """x equals t*x on every matched row, so (0, 0, 1, -1) is a null vector at every scale
    and the ATT contrast (0, 1, 0, s/2) is not orthogonal to it: the error may not depend on
    the units of x, on the ordinary or on the blocked (large-data) path."""
    import fastmatchit._effect as E
    if blocked:
        monkeypatch.setattr(E, "_LARGE", 10)
    m = fm.matchit("t ~ x", data=_alias_design(s), distance=np.zeros(80))
    with pytest.raises(ValueError, match="not estimable"):
        m.estimate_effect("y")


@pytest.mark.parametrize("blocked", [False, True])
@pytest.mark.parametrize("s", [1.0, 1e-9, 1e9])
def test_estimable_duplicate_column_is_unit_free(s, blocked, monkeypatch):
    import fastmatchit._effect as E
    if blocked:
        monkeypatch.setattr(E, "_LARGE", 10)
    t = np.repeat([1, 0], 40)
    x = np.tile([0.0, 1.0], 40)
    base = None
    for scale in (1.0, s):
        d = pd.DataFrame(dict(t=t, x=x * scale, z=x * scale,
                              y=2 * t + np.random.default_rng(99).normal(size=80)))
        for f in ("t ~ x", "t ~ x + z"):
            e = fm.matchit(f, data=d, distance=np.zeros(80)).estimate_effect("y")
            v = np.array([e.estimate, e.std_error, e.df])
            if base is None:
                base = v
            assert v == pytest.approx(base, rel=1e-7, abs=1e-10)


def test_zero_interaction_column_ate():
    """No treated unit varies in x: the ATE needs the x slope among the treated and is
    refused, while the ATT (x is zero on the treated) is estimable."""
    d = pd.DataFrame(dict(t=[1] * 20 + [0] * 20, x=[0] * 20 + list(range(20)),
                          y=np.random.default_rng(1).normal(size=40)))
    m = fm.matchit("t ~ x", data=d, distance=np.zeros(40))
    assert np.isfinite(m.estimate_effect("y", estimand="ATT").estimate)
    with pytest.raises(ValueError, match="not estimable"):
        m.estimate_effect("y", estimand="ATE")


def _support_design(n_control_x1):
    """40 fixed pairs; 20 treated and n_control_x1 controls have x = 1."""
    t = np.repeat([1, 0], 40)
    x = np.r_[np.arange(40) < 20, np.arange(40) < n_control_x1].astype(int)
    d = pd.DataFrame(dict(t=t, x=x, y=2 * t + np.random.default_rng(11).normal(size=80)))
    return fm.matchit("t ~ x", data=d, distance=np.zeros(80))


def test_cr2_withholds_inference_when_a_singular_block_carries_the_contrast():
    """One control with x = 1: the regression fits it exactly, so CR2 misses its share of
    the variance, 0.25 / (1/40 + 1/4 + 1/156) = 0.888. The estimate is kept, inference is
    withheld with an explanation."""
    with pytest.warns(UserWarning, match="CR2 inference unavailable"):
        e = _support_design(1).estimate_effect("y")
    assert np.isfinite(e.estimate)
    for v in (e.std_error, e.p_value, e.conf_low, e.conf_high):
        assert not np.isfinite(v)
    share = 0.25 / (1 / 40 + 1 / 4 + 1 / 156)
    assert e.diagnostics["cr2_lost_variance_share"] == pytest.approx(share, rel=1e-10)
    assert e.notes


def test_cr2_low_df_warning_and_balanced_control():
    with pytest.warns(UserWarning, match="degrees of freedom are very small"):
        e = _support_design(2).estimate_effect("y")
    assert 1 < e.df < 2 and np.isfinite(e.std_error)
    assert e.diagnostics["cr2_lost_variance_share"] < 1e-12
    e = _support_design(20).estimate_effect("y")
    assert e.vcov == "CR2" and e.df == pytest.approx(38, abs=1e-6) and not e.notes


def test_exported_statistic_names_its_reference_law():
    L = fm.load_lalonde()
    e = fm.matchit("treat ~ age + educ + race + married + nodegree + re74 + re75", data=L,
                   method="full").estimate_effect("re78")
    f = e.to_frame()
    assert "z" not in f.columns and "statistic" in f.columns
    assert f["distribution"].iloc[0] == "t" and f["df"].iloc[0] == pytest.approx(e.df)
    q = st.t.ppf(0.975, e.df)
    assert [e.conf_low, e.conf_high] == pytest.approx([e.estimate - q * e.std_error,
                                                       e.estimate + q * e.std_error])
    assert e.p_value == pytest.approx(2 * st.t.sf(abs(e.statistic), e.df))
    e2 = fm.matchit("treat ~ age + educ", data=L).estimate_effect("re78", vcov="HC1")
    f2 = e2.to_frame()
    assert f2["distribution"].iloc[0] == "normal" and np.isnan(f2["df"].iloc[0])


# ---------------------------------------------------------------- affine recoding (round 4)

def _affine_run(t, x):
    d = pd.DataFrame(dict(t=t, x=x, y=np.random.default_rng(15).normal(size=len(t))))
    return fm.matchit("t ~ x", data=d, distance=np.zeros(len(t))).estimate_effect("y")


@pytest.mark.parametrize("blocked", [False, True])
def test_affine_recoding_does_not_change_estimability_or_inference(blocked, monkeypatch):
    """A covariate shifted by a constant (either sign) and rescaled gives the same effect,
    standard error and df, on both computational paths; an alias stays refused."""
    if blocked:
        monkeypatch.setattr(effect_mod, "_LARGE", 10)
    t = np.tile([1, 1, 0, 0], 20)
    ref = None
    for a in (0, 250000, -250000, 500000, 2000000, -2000000):
        for scale in (1.0, 1e-4, 1e5):
            with pytest.raises(ValueError, match="not estimable"):
                _affine_run(t, scale * (a + np.tile([0., 1., 0., 0.], 20)))
            e = _affine_run(t, scale * (a + np.tile([0., 1., 0., 1.], 20)))
            v = np.array([e.estimate, e.std_error, e.df])
            assert np.all(np.isfinite(v)) and not e.notes
            if ref is None:
                ref = v
                assert v == pytest.approx([-0.3752990492, 0.2088804152, 38], rel=1e-6)
            assert v == pytest.approx(ref, rel=1e-6, abs=1e-9)


@pytest.mark.parametrize("nt,nc", [(1, 20), (20, 1)])
def test_cr2_withholds_inference_for_either_singleton_orientation(nt, nc):
    """A single treated (or control) unit at x = 1 is fitted exactly. Its variance is not
    identified, so default inference is withheld however small the working-model share
    (0.86% for the rare treated cell)."""
    t = np.repeat([1, 0], 40)
    x = np.r_[np.arange(40) < nt, np.arange(40) < nc].astype(float)
    with pytest.warns(UserWarning, match="CR2 inference unavailable"):
        e = _affine_run(t, x)
    assert np.isfinite(e.estimate)
    for v in (e.std_error, e.p_value, e.conf_low, e.conf_high):
        assert not np.isfinite(v)
    assert e.diagnostics["cr2_lost_variance_share"] > effect_mod.CR2_UNSUPPORTED_TOL
    assert "identity" in e.diagnostics["working_model"]


def test_cr2_df_within_one_and_rank():
    L = fm.load_lalonde()
    for method in ("full", "nearest", "optimal"):
        e = fm.matchit("treat ~ age + educ + race + married + nodegree + re74 + re75",
                       data=L, method=method).estimate_effect("re78")
        assert 1 <= e.df <= min(sum(e.n_clusters.values()), e.df_resid)


def test_working_model_share_understates_heteroskedastic_loss():
    """Section 3.7: one treated unit at x = 1 among 40 pairs. The working-model share is 0.86%;
    with a singleton standard deviation of 10 the expected CR2 variance misses 46% of the true
    conditional variance, so the share is not a bound and inference is withheld."""
    t = np.repeat([1, 0], 40)
    x = np.r_[np.arange(40) < 1, np.arange(40) < 20].astype(float)
    d = pd.DataFrame(dict(t=t, x=x, y=np.zeros(80)))
    m = fm.matchit("t ~ x", data=d, distance=np.zeros(80))
    md = m.match_data()
    with pytest.warns(UserWarning, match="CR2 inference unavailable"):
        e = m.estimate_effect("y")
    assert e.diagnostics["cr2_lost_variance_share"] == pytest.approx(0.0086133, rel=1e-4)
    a = md.t.to_numpy(float)
    xc = md.x.to_numpy(float) - md.x[a == 1].mean()
    X = np.c_[np.ones(80), a, xc, a * xc]
    c = np.array([0, 1, 0, 0.0])
    Mx = np.linalg.inv(X.T @ X)
    h = X @ Mx @ c
    codes = pd.factorize(md.subclass)[0]
    _, _, _, p = effect_mod._cr2(X, np.ones(80), np.zeros(80), codes, codes.max() + 1, c,
                                 return_p=True)
    IH = np.eye(80) - X @ Mx @ X.T
    sig = np.ones(80)
    sig[np.nonzero((a == 1) & (md.x.to_numpy() == 1))[0][0]] = 10.0
    S = IH @ np.diag(sig ** 2) @ IH.T
    expected = sum(p[codes == g] @ S[np.ix_(codes == g, codes == g)] @ p[codes == g]
                   for g in range(codes.max() + 1))
    assert 1 - expected / (h ** 2 * sig ** 2).sum() == pytest.approx(0.4649, abs=5e-4)
