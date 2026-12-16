"""estimate_effect() against R: lm() + sandwich + g-computation (avg_comparisons).

Reference values from R 4.x with MatchIt 4.7.2 and sandwich, computed by
tests/effect_reference.R on the lalonde data.
"""
import numpy as np
import pandas as pd
import pytest

import fastmatchit as fm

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
    close(m.estimate_effect("re78"), "nearest_cluster")
    close(m.estimate_effect("re78", covariates=False), "nearest_nocov")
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
