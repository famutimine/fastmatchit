"""R's `.` in formulas: every column except the treatment, with `- name` removals."""
import numpy as np
import pandas as pd
import pytest

import fastmatchit as fm
from fastmatchit import _design as D


@pytest.fixture
def df():
    rng = np.random.default_rng(3)
    n = 400
    d = pd.DataFrame({"x1": rng.normal(size=n), "x2": rng.normal(size=n),
                      "grp": rng.choice(["a", "b", "c"], n), "re.74": rng.normal(size=n),
                      "my var": rng.normal(size=n), "id": np.arange(n)})
    d["treat"] = (rng.random(n) < 1 / (1 + np.exp(-d.x1))).astype(int)
    return d


def test_expand_dot_text(df):
    cols = list(df.columns)
    assert D.expand_dot("treat", "x1 + x2", cols) == "x1 + x2"
    assert D.expand_dot("treat", ". - id", cols) == "x1 + x2 + grp + re.74 + `my var`"
    assert D.expand_dot("treat", ". - id - grp", cols) == "x1 + x2 + re.74 + `my var`"
    assert D.expand_dot("treat", ". - (id + grp + `my var`)", cols) == "x1 + x2 + re.74"
    assert D.expand_dot("treat", ". - id - grp - `my var`", cols) == "x1 + x2 + re.74"
    assert D.expand_dot("treat", ". + I(x1**2) - id", cols).endswith("+ I(x1**2)")
    assert D.expand_dot("treat", ". - id - 1", cols).endswith("- 1")
    assert D.expand_dot("treat", "np.log(x2**2 + 0.5)", cols) == "np.log(x2**2 + 0.5)"


def test_dot_matches_explicit_formula(df):
    explicit = fm.matchit("treat ~ x1 + x2 + grp + re.74 + `my var`", data=df)
    dotted = fm.matchit("treat ~ . - id", data=df)
    assert np.array_equal(dotted.weights, explicit.weights)
    assert dotted.formula == "treat ~ x1 + x2 + grp + re.74 + `my var`"
    e1 = dotted.estimate_effect("x2").estimate
    e2 = explicit.estimate_effect("x2").estimate
    assert np.allclose(e1, e2)


def test_dot_with_nothing_left(df):
    with pytest.raises(ValueError):
        fm.matchit("treat ~ . - x1 - x2 - grp - re.74 - `my var` - id", data=df)
