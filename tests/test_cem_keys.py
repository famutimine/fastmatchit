"""Regression tests for compact CEM keys, label order and finite inputs."""
import numpy as np
import pandas as pd
import pytest

import fastmatchit as fm
from fastmatchit._exactcem import cem_strata


def test_wide_joint_codes_overflow_and_row_blocks():
    rng = np.random.default_rng(913)
    a = rng.integers(0, 4, (4351, 90))
    x = np.repeat(a, 2, axis=0)
    t = np.arange(len(x)) % 2
    x[0] = 3
    x[1] = 0
    # Independent tuple oracle, including two unmatched strata.
    keys = list(map(tuple, x))
    kept = sorted(set(keys[::2]).intersection(keys[1::2]))
    labels = dict(zip(kept, range(len(kept))))
    expected = [labels.get(k, -1) for k in keys]
    np.testing.assert_array_equal(cem_strata(t, pd.DataFrame(x), 4), expected)


def test_boundary_and_non_alphabetical_categories():
    f = pd.DataFrame({"x": np.repeat([0., .25, .5, .75, 1.], 2),
                      "g": pd.Categorical(["b"] * 8 + ["a"] * 2, categories=["b", "a"]),
                      "z": 4.0})
    before = f.copy(deep=True)
    t = np.arange(10) % 2
    for cuts in [4, {"x": [.25, .5, .75], "z": 1}]:
        np.testing.assert_array_equal(cem_strata(t, f, cuts), np.repeat(np.arange(5), 2))
    pd.testing.assert_frame_equal(f, before)


@pytest.mark.parametrize("bad", [np.inf, -np.inf, np.nan])
def test_invalid_large_column(bad):
    d = pd.DataFrame({"x": np.arange(65537, dtype=float), "t": np.arange(65537) % 2})
    d.loc[8192, "x"] = bad
    with pytest.raises(ValueError, match="non-finite"):
        fm.matchit("t ~ x", data=d, method="cem", cutpoints=4)


@pytest.mark.parametrize("estimand", ["ATT", "ATC", "ATE"])
def test_large_frame_strided(estimand):
    values = np.random.default_rng(712).normal(size=(65538, 3))
    df = pd.DataFrame(values, columns=list("abc"), copy=False)
    df["t"] = np.arange(len(df)) % 2
    expected = cem_strata(df.t.values, df[list("abc")], 6)
    m = fm.matchit("t ~ a + b + c", data=df, method="cem", cutpoints=6, estimand=estimand)
    np.testing.assert_array_equal(m.subclass.cat.codes, expected)



def test_truncated_bin_count_cannot_erase_earlier_strata():
    frame = pd.DataFrame({"a": [0, 0, 1, 1], "b": [0, 1, 0, 1]})
    result = cem_strata(np.arange(4) % 2, frame, {"a": 2, "b": 0.5})
    np.testing.assert_array_equal(result, [0, 0, 1, 1])
