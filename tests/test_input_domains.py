"""Input domains for score vectors, sampling weights, calipers and replacement."""
import numpy as np
import pandas as pd
import pytest
import fastmatchit as fm


def design(**kwargs):
    d = pd.DataFrame({"t": np.repeat([1, 0], 40), "x": np.tile(np.arange(40), 2)})
    d["z"] = d.x.astype(float)
    d.loc[0, "z"] = np.nan
    kwargs.setdefault("distance", d.x.to_numpy() / 100.)
    return fm.matchit("t ~ x", data=d, **kwargs)


@pytest.mark.parametrize("value", [np.nan, np.inf, -np.inf])
def test_finite_vector(value):
    with pytest.raises(ValueError, match="distance"):
        design(distance=np.r_[value, np.zeros(79)])


@pytest.mark.parametrize("value", [-1., np.inf, -np.inf, np.nan])
@pytest.mark.parametrize("fitted", [True, False])
def test_weight_domain(value, fitted):
    with pytest.raises(ValueError, match="s_weights"):
        design(s_weights=np.r_[value, np.ones(79)], **({"distance":"glm"} if fitted else {}))


@pytest.mark.parametrize("weights", [np.zeros(80), np.repeat([1., 0.],40), np.ones((80,1))])
def test_invalid_weight_vector(weights):
    with pytest.raises(ValueError, match="s_weights"):
        design(s_weights=weights)


@pytest.mark.parametrize("value", [np.nan, np.inf, -np.inf, {"x":np.nan}, {"z":1.}])
def test_bad_caliper(value):
    with pytest.raises(ValueError, match="caliper"):
        design(caliper=value)


@pytest.mark.parametrize("value", ["False", "True", -1, None])
def test_replacement_is_boolean(value):
    with pytest.raises(ValueError, match="replace"):
        design(replace=value)


def test_supported_values():
    a = design(replace=np.bool_(False), caliper=.01, std_caliper=False)
    b = design(replace=False, caliper=None)
    assert a.match_matrix.equals(b.match_matrix)
    assert np.allclose(a.weights, b.weights)


def test_individual_zero_weight_allowed():
    m = design(s_weights=np.r_[0., np.ones(79)])
    assert m.s_weights.iloc[0] == 0
