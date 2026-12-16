"""match_data(), get_matches(), add_s_weights(), rbind_matchdata()."""
from __future__ import annotations

import numpy as np
import pandas as pd


def match_data(m, group="all", distance="distance", weights="weights", subclass="subclass",
               data=None, include_s_weights=True, drop_unmatched=True):
    """Matched dataset: original data plus distance, weights and subclass columns."""
    data = m.data if data is None else data
    if len(data) != len(m.treat):
        raise ValueError("`data` must have the same number of rows as the original data")
    t = m.treat.values
    keep = np.ones(len(data), bool)
    if drop_unmatched:
        keep &= m.weights.values > 0
    if group == "treated":
        keep &= t == 1
    elif group == "control":
        keep &= t == 0
    elif group != "all":
        raise ValueError("group must be 'all', 'treated' or 'control'")
    # select rows first, so only the matched rows are copied
    out = data.loc[keep].copy() if not keep.all() else data.copy()
    if m.distance is not None:
        out[distance] = m.distance.values[keep]
    w = m.weights.values.copy()
    if m.s_weights is not None and include_s_weights:
        w = w * m.s_weights.values
    out[weights] = w[keep]
    if m.subclass is not None:
        out[subclass] = m.subclass.values[keep]
    return out


def get_matches(m, distance="distance", weights="weights", subclass="subclass", id="id",
                data=None, include_s_weights=True):
    """One row per unit per match (units matched more than once appear more than once)."""
    mm = getattr(m, "_mm", None)
    fidx = getattr(m, "_focal_idx", None)
    if mm is None:
        if m.subclass is not None and m.method in ("optimal", "cardinality", "cem"):
            from ._weights import mm_from_subclass
            focal = 0 if m.estimand == "ATC" else 1
            mm, fidx = mm_from_subclass(np.asarray(m.subclass.cat.codes, np.int64), m.treat.values, focal)
        else:
            raise ValueError("A match matrix must be present to use get_matches()")
    data = m.data if data is None else data
    has = mm[:, 0] >= 0
    mm = mm[has]
    f = fidx[has]
    npair = len(f)
    nmatch = (mm >= 0).sum(1)
    rr, cc = np.nonzero(mm >= 0)
    ctrl_units = mm[rr, cc]
    unit = np.r_[ctrl_units, f]
    sub = np.r_[rr, np.arange(npair)]
    w = np.r_[1.0 / nmatch[rr], np.ones(npair)]
    if m.s_weights is not None and include_s_weights:
        w = w * m.s_weights.values[unit]
    t = m.treat.values[unit]
    order = np.lexsort((-t, sub))
    unit, sub, w = unit[order], sub[order], w[order]
    out = data.iloc[unit].copy()
    lab = np.asarray(m.index)[unit]
    out.insert(0, id, lab)
    if m.distance is not None:
        out[distance] = m.distance.values[unit]
    out[subclass] = pd.Categorical(sub + 1)
    out[weights] = w
    out = out.reset_index(drop=True)
    return out


def add_s_weights(m, s_weights=None, data=None):
    """Attach sampling weights to a MatchIt result (as R's add_s.weights())."""
    if s_weights is None:
        return m
    if isinstance(s_weights, str):
        data = m.data if data is None else data
        s_weights = data[s_weights].values
    s_weights = np.asarray(s_weights, float)
    if len(s_weights) != len(m.treat):
        raise ValueError("`s_weights` must have one value per unit")
    m.s_weights = pd.Series(s_weights, index=m.index, name="s_weights")
    return m


def rbind_matchdata(*dfs, subclass="subclass"):
    """Stack several match_data() outputs, keeping subclass labels distinct."""
    out = []
    offset = 0
    for d in dfs:
        d = d.copy()
        if subclass in d.columns:
            codes = pd.Series(d[subclass]).astype("Int64")
            d[subclass] = codes + offset
            mx = codes.max()
            offset += 0 if pd.isna(mx) else int(mx)
        out.append(d)
    res = pd.concat(out, axis=0)
    if subclass in res.columns:
        res[subclass] = pd.Categorical(res[subclass])
    return res
