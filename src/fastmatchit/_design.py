"""Formula parsing and design-matrix construction.

Formulas follow R/MatchIt conventions, e.g. ``"treat ~ age + educ + race + I(age^2)"``.
Parsing is done with `formulaic`. Categorical columns (object, category, bool with more
than two levels) are dummy coded; balance statistics use all levels (as MatchIt does).
"""
from __future__ import annotations

import re
import numpy as np
import pandas as pd

try:
    import formulaic
except ImportError:  # pragma: no cover
    formulaic = None


_I_POW = re.compile(r"I\(([^()]*(?:\([^()]*\)[^()]*)*)\)")


def _fix_formula(f: str) -> str:
    """Translate a few R-isms into formulaic syntax."""
    f = f.strip()

    def repl(m):
        return "I(" + m.group(1).replace("^", "**") + ")"

    f = _I_POW.sub(repl, f)
    f = re.sub(r"\bfactor\(", "C(", f)
    f = re.sub(r"\bas\.factor\(", "C(", f)
    return f


def split_formula(formula: str):
    formula = _fix_formula(formula)
    if "~" not in formula:
        raise ValueError("formula must relate treatment to covariates, e.g. 'treat ~ x1 + x2'")
    lhs, rhs = formula.split("~", 1)
    return lhs.strip(), rhs.strip()


_DOT = re.compile(r"(?<![\w.])\.(?![\w.(])")


def _top_level_terms(rhs: str):
    """Split a right-hand side at top-level + and - into (sign, text) pairs."""
    out, depth, cur, sign = [], 0, "", "+"
    for ch in rhs:
        if ch in "([{":
            depth += 1
        elif ch in ")]}":
            depth -= 1
        if depth == 0 and ch in "+-":
            if cur.strip():
                out.append((sign, cur.strip()))
            cur, sign = "", ch
            continue
        cur += ch
    if cur.strip():
        out.append((sign, cur.strip()))
    return out


def expand_dot(lhs: str, rhs: str, columns) -> str:
    """Expand R's `.` (every column not on the left-hand side) and apply `- name` removals.

    `treat ~ . - id` becomes `treat ~ x1 + x2 + ...` without `id`, as in R. A right-hand side
    without a standalone `.` is returned unchanged.
    """
    if not _DOT.search(rhs):
        return rhs
    cols = [str(c) for c in columns]
    used_lhs = {c for c in cols if re.search(r"(?<![\w.])" + re.escape(c) + r"(?![\w.])", lhs)}
    terms = _top_level_terms(rhs)
    if any(t == "." and sg == "-" for sg, t in terms):
        raise ValueError("`- .` is not supported in a formula")
    def _names(t):
        # `- x`, or R's grouped `- (x + y + z)`, when every name is a column of `data`
        inner = t[1:-1] if t.startswith("(") and t.endswith(")") else t
        names = [u.strip().strip("`") for u in inner.split("+")]
        return names if all(u in cols for u in names) else None

    removed = set()
    for sg, t in terms:
        if sg == "-" and _names(t):
            removed.update(_names(t))
    keep, extra = [], []
    for sg, t in terms:
        if sg == "+" and t == ".":
            keep.extend(c for c in cols if c not in used_lhs)
        elif sg == "+":
            keep.append(t)
        elif not _names(t):
            extra.append("- " + t)
    seen, parts = set(), []
    for t in keep:
        name = t.strip("`")
        if name in removed or name in seen:
            continue
        seen.add(name)
        parts.append(t if (t != name or _NAME.match(name) or name not in cols) else "`" + name + "`")
    if not parts:
        raise ValueError("no covariates are left after expanding `.` in the formula")
    return " + ".join(parts) + ("" if not extra else " " + " ".join(extra))


def extract_smooth_terms(rhs: str):
    """Remove mgcv-style s()/te()/ti() terms, returning the 'fake' rhs and the smooth specs."""
    smooths = []
    out = []
    i = 0
    pat = re.compile(r"\b(s|te|ti)\(")
    while True:
        m = pat.search(rhs, i)
        if not m:
            out.append(rhs[i:])
            break
        out.append(rhs[i:m.start()])
        depth = 0
        j = m.end() - 1
        for j in range(m.end() - 1, len(rhs)):
            if rhs[j] == "(":
                depth += 1
            elif rhs[j] == ")":
                depth -= 1
                if depth == 0:
                    break
        inner = rhs[m.end():j]
        parts = [p.strip() for p in _split_args(inner)]
        vars_ = [p for p in parts if "=" not in p]
        kw = {}
        for p in parts:
            if "=" in p:
                k, v = p.split("=", 1)
                kw[k.strip()] = v.strip()
        smooths.append({"type": m.group(1), "vars": vars_, "kw": kw})
        out.append(" + ".join(vars_))
        i = j + 1
    fake = "".join(out)
    fake = re.sub(r"\+\s*\+", "+", fake).strip().strip("+").strip()
    return fake, smooths


def _split_args(s):
    parts, depth, cur = [], 0, ""
    for ch in s:
        if ch == "(":
            depth += 1
        elif ch == ")":
            depth -= 1
        if ch == "," and depth == 0:
            parts.append(cur)
            cur = ""
        else:
            cur += ch
    if cur.strip():
        parts.append(cur)
    return parts


def _prep_data(data: pd.DataFrame) -> pd.DataFrame:
    d = data.copy()
    for c in d.columns:
        if is_text_dtype(d[c].dtype):
            d[c] = d[c].astype("category")
    return d


def is_text_dtype(dtype) -> bool:
    """True for object and string columns (including pandas 3's default 'str' dtype)."""
    if isinstance(dtype, pd.CategoricalDtype):
        return False
    return pd.api.types.is_object_dtype(dtype) or pd.api.types.is_string_dtype(dtype)


_NAME = re.compile(r"^[A-Za-z_][A-Za-z0-9_.]*$")


class SimpleDesign:
    """Design matrix for a sum of plain column names, built on demand in row blocks.

    Handles numeric columns and categorical/object columns whose levels all occur, with
    treatment (first-level-dropped) coding, the same as formulaic with full rank.
    """

    def __init__(self, plan, data, intercept):
        self.n = len(data)
        self.intercept = intercept
        self._parts = []          # (kind, array, start_level, n_columns)
        cols = ["Intercept"] if intercept else []
        first_cat = None if intercept else next((i for i, p in enumerate(plan) if p[0] == "cat"), None)
        for i, (kind, t, codes, levels) in enumerate(plan):
            if kind == "num":
                self._parts.append(("num", data[t].to_numpy(), 0, 1))
                cols.append(t)
            else:
                full = not intercept and i == first_cat
                start = 0 if full else 1
                self._parts.append(("cat", codes, start, len(levels) - start))
                cols += [f"{t}[{lv}]" if full else f"{t}[T.{lv}]" for lv in levels[start:]]
        self.columns = cols
        self.ncol = len(cols)

    def block(self, s=0, e=None, out=None):
        e = self.n if e is None else min(e, self.n)
        # column-major, so every column is written contiguously
        X = np.empty((e - s, self.ncol), dtype=float, order="F") if out is None else out[:e - s]
        j = 0
        if self.intercept:
            X[:, 0] = 1.0
            j = 1
        for kind, arr, start, k in self._parts:
            if kind == "num":
                X[:, j] = arr[s:e]
                j += 1
            else:
                c = arr[s:e]
                for lev in range(start, start + k):
                    np.equal(c, lev, out=X[:, j], casting="unsafe")
                    j += 1
        return X


def simple_design(rhs: str, data: pd.DataFrame, intercept: bool = True):
    """A :class:`SimpleDesign` when the right-hand side is a sum of plain columns, else None."""
    rhs = rhs.strip()
    if not rhs or rhs in ("1", "0"):
        return None
    terms = [t.strip() for t in rhs.split("+")]
    if any(not _NAME.match(t) or t not in data.columns for t in terms) or len(set(terms)) != len(terms):
        return None
    plan = []
    for t in terms:
        v = data[t]
        if isinstance(v.dtype, pd.CategoricalDtype) or is_text_dtype(v.dtype):
            cat = v.cat if isinstance(v.dtype, pd.CategoricalDtype) else pd.Series(pd.Categorical(v)).cat
            codes = np.asarray(cat.codes)
            levels = list(cat.categories)
            if (codes < 0).any() or len(levels) < 2:
                return None
            if np.bincount(codes, minlength=len(levels)).min() == 0:
                return None
            plan.append(("cat", t, codes, levels))
        elif v.dtype == bool or not pd.api.types.is_numeric_dtype(v):
            return None
        else:
            plan.append(("num", t, None, None))
    return SimpleDesign(plan, data, intercept)


def _simple_design(rhs: str, data: pd.DataFrame, intercept: bool):
    des = simple_design(rhs, data, intercept)
    if des is None:
        return None
    return des.block(), des.columns


def model_matrix_array(rhs: str, data: pd.DataFrame, full_rank: bool = True, intercept: bool = True):
    """(float64 ndarray, column names) for the right-hand side of a formula."""
    if full_rank and rhs.strip() and not rhs.strip() in ("1", "0"):
        fast = _simple_design(rhs.strip(), data, intercept)
        if fast is not None:
            X, cols = fast
            return X, [_clean_name(c) for c in cols]
    df = model_matrix(rhs, data, full_rank=full_rank, intercept=intercept)
    return df.to_numpy(dtype=float, copy=True), list(df.columns)


def model_matrix(rhs: str, data: pd.DataFrame, full_rank: bool = True, intercept: bool = True):
    """Numeric design matrix for the right-hand side of a formula."""
    if full_rank and rhs.strip() and rhs.strip() not in ("1", "0"):
        fast = _simple_design(rhs.strip(), data, intercept)
        if fast is not None:
            X, cols = fast
            return pd.DataFrame(X, columns=[_clean_name(c) for c in cols], index=data.index,
                                copy=False)
    if formulaic is None:
        raise ImportError("formulaic is required for formula support: pip install formulaic")
    rhs = rhs.strip() or "1"
    spec = rhs if intercept else rhs + " - 1"
    mm = formulaic.model_matrix(spec, _prep_data(data), ensure_full_rank=full_rank,
                                na_action="ignore")
    df = pd.DataFrame(np.asarray(mm, dtype=float), columns=list(mm.columns), index=data.index)
    if not intercept and "Intercept" in df.columns:
        df = df.drop(columns="Intercept")
    df.columns = [_clean_name(c) for c in df.columns]
    return df


_LEVEL = re.compile(r"^(.*?)\[(?:T\.)?(.*)\]$")


def _clean_name(c: str) -> str:
    """'race[T.black]' -> 'race_black', 'C(x)[a]' -> 'x_a'."""
    parts = []
    for piece in c.split(":"):
        m = _LEVEL.match(piece)
        if m:
            base, lev = m.group(1), m.group(2)
            mm = re.match(r"^C\((\w+).*\)$", base)
            if mm:
                base = mm.group(1)
            parts.append(f"{base}_{lev}")
        else:
            parts.append(piece)
    return ":".join(parts)


def rhs_factors(rhs: str):
    """Unique variable expressions (R 'model frame' columns) in a right-hand side."""
    if formulaic is None:
        raise ImportError("formulaic is required: pip install formulaic")
    f = formulaic.Formula(rhs if rhs.strip() else "1")
    facs = []
    seen = set()
    for term in f:
        for fac in term.factors:
            e = str(fac.expr)
            if e in ("1", "0"):
                continue
            if e not in seen:
                seen.add(e)
                facs.append(e)
    return facs


def model_frame(rhs: str, data: pd.DataFrame) -> pd.DataFrame:
    """Raw covariates as in R's model.frame(): one column per variable expression.

    Categorical variables stay categorical; transformed numeric expressions are evaluated.
    """
    facs = rhs_factors(rhs)
    out = {}
    for e in facs:
        name = e
        if e in data.columns:
            col = data[e]
            if is_text_dtype(col.dtype):
                col = col.astype("category")
            out[e] = col.values
            continue
        m = re.match(r"^C\((\w+)\)$", e)
        if m and m.group(1) in data.columns:
            out[m.group(1)] = pd.Categorical(data[m.group(1)])
            continue
        mm = model_matrix(e, data, full_rank=True, intercept=False)
        if mm.shape[1] == 1:
            out[name] = mm.iloc[:, 0].values
        else:
            for c in mm.columns:
                out[c] = mm[c].values
    return pd.DataFrame(out, index=data.index, copy=False)


def covs_columns(frame: pd.DataFrame, factor_scale: float = 1.0):
    """Lazy version of :func:`covs_matrix`: a list of (name, function returning the column).

    Columns are created only when requested, so large data never need the full dummy matrix.
    """
    out = []
    for c in frame.columns:
        v = frame[c]
        if isinstance(v.dtype, pd.CategoricalDtype) or is_text_dtype(v.dtype):
            cat = v.values if isinstance(v.dtype, pd.CategoricalDtype) else pd.Categorical(v)
            codes = np.asarray(cat.codes)
            present = np.bincount(codes[codes >= 0], minlength=len(cat.categories)) > 0
            for k, lev in enumerate(cat.categories):
                if present[k]:
                    out.append((f"{c}_{lev}",
                                (lambda codes=codes, k=k: (codes == k).astype(float) * factor_scale)))
        elif v.dtype == bool:
            out.append((c, (lambda v=v: v.to_numpy(dtype=float))))
        else:
            out.append((c, (lambda v=v: np.asarray(v, dtype=float))))
    return out


def covs_matrix(frame: pd.DataFrame, factor_scale: float = 1.0) -> pd.DataFrame:
    """All-level dummy expansion of a model frame (R get_covs_matrix with contrasts=FALSE).

    `factor_scale` multiplies factor dummies (MatchIt uses 1/sqrt(2) for distance metrics).
    """
    cols = {name: fn() for name, fn in covs_columns(frame, factor_scale)}
    return pd.DataFrame(cols, index=frame.index, copy=False)


def check_treat(t) -> np.ndarray:
    """Binarize treatment like MatchIt's check_treat()."""
    s = pd.Series(t)
    if s.isna().any():
        raise ValueError("missing values are not allowed in the treatment")
    u = pd.unique(s)
    if len(u) != 2:
        raise ValueError("the treatment must be a binary variable")
    if s.dtype == bool:
        return s.values.astype(np.int8)
    if pd.api.types.is_numeric_dtype(s):
        uu = sorted(u)
        if set(uu) == {0, 1}:
            return s.values.astype(np.int8)
        return (s.values == uu[1]).astype(np.int8)
    cat = pd.Categorical(s)
    if set(map(str, cat.categories)) == {"0", "1"}:
        return (s.astype(str).values == "1").astype(np.int8)
    return (cat.codes == 1).astype(np.int8)


def exact_codes(frame: pd.DataFrame | None) -> np.ndarray | None:
    """Integer stratum codes for the joint levels of the columns of `frame`."""
    if frame is None or frame.shape[1] == 0:
        return None
    if frame.shape[1] == 1:
        return pd.factorize(frame.iloc[:, 0], sort=True)[0].astype(np.int64)
    codes = [pd.factorize(frame[c], sort=True)[0].astype(np.int64) for c in frame.columns]
    key = np.zeros(len(frame), dtype=np.int64)
    for c in codes:
        key = key * (int(c.max()) + 2) + c
        key = pd.factorize(key, sort=True)[0].astype(np.int64)
    return key


def variable_input(x, data: pd.DataFrame | None, name: str):
    """Process `exact=`, `mahvars=`, `antiexact=` style inputs (list of names or '~ a + b')."""
    if x is None:
        return None
    if data is None:
        raise ValueError(f"`data` must be supplied when `{name}` is given")
    if isinstance(x, str):
        x = x.strip()
        if x.startswith("~"):
            rhs = _fix_formula(x[1:])
            return model_frame(rhs, data)
        x = [x]
    x = list(x)
    missing = [v for v in x if v not in data.columns]
    if missing:
        raise ValueError(f"All names supplied to `{name}` must be variables in `data`; missing: {missing}")
    fr = data[x].copy()
    if fr.isna().any().any():
        raise ValueError(f"missing values are not allowed in the covariates named in `{name}`")
    return fr
