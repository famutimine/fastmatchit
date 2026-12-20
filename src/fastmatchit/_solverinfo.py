"""Collects solver diagnostics during one ``matchit()`` call (optimal, full, cardinality).

Each subproblem (one exact-matching stratum, possibly with a transposed problem) adds one
record. ``matchit()`` attaches the list to the result as ``MatchIt.solver_info``.
"""
from __future__ import annotations

import warnings

_RECORDS = None


class CertificationWarning(UserWarning):
    """The solver could not certify that a subproblem was solved to optimality."""


def start():
    global _RECORDS
    _RECORDS = []


def finish():
    global _RECORDS
    out, _RECORDS = _RECORDS, None
    return out or []


def record(**kw):
    """Store one record; warn when the subproblem is not certified.

    Records that carry a lower bound report ``duality_gap`` as the returned (final) cost minus
    that bound, computed here from the stored ``objective`` and ``lower_bound`` so that the
    published gap always belongs to the returned design, after any tie-breaking, pruning or
    fallback. Quantities of intermediate problems are stored under other names (for example
    ``assignment_residual``)."""
    if "lower_bound" in kw:
        lb, obj = kw.get("lower_bound"), kw.get("objective")
        kw["duality_gap"] = (float(obj) - float(lb)) if lb is not None and obj is not None \
            else float("nan")
    if _RECORDS is not None:
        _RECORDS.append(kw)
    st = str(kw.get("status"))
    if not (st.startswith("optimal") or st.startswith("infeasible")):
        warnings.warn(f"{kw.get('problem', 'subproblem')}: status '{st}' "
                      f"({kw.get('message', '')})", CertificationWarning, stacklevel=3)
