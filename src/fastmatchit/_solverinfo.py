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
    """Store one record; warn when the subproblem is not certified."""
    if _RECORDS is not None:
        _RECORDS.append(kw)
    st = kw.get("status")
    if st not in ("optimal", "optimal (exact algorithm)", "optimal (dense)", "infeasible"):
        warnings.warn(f"{kw.get('problem', 'subproblem')}: status '{st}' "
                      f"({kw.get('message', '')})", CertificationWarning, stacklevel=3)
