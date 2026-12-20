"""Thread control shared by every parallel code path (Numba kernels, SciPy KD-tree queries,
scikit-learn models).

The number of threads is taken, in order, from ``set_num_threads()``, the environment
variables ``FASTMATCHIT_NUM_THREADS``, ``NUMBA_NUM_THREADS`` and ``OMP_NUM_THREADS``, and
otherwise the number of logical CPUs.
"""
from __future__ import annotations

import os

_N_THREADS = None
_ENV = ("FASTMATCHIT_NUM_THREADS", "NUMBA_NUM_THREADS", "OMP_NUM_THREADS")


def _from_env():
    for var in _ENV:
        val = os.environ.get(var)
        if val:
            try:
                n = int(val)
            except ValueError:
                continue
            if n >= 1:
                return n
    return None


def get_num_threads() -> int:
    """Number of threads fastmatchit uses for parallel work."""
    if _N_THREADS is not None:
        return _N_THREADS
    n = _from_env()
    return n if n is not None else (os.cpu_count() or 1)


def set_num_threads(n=None) -> None:
    """Set the number of threads (``None`` restores the default).

    Applies to Numba kernels (up to the limit Numba was started with), SciPy KD-tree
    queries and scikit-learn models used for propensity scores.
    """
    global _N_THREADS
    if n is not None:
        n = int(n)
        if n < 1:
            raise ValueError("`n` must be a positive integer or None")
    _N_THREADS = n
    try:
        import numba
        numba.set_num_threads(min(get_num_threads(), numba.config.NUMBA_NUM_THREADS))
    except Exception:  # pragma: no cover - numba always present, but be defensive
        pass


def workers() -> int:
    """Value for SciPy's ``workers=`` argument."""
    return get_num_threads()
