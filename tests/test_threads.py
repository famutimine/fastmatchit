"""With one thread requested, no code path may start worker threads."""
import threading
import warnings

import numpy as np
import pandas as pd
import pytest

import fastmatchit as fm
from fastmatchit import _nearest

warnings.filterwarnings("ignore", category=UserWarning)


@pytest.fixture
def count_threads(monkeypatch):
    started = []
    orig = threading.Thread.start

    def start(self, *a, **k):
        started.append(self)
        return orig(self, *a, **k)

    monkeypatch.setattr(threading.Thread, "start", start)
    return started


@pytest.mark.parametrize("method,kw", [
    ("nearest", dict(distance="mahalanobis")),
    ("optimal", dict(distance="mahalanobis")),
    ("full", dict(distance="mahalanobis")),
    ("quick", dict()),
])
def test_one_thread_starts_no_workers(method, kw, count_threads, monkeypatch):
    rng = np.random.default_rng(0)
    n = 3000
    d = pd.DataFrame(dict(t=(rng.random(n) < 0.3).astype(int), a=rng.normal(size=n),
                          b=rng.normal(size=n)))
    monkeypatch.setattr(_nearest, "KD_THRESHOLD", 0)     # force the KD-tree path
    fm.set_num_threads(1)
    try:
        fm.matchit("t ~ a + b", data=d, method=method, **kw)
    finally:
        fm.set_num_threads(None)
    assert len(count_threads) == 0


def test_environment_variable_sets_threads(monkeypatch):
    monkeypatch.setenv("FASTMATCHIT_NUM_THREADS", "3")
    assert fm.get_num_threads() == 3
    fm.set_num_threads(2)
    assert fm.get_num_threads() == 2
    fm.set_num_threads(None)
    with pytest.raises(ValueError):
        fm.set_num_threads(0)
