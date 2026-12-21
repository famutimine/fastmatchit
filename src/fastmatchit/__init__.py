"""fastmatchit, fast, scalable matching for causal inference in Python.

A port of R's MatchIt: every matching method (nearest, optimal, full, quick, genetic,
cem, exact, cardinality, subclass) with Numba kernels and sparse optimal solvers that
scale to millions of units.
"""
from ._api import matchit, MatchIt
from ._matchdata import match_data, get_matches, add_s_weights, rbind_matchdata
from ._summary import summary_matchit, SummaryMatchIt
from ._distance import transform_covariates
from ._mahdist import mahalanobis_dist, scaled_euclidean_dist, robust_mahalanobis_dist, euclidean_dist
from .datasets import load_lalonde
from ._effect import estimate_effect, EffectResult
from ._solverinfo import CertificationWarning
from ._threads import set_num_threads, get_num_threads

__all__ = ["matchit", "MatchIt", "match_data", "get_matches", "add_s_weights",
           "rbind_matchdata", "summary_matchit", "SummaryMatchIt", "transform_covariates",
           "mahalanobis_dist", "scaled_euclidean_dist", "robust_mahalanobis_dist",
           "euclidean_dist", "load_lalonde", "estimate_effect", "EffectResult",
           "CertificationWarning", "set_num_threads", "get_num_threads"]

__version__ = "0.1.10"
