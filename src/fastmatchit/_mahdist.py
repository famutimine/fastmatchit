"""Distance-matrix helpers (R's mahalanobis_dist(), euclidean_dist(), ...)."""
from __future__ import annotations

import numpy as np
from scipy.spatial.distance import cdist

from ._distance import transform_covariates


def _dist(X, treat, method, s_weights=None, discarded=None):
    X = np.asarray(X, float)
    Z = transform_covariates(X, method, treat=treat, s_weights=s_weights, discarded=discarded)
    if treat is None:
        return cdist(Z, Z)
    treat = np.asarray(treat)
    return cdist(Z[treat == 1], Z[treat == 0])


def mahalanobis_dist(X, treat=None, s_weights=None, discarded=None):
    """Mahalanobis distances (treated x control when `treat` is given, else N x N)."""
    return _dist(X, treat, "mahalanobis", s_weights, discarded)


def robust_mahalanobis_dist(X, treat=None, s_weights=None, discarded=None):
    return _dist(X, treat, "robust_mahalanobis", s_weights, discarded)


def scaled_euclidean_dist(X, treat=None, s_weights=None, discarded=None):
    return _dist(X, treat, "scaled_euclidean", s_weights, discarded)


def euclidean_dist(X, treat=None, s_weights=None, discarded=None):
    return _dist(X, treat, "euclidean", s_weights, discarded)
