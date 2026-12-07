#!/usr/bin/env python3
"""Replay one Bennett head with fixed, certified lower weights on sampled light rows."""

import math

import numpy as np

from replay_stop import EPS, GRID, bennett_test, level_spend


def predict(w, v, v2, m, u, lo, vmax=None):
    """Return the first original GRID index, or None for a full exact fallback.

    All six heads must use their own normalized weights and the same pool uniforms.
    lo contains nonnegative lower weights at the same shift as w. The first m
    entries are fixed across levels. Set lo=0 for the blind arm, or supply an
    array with one entry per pool (or per causal) row. Dense true w supplies the
    ideal event stream for this offline replay. A decoder must pay for retrieval.
    """
    bounds = np.asarray(lo, dtype=np.float64)
    if bounds.ndim == 0:
        lower = np.broadcast_to(bounds, (m,))
    else:
        lower = bounds[:m]
    if lower.shape != (m,) or np.any(~np.isfinite(lower)) or np.any(lower < 0):
        raise ValueError("expected one nonnegative finite lower weight per pool row")
    if np.any(lower > w[:m]):
        raise ValueError("one or more lower bounds exceed their true weights")

    heavy_order = np.argsort(-w[:m], kind="stable")
    event_order = np.argsort(-w[:m] / u, kind="stable")
    heavy_ends = np.searchsorted(-w[heavy_order], -GRID, side="right")
    event_ends = np.searchsorted(-w[event_order] / u[event_order], -GRID, side="right")
    tail = w[m:]
    d_known = tail.sum()
    n_known = tail @ v[m:]
    q_known = tail @ v2[m:]
    if vmax is None:
        vmax = math.sqrt(max(v2[:m]))
    sum_v = np.zeros(v.shape[1])
    sum_v2 = 0.
    sum_lower = 0.
    sum_lower_v = np.zeros_like(sum_v)
    sum_lower_v2 = 0.
    prev_heavy = prev_events = 0
    anchor = None
    for level, tau in enumerate(GRID):
        heavy_end = int(heavy_ends[level])
        event_end = int(event_ends[level])
        heavy = heavy_order[prev_heavy:heavy_end]
        enter = event_order[prev_events:event_end]
        vh, ve = v[heavy], v[enter]
        vh2, ve2 = v2[heavy], v2[enter]
        wh = w[heavy]
        d_known += wh.sum()
        n_known += wh @ vh
        q_known += wh @ vh2
        sum_v += ve.sum(0) - vh.sum(0)
        sum_v2 += ve2.sum() - vh2.sum()
        # Moving a light row into the heavy set removes its old lower bound
        # from these light-only moments and adds its exact weight above.
        lh, le = lower[heavy], lower[enter]
        sum_lower += le.sum() - lh.sum()
        sum_lower_v += le @ ve - lh @ vh
        sum_lower_v2 += le @ ve2 - lh @ vh2
        prev_heavy, prev_events = heavy_end, event_end
        k = event_end - heavy_end
        center = n_known / d_known
        output = (n_known + tau * sum_v) / (d_known + tau * k)
        if anchor is None and d_known / tau >= 1 / EPS:
            anchor = level
        if bennett_test(
            d_known, center, output, q_known, sum_v, sum_v2,
            sum_lower, sum_lower_v, sum_lower_v2, k, tau, vmax,
            level_spend(anchor, level),
        ):
            return level
    return None
