"""Retrospective tail witnesses for products of up to two shifted sign words."""

from hashlib import sha256
from itertools import combinations

import projection as p  # Set thread limits before importing NumPy.
import numpy as np


def candidates():
    shifts = np.array([np.roll(p.signs(p.WORD), t) for t in range(p.N)], dtype="i1")
    pairs = list(combinations(range(p.N), 2))
    i, j = np.array(pairs).T
    masks = np.vstack([np.ones(p.N, dtype="i1"), shifts, shifts[i] * shifts[j]])
    canonical = np.packbits(masks != masks[:, :1], axis=1)
    p.require(len(masks) == len(set(map(bytes, canonical))) == 8257, "distinct up to sign")
    return masks, ["plain", *range(p.N), *pairs]


def panel(layer):
    _, keys, queries = p.capture(layer)
    _, pos, test = p.capture(layer, test=True)
    x, _, ref, *_ = p.prepare("W", test, queries)
    bank = set(map(tuple, p.decode(keys)))
    p.require(len(pos) == 2048 and bank.isdisjoint(map(tuple, x)), "split")
    ratio = (ref**2).sum(axis=1) / (x**2).sum(axis=1)
    idx = np.argsort(ratio, kind="stable")[:96]
    return pos[idx], test[idx], queries


def errors(data, masks, trace):
    ref = data[2]
    energy = (ref**2).sum(axis=1)
    ratios = np.empty((len(masks), len(ref)))
    raw = np.full(len(ref), np.inf)
    for j, mask in enumerate(masks):
        _, pred, ka, kb = p.score(data, mask)
        trace.update(ka.astype("i1").tobytes())
        trace.update(kb.astype("i1").tobytes())
        raw = np.minimum(raw, ((pred - ref)**2).sum(axis=1) / energy)
        norm = (pred**2).sum(axis=1)
        scale = (ref * pred).sum(axis=1) / norm
        ratios[j] = ((scale[:, None] * pred - ref)**2).sum(axis=1) / energy
    p.require(np.isfinite(ratios).all(), "zero or nonfinite prediction")
    for threshold in (.02, .03):
        p.require(np.min(abs(ratios - threshold)) > 1e-9, "near threshold")
        trace.update((ratios > threshold).tobytes())
    return ratios, raw


def counts(ratios):
    return tuple(int((ratios > t).sum(axis=-1).min()) for t in (.02, .03))


def main():
    p.require(p.digest(p.HERE / "projection-plan.md") == p.PLAN, "plan")
    masks, labels = candidates()
    trace = sha256(masks.tobytes())
    for layer in p.LAYERS:
        pos, test, queries = panel(layer)
        trace.update(pos.astype("<i4").tobytes())
        best = np.full(len(pos), np.inf)
        raw = np.full(len(pos), np.inf)
        winners = np.zeros(len(pos), dtype=int)
        for k, family in enumerate("WCP"):
            data = p.prepare(family, test, queries)
            ratios, unscaled = errors(data, masks, trace)
            raw = np.minimum(raw, unscaled)
            row = ratios.min(axis=0)
            winners = np.where(row < best, k * len(masks) + ratios.argmin(axis=0), winners)
            best = np.minimum(row, best)
            fixed = counts(ratios)
            p.require(fixed[0] >= 21 and fixed[1] >= 3, "fixed pair")
            print(layer, family, "fixed", fixed, "per key", counts(row))
        trace.update(winners.astype("<i4").tobytes())
        p.require(counts(raw) == ((94, 92) if layer == 0 else (0, 0)), "raw counts")
        print(layer, "pooled raw", counts(raw), "scaled", counts(best),
              "21st largest scaled", f"{np.sort(best)[-21]:.7%}")
        if layer == 0:
            p.require(counts(best) == (41, 5), "pooled layer 0")
            p.require(pos[best > .03].tolist() == [9601, 8820, 5496, 4220, 6989], "positions")
            for i in np.flatnonzero(best > .03):
                k, j = divmod(winners[i], len(masks))
                family = "WCP"[k]
                data = p.prepare(family, test, queries)
                _, pred, _, _ = p.score(data, masks[j])
                y, r = pred[i], data[2][i]
                scale = (r @ y) / (y @ y)
                p.require(p.close(1 - scale * (r @ y) / (r @ r), best[i]), "projection")
                print(pos[i], family, labels[j], f"{scale:.9f}", f"{best[i]:.7%}")
                if pos[i] == 9601:
                    lower = (r[0]*y[6] - r[6]*y[0])**2 / (y[0]**2 + y[6]**2)
                    p.require(lower > .03 * (r @ r), "two coordinates")
                    print("outputs 0,6", y[[0, 6]], r[[0, 6]], lower, .03 * (r @ r))
    print("Trace SHA-256", trace.hexdigest())
    p.require(trace.hexdigest() == "a41b82b03082a86a9234cdbc16a1366ef7d7dcf797a48353169c1cc945b5c58d",
              "changed masks, positions, codes, flags or winners")


if __name__ == "__main__":
    main()
