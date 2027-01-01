"""Retrospective mask minima on the already exposed projection rows."""

from hashlib import sha256
import math

import projection as p  # Sets the thread limits before importing NumPy.
import numpy as np

# Minimum fixed-mask nSSE, p99, severe count, then the three row-oracle scores.
EXPECTED = {
    "0W": (.12741100301563, .889963649597, 1894, .05630371632739, .295668105047, 1648),
    "0C": (.15934267511928, 1.113377379365, 1971, .06734184776334, .359378463698, 1754),
    "0P": (.16507567906311, 1.153931075540, 1972, .05462855301823, .280921424933, 1652),
    "13W": (.00931575718492, .114377369866, 280, .00155160103476, .017647489062, 3),
    "13C": (.00984680133941, .126988662502, 322, .00174779434034, .017959594628, 4),
    "13P": (.00947682291522, .113834104398, 295, .00153981219832, .016116211478, 2),
    "27W": (.00926633408652, .060778826363, 119, .00183557083467, .009791038520, 0),
    "27C": (.01063548035045, .065464307897, 158, .00216842722436, .010424384813, 0),
    "27P": (.00935396567723, .060212353388, 124, .00185567131487, .008651105569, 0),
}


def metrics(errors, energy):
    ratios = errors / energy
    rank = math.ceil(.99 * len(energy)) - 1
    return np.stack([errors.sum(axis=-1) / energy.sum(), np.sort(ratios)[..., rank],
                     (ratios > .03).sum(axis=-1)], axis=-1)


def passes(scores):
    return (scores <= [.015, .02, 2]).all(axis=-1)


def cell(name, data, masks, trace):
    audit = dict(half_steps=0)
    ref = data[2]
    energy = (ref**2).sum(axis=1)
    errors, totals = [], []
    for mask in masks:
        sse, pred, ka, kb = p.score(data, mask, audit)
        trace.update(ka.astype("i1").tobytes())
        trace.update(kb.astype("i1").tobytes())
        err = ((pred - ref)**2).sum(axis=1)
        p.require(p.close(err.sum(), sse), "SSE reduction")
        totals.append(sse)
        errors.append(err)
    errors = np.array(errors)
    scores = metrics(errors, energy)
    scores[:, 0] = np.asarray(totals) / energy.sum()  # Match projection.evaluate reduction.
    best = scores.min(axis=0)
    winners = scores == best
    trace.update(winners.tobytes())
    trace.update((errors / energy > .03).tobytes())
    trace.update(errors.argmin(axis=0).astype("u1").tobytes())
    p.require(np.all((errors == errors.min(axis=0)).sum(axis=0) == 1), "row tie")
    shifts = [",".join("plain" if i == 0 else str(i-1) for i in np.flatnonzero(col))
              for col in winners.T]
    row = metrics(errors.min(axis=0), energy)
    p.require(not passes(scores).any() and best[1] > .02 and best[2] > 2, name)
    p.require(all(p.close(a, b) for a, b in zip([*best, *row], EXPECTED[name], strict=True)), name)
    print(f"{name:3} {best[0]:9.5%}@{shifts[0]} {best[1]:10.5%}@{shifts[1]} "
          f"{int(best[2]):4}@{shifts[2]:6} {row[0]:9.5%} {row[1]:9.5%} {int(row[2]):4} "
          f"pass={passes(row)} halves={audit['half_steps']}")
    return errors


def main():
    a = p.signs(p.WORD)
    masks = p.candidates("plain", 0) + [np.roll(a, t) for t in range(p.N)]
    p.require(len(set(map(tuple, masks))) == 129, "mask count")
    trace = sha256(np.asarray(masks, dtype="i1").tobytes())
    print("           fixed minima @ shift                row oracle")
    for layer in p.LAYERS:
        _, keys, queries = p.capture(layer)
        _, pos, test = p.capture(layer, test=True)
        bank = set(map(tuple, p.decode(keys)))
        p.require(len(pos) == 2048 and bank.isdisjoint(map(tuple, p.decode(test))), "split")
        data = {f: p.prepare(f, test, queries) for f in "WCP"}
        errors = np.stack([cell(f"{layer}{f}", d, masks, trace) for f, d in data.items()])
        ref = data["W"][2]
        energy = (ref**2).sum(axis=1)
        pooled = errors.min(axis=(0, 1))
        s, q, n = metrics(pooled, energy)
        print(f"{layer} pooled {s:.5%} {q:.5%} {int(n)}")
        p.require(n == (1434 if layer == 0 else 0), "pooled severe")
        if layer == 0:
            i = np.argmax(pooled / energy)
            p.require(pos[i] == 9601 and p.close(pooled[i] / energy[i], .53887155835735),
                      "worst row")
            print(f"row {i}, position {pos[i]}, energy {energy[i]:.9f}, ref {ref[i]}")
            for (f, d), e in zip(data.items(), errors, strict=True):
                j = e[:, i].argmin()
                _, pred, ka, kb = p.score(d, masks[j])
                print(f"{f} shift {j-1} SSE {e[j, i]:.9f} ratio {e[j, i]/energy[i]:.6%} "
                      f"first code dot {int(ka[i] @ kb[0])} pred {pred[i]}")
    print("Trace SHA-256", trace.hexdigest())
    p.require(trace.hexdigest() == "2d403911a03b00dce3f3cc09879d092c2fc216c79df3f6ad8bf71dda57136380",
              "changed codes or decisions")


if __name__ == "__main__":
    main()
