"""A paid prototype control. Publication sees keys, and no live query, marks or stops."""
from argparse import ArgumentParser
from itertools import combinations
from pathlib import Path

import numpy as np

from inputs import decode, digest, iv, save
from support import native, lattice

# Each 16-byte node stores 1/2/4/8 one-byte relative IDs and four FP16 radii.
RECORD = np.dtype([("ids", "u1", 8), ("radii", "<f2", 4)])
assert RECORD.itemsize == 16


def publish(words, order, width, count):
    """Farthest-first selection, with a common dictionary of native row IDs per node."""
    assert len(words) % width == 0 and 1 <= count <= min(width-1, 8) and width <= 256
    x = decode(words)[:, order].reshape(-1, width, 4, 32)
    grid, _ = lattice(x)
    # Every residual below is an integer combination in grid units divided by 256.
    # The generous spare bits cover the subtraction and both products.
    assert int(np.abs(grid).max()) * 1024 < 2**53
    rows = np.arange(len(x))
    packed = np.zeros(len(x), dtype=RECORD)
    chosen = np.zeros(x.shape[:2], bool)
    chosen[0, 0] = True   # row zero is always paid
    x[0, 0] = x[0, 1]
    score = -np.square(x - x.mean(axis=1, keepdims=True)).sum(axis=(2, 3))
    best = np.full(x.shape[:3], np.inf)
    prototypes = []
    for i in range(count):
        take = np.where(chosen, -np.inf, score).argmax(axis=1)
        packed['ids'][:, i] = take
        chosen[rows, take] = True
        p = x[rows, take][:, None]
        prototypes.append(p)
        err = x - p
        best = np.minimum(best, iv.norm_bounds(err)[1])
        score = np.square(best).sum(axis=-1)
    # Every line segment lies inside the selected convex hull. Rounding the
    # fitted coefficient changes the witness, and we recheck that witness.
    for a, b in combinations(prototypes, 2):
        delta = b - a
        denom = np.square(delta).sum(axis=-1)
        num = ((x - a) * delta).sum(axis=-1)
        f = np.divide(num, denom, out=np.zeros_like(num), where=denom > 0)
        t = np.rint(256 * f.clip(0., 1.)) / 256
        err = (x - a) - delta * t[..., None]
        best = np.minimum(best, iv.norm_bounds(err)[1])
    r = best.max(axis=1)
    half = r.astype("<f2")
    packed['radii'] = np.where(half < r, np.nextafter(half, np.float16(np.inf)), half)
    assert np.isfinite(packed['radii']).all() and (packed['radii'] >= r).all()
    return packed.tobytes()


def consume(raw, q, orig, order, width, count, wire):
    """Read just the serialized index and the native K lines at its prototype addresses."""
    rec = np.frombuffer(wire, dtype=RECORD)
    ids = np.arange(len(rec))[:, None] * width + rec["ids"][:, :count]
    keys = decode(raw[ids])[..., order].reshape(len(rec), count, 4, 32)
    y = q[:, order].reshape(4, 4, 32)
    rad = iv.up(iv.norm_bounds(y)[1][:, None] * rec["radii"].astype(float)[None])
    axes = []
    for j in range(4):
        # A product of two BF16 words is exact in binary64.
        dots = iv.sum_bounds(y[:, None, None, j] * keys[None, :, :, j])[1]
        axes.append(iv.up(dots.max(axis=2) + rad[..., j]))
    upper = iv.sum_bounds(np.stack(axes, axis=-1))[1]
    shift = iv.down(np.ldexp(orig.astype(float), -266))
    z = iv.up(upper - shift[:, None])
    lo, hi = iv._inverse_sqrt_bounds(128)
    bound = iv.up(z * np.where(z > 0, hi, lo))
    return iv.exp_bounds(bound, bound)[1], ids, bound


def replay(raw, offset, widths, counts, tape=None):
    q, k, m, ref, u, orig, cuts = native(raw, offset, tape)
    # Post-publication diagnostic on the complete frozen tape.
    truth = iv.scores(q, decode(k[:m]))[1] - np.ldexp(orig.astype(float), -266)[:, None]/np.sqrt(128)
    truth[:, 0] = -np.inf
    trials = []
    for name, order in (("contiguous", np.arange(128)),
                        ("rotary_pairs", np.arange(128).reshape(2, -1).T.ravel())):
        for width in widths:
            for count in counts:
                if count >= width:
                    continue
                wire = publish(k[:m], order, width, count)
                upper, ids, bound = consume(k, q, orig, order, width, count, wire)
                assert np.all(bound >= truth.reshape(4, -1, width).max(axis=2))
                p = np.minimum(1., iv.up(upper / iv.down(cuts)[:, None]).max(axis=0))
                proposals = np.repeat(p, width) >= iv.down(u)
                proposals[0] = False
                at_least_one = proposals.reshape(-1, width).any(axis=1)
                paid = proposals.copy()
                paid[0] = True
                paid[ids] = True
                index = 128 + ((len(wire)+127)//128)*128
                key_bill = index + 256 * (len(k) - m + int(paid.sum()))
                total = key_bill + ref["V_B"]
                record = dict(order=name, width=width, count=count, nodes=len(p),
                              record_sha256=digest(np.frombuffer(wire, dtype=np.uint8)),
                              index_B=index, prototype_K_B=256*int(ids.size),
                              skipped_after_prototypes=int((~at_least_one).sum()),
                              saturated=int((p == 1).sum()), proposals=int(proposals.sum()),
                              raw_K_rows=len(k)-m+int(paid.sum()), K_B=key_bill, V_B=ref["V_B"],
                              joint_B=total, margin_B=ref["baseline_split_K_B"] + ref["baseline_split_V_B"] - total)
                trials.append(record)
                print(name, width, count, record["saturated"], len(p), record["proposals"], total, flush=True)
    return dict(offset=offset, common_norm_B=128, attempts=trials)


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("raw", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--offset", type=int, default=127)
    p.add_argument("--widths", type=int, nargs="+", default=[8, 16, 32, 64, 128])
    p.add_argument("--counts", type=int, nargs="+", default=[1, 2, 4])
    p.add_argument("--tape", type=Path)
    a = p.parse_args()
    save(a.out, replay(a.raw, a.offset, a.widths, a.counts, a.tape))
