"""Replace old-query regional output summaries until a weighted-RMS bound passes."""
import argparse
import json
import math
from pathlib import Path

import numpy as np

from kv_cert_intervals import distance_upper, norm_bounds, up
from kv_region_tree import round_bf16
from replay_join import key_order, read_operands, sha, stats, write_gzip
from replay_li_levels import decode


DIM = 128
HEADS = 6
TOLERANCE = 0.05
TARGET = TOLERANCE**2 / (math.sqrt(1 + TOLERANCE**2) + 1)


def total_by_region(table, width):
    return table.reshape(HEADS, -1, width).sum(2)


def replace(current, previous, center, radius, delta, v, m, width, use_oracle):
    """Screen exact arithmetic using Float64 diagnostics and free prior aggregates."""
    n = len(v)
    residual = current[:, :m] - previous
    if use_oracle:
        bounded = residual.reshape(HEADS, -1, width)
        lo, hi = bounded.min(2), bounded.max(2)
        midpoint = (lo + hi) / 2
        cap = (hi - lo) / 2
    else:
        midpoint = delta @ center.T / math.sqrt(DIM)
        cap = up(up(norm_bounds(delta)[1][:, None] * radius) / math.sqrt(DIM))
        assert np.all(np.abs(residual - midpoint.repeat(width, 1)) <= cap.repeat(width, 1) + 1e-11)
    predicted = previous + midpoint.repeat(width, 1)
    # A paid implementation may compute the shift from previous regional
    # masses and the exact window. The diagnostic uses the larger of two
    # observed maxima only to keep both exponentials in range.
    shift = np.maximum(current.max(1), predicted.max(1))[:, None]
    true_w = np.exp(current - shift)
    guess_w = np.exp(predicted - shift)
    cap = np.maximum(0, cap)
    surrogate = total_by_region(guess_w, width)
    exact = total_by_region(true_w[:, :m], width)
    tail = true_w[:, m:].sum(1)
    cost = surrogate * (2 * np.sinh(cap / 2) ** 2)
    if not np.all(np.isfinite(cost)):
        raise ArithmeticError("screen only handles recorded finite score ranges")
    severity = np.max(cost / (tail + surrogate.sum(1))[:, None], 0)
    order = np.argsort(-severity, kind="stable")
    nreg = len(order)

    # Reverse cumulative sums of unread costs avoid cancellation when the
    # returned set leaves only small contributions at the end.
    def suffix(matrix):
        return np.c_[np.cumsum(matrix[:, order[::-1]], axis=1)[:, ::-1], np.zeros(HEADS)]

    paid_mass = np.c_[np.zeros(HEADS), np.cumsum(exact[:, order], axis=1)] + tail[:, None]
    remaining_mass = suffix(surrogate)
    ratio = suffix(cost) / (paid_mass + remaining_mass)
    accept = (ratio <= TARGET).all(0)
    cut = int(np.argmax(accept))
    assert accept[cut]
    pressure = np.sqrt(ratio[:, cut] * (2 + ratio[:, cut]))
    opened = np.zeros(nreg, dtype=bool)
    opened[order[:cut]] = True
    unread = ~np.repeat(opened, width)
    deployed = true_w.copy()
    deployed[:, :m][:, unread] = guess_w[:, unread]
    truth = (true_w @ v) / true_w.sum(1)[:, None]
    answer = (deployed @ v) / deployed.sum(1)[:, None]
    norm = np.sqrt((true_w @ np.einsum("ij,ij->i", v, v)) / true_w.sum(1))
    err = np.linalg.norm(answer - truth, axis=1) / norm
    assert np.all(err <= pressure + 5e-12)
    # Old mass and numerator, a shared old direction, BF16 centroid, FP32 radius.
    # Readers can load metadata once out-of-line, apart from the raw K/V blocks.
    raw = (cut * width + (n - m)) * 2 * DIM * 2
    head_vector = 2 * DIM * HEADS
    full_metadata = nreg * (HEADS * (8 + 8 * DIM) + (2 * DIM + 4))
    narrow_floor = nreg * (HEADS * (8 + 2 * DIM) + (2 * DIM + 4))
    return dict(opened=cut, regions=nreg, raw=raw, raw_share=raw / (n * 2 * DIM * 2),
                profile_float64_bytes=full_metadata + head_vector,
                profile_bf16_ideal_floor=narrow_floor + head_vector,
                p50_radius=float(np.median(cap)),
                max_pressure=float(pressure.max()), max_seen_error=float(err.max()),
                most_unread_true_mass=float((true_w[:, :m][:, unread].sum(1) / true_w.sum(1)).max()))


def run(args):
    mf = json.loads(args.manifest.read_bytes())
    rows = []
    for p in mf["prompts"]:
        if args.prompt and p["id"] not in args.prompt:
            continue
        for file, digest in p["layer_file_sha256"].items():
            qs, ks, vs = read_operands(args.captures, p, file, digest)
            layer = int(Path(file).stem.rsplit("_", 1)[1])
            if args.layer and layer not in args.layer:
                continue
            for g in range(2):
                keys, vals = decode(ks[:, g]), decode(vs[:, g])
                queries = decode(qs[:, g * HEADS:(g + 1) * HEADS])
                prepared = {}
                for offset in args.offset or mf["primary_offsets"]:
                    if offset == 0 or offset >= len(p["query_positions"]):
                        continue
                    n = p["query_positions"][offset] + 1
                    q = queries[offset]
                    for width in args.width:
                        m = (n - 64) // width * width
                        for layout in args.layout:
                            key = m, width, layout
                            if key not in prepared:
                                order = key_order(keys[:m]) if layout == "spatial" else np.arange(m)
                                blocks = keys[order].reshape(-1, width, DIM)
                                center = round_bf16(blocks.mean(1))
                                radius = distance_upper(blocks, center[:, None]).max(1)
                                prepared[key] = order, center, radius
                            order, center, radius = prepared[key]
                            arrangement = np.r_[order, np.arange(m, n)]
                            k, v = keys[arrangement], vals[arrangement]
                            current = q @ k.T / math.sqrt(DIM)
                            for label, prior in (("lag1", offset - 1), ("first", 0)):
                                assert p["query_positions"][prior] >= m - 1
                                earlier = queries[prior]
                                previous = earlier @ k[:m].T / math.sqrt(DIM)
                                arms = {name: replace(current, previous, center, radius, q - earlier, v, m, width, oracle)
                                        for name, oracle in (("geometry", False), ("oracle", True))}
                                rows.append(dict(prompt=p["id"], workload=p["workload"], layer=layer, group=g,
                                                 offset=offset, n=n, pool=m, width=width, layout=layout,
                                                 prior=label, methods=arms))
            print(p["id"], layer, flush=True)
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("captures", "manifest", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--offset", nargs="+", type=int)
    parser.add_argument("--layer", nargs="+", type=int)
    parser.add_argument("--prompt", nargs="+")
    parser.add_argument("--width", nargs="+", type=int, default=[32, 128, 1024])
    parser.add_argument("--layout", nargs="+", choices=["chronological", "spatial"], default=["chronological", "spatial"])
    args = parser.parse_args()
    rows = run(args)
    write_gzip(args.output, dict(source_sha256=sha(Path(__file__)), manifest_sha256=sha(args.manifest), rows=rows))


if __name__ == "__main__":
    main()
