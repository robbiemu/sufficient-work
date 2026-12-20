"""Replay the 256 routed experts from the saved prefix on one CPU thread.

python check_routed.py ROOT EVIDENCE_DIR routeaudit.json

Use the original FP32 Torch kernels for byte comparisons. Decode FP8 separately,
rebuild both sign arrays and replay every decision without the packed or C++ code.
"""

import argparse
import json
import math
import os
from collections import Counter
from decimal import Decimal, localcontext
from hashlib import sha256
from pathlib import Path

os.environ.update(
    OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", CUDA_VISIBLE_DEVICES=""
)

import numpy as np
import torch

from check_banks import D, PLAIN, TOL, arrays, coordinates, digest, require, signs, validate
from fetch import FILES, LAYER, REV
from fp8_weights import FP8, HEADERS, PINS

HERE = Path(__file__).resolve().parent
PREFIX = LAYER + "mlp.experts."
SOURCES = "bench.py fetch.py followup.md fp8_weights.py greedy.cpp routed.py select_mask.py tables.py"


def read(path):
    return json.loads(path.read_text())


def bf16(root, capture):
    manifest = read(root / "routed_tensors.json")
    for name in ("config.json", "index.json"):
        require(digest(root / name) == FILES[name][1], name)
    index = read(root / "index.json")["weight_map"]
    for key, item in capture["tensors"].items():
        require(all(manifest[key][k] == v for k, v in item.items()), key)

    def load(key, shape):
        path = root / (key + ".bin")
        rec = manifest[key]
        require(
            rec["dtype"] == "BF16" and rec["shape"] == list(shape) and rec["shard"] == index[key], key
        )
        size = math.prod(shape)
        require(path.stat().st_size == 2 * size and digest(path) == rec["sha256"], key)
        return torch.from_file(str(path), size=size, dtype=torch.bfloat16).reshape(shape)

    return (
        load(LAYER + "mlp.gate.weight", (256, 2048)).float(),
        load(PREFIX + "gate_up_proj", (256, 1024, 2048)),
        load(PREFIX + "down_proj", (256, 2048, D)),
    )


def fp8(root):
    manifest = read(root / "fp8.json")
    require(manifest["revision"] == FP8 and manifest["metadata"] == PINS, "FP8 revision")
    headers = {}
    for i, pin in HEADERS.items():
        p = root / f"{i}.json"
        require(digest(p) == pin == manifest["headers"][str(i)], p)
        headers[i] = read(p)
    for name, pin in PINS.items():
        require(digest(root / name) == pin, name)
    index = read(root / "model.safetensors.index.json")["weight_map"]
    require(
        read(root / "config.json")["quantization_config"]["weight_block_size"] == [128, 128], "blocks"
    )
    ranges = []
    for name, part in manifest["ranges"].items():
        path = root / name
        require(
            digest(path) == part["sha256"] and path.stat().st_size == part["stop"] - part["offset"], path
        )
        ranges.append((int(name.split("-")[0]), part["offset"], part["stop"], path))

    # E4M3FN uses bias 7, three fraction bits and exponent -6 for subnormals.
    e, f = np.divmod(np.arange(128), 8)
    pos = np.ldexp(f + 8 * (e > 0), np.maximum(e, 1) - 10).astype("f4")
    pos[-1] = np.nan
    values = np.r_[pos, -pos]

    def matrix(expert, proj):
        shard = 12 if proj == "down" else 11
        shape = (2048, D) if proj == "down" else (D, 2048)

        def tensor(suffix, dims, dtype, fmt):
            key = f"{PREFIX}{expert}.{proj}_proj.{suffix}"
            info = headers[shard][key]
            require(index[key] == f"model-{shard:05d}-of-00033.safetensors", key)
            require(info["shape"] == list(dims) and info["dtype"] == dtype, key)
            a, b = info["data_offsets"]
            require(b - a == math.prod(dims) * np.dtype(fmt).itemsize, key)
            ((path, offset),) = [
                (p, a - lo) for s, lo, hi, p in ranges if s == shard and lo <= a < b <= hi
            ]
            return np.fromfile(path, fmt, math.prod(dims), offset=offset).reshape(dims)

        raw = tensor("weight", shape, "F8_E4M3", "u1")
        scales = tensor("weight_scale_inv", tuple(n // 128 for n in shape), "F32", "<f4")
        w = values[raw] * scales.repeat(128, 0).repeat(128, 1)
        require(np.isfinite(w).all() and (scales > 0).all(), "invalid FP8")
        return torch.from_numpy(w)

    return matrix


def routing(root, meta, gate):
    require(
        meta["checkpoint"] == REV and meta["capture_py_sha256"] == digest(HERE / "capture.py"), "prefix"
    )
    require(meta["positions_zero_based"] == list(range(48, 60)), "positions")
    cfg = read(root.parent / "config.json")["text_config"]
    expected = dict(num_experts=256, num_experts_per_tok=8, hidden_act="silu", moe_intermediate_size=D)
    require(all(meta["text_config"][k] == cfg[k] == v for k, v in expected.items()), "configuration")

    def load(name, width, dtype=np.float32):
        path = root / (name + ".npy")
        require(meta["outputs"][path.name]["sha256"] == digest(path), name)
        a = np.load(path, allow_pickle=False)
        require(a.shape == (480, 12, width) and a.dtype == dtype and np.isfinite(a).all(), name)
        return torch.from_numpy(a.reshape(-1, width))

    hidden, ids, scores = load("hidden", 2048), load("indices", 8, np.int64), load("scores", 8)
    require((ids.sort().values.diff() > 0).all(), "duplicate route")
    probabilities = (hidden @ gate.T).softmax(-1)
    chosen = probabilities.gather(1, ids)
    require(torch.equal(chosen, probabilities.sort(descending=True).values[:, :8]), "top eight")
    require(torch.equal(ids, probabilities.topk(8).indices), "tie breaking")
    normalized = chosen / chosen.sum(1, keepdim=True)
    norm = torch.equal(scores, normalized)
    require(norm or torch.equal(scores, chosen), "routing scores")
    return hidden, ids.numpy(), norm


def prepare(x, m):
    with localcontext() as ctx:
        ctx.prec = 60
        lam = (2 * Decimal(4 * m * D).ln()).sqrt()
        q = math.ceil(32 * D * (1 + lam))
        params = dict(q=q, limit=int(q * lam), beta=int(4096 * lam))
    norm = np.sqrt(np.einsum("ij,ij->i", x, x))
    norm[norm == 0] = 1
    y = (x / norm[:, None]) * q
    # Binary32 squares are exact in binary64. The relative error of a sum
    # of 512 nonnegative terms and the sqrt, divide and multiply is < 2^-40.
    r = (y * (1 - 2**-40)).astype("i8")
    ambiguous = r != (y * (1 + 2**-40)).astype("i8")
    for i in np.flatnonzero(ambiguous.any(1)):
        z = list(map(int, np.ldexp(x[i], 149)))
        energy = sum(v * v for v in z)
        r[i] = [(-1 if v < 0 else 1) * math.isqrt((v * q) ** 2 // energy) for v in z]
    require((r * r).sum(1).max() <= q * q and D * q < 2**53, "integer dot bound")
    return x, r, norm, params, float(lam)


def audit(h, data, m, future, run, total, expert):
    x, r, norm, params, lam = data
    require(all(run[k] == v for k, v in params.items()), "scale")
    active, attempts, mask, kind = [], [], PLAIN, "plain"
    while True:
        a = h * signs(mask)
        peaks = abs(a @ r.T).max(0)
        raw = abs(a @ x.T).max(0) / norm
        require(abs(raw - lam).min() > TOL, "ambiguous real threshold")
        rejected = peaks + D > params["limit"]
        missed = raw > lam
        require((~missed | rejected).all(), "certificate contradiction")
        # Only the first m rows can affect repairs. Keep the same scale on later tokens.
        bad = np.flatnonzero(rejected[:m]).tolist()
        require(not set(active).intersection(bad), "protected row")
        attempts.append(
            dict(
                kind=kind,
                peak=int(peaks[:m].max()),
                failures=len(bad),
                active=active,
                mask=None if kind == "plain" else mask,
            )
        )
        if kind == "plain":
            initial, peak0, misses = bad, float(raw[:m].max()), np.flatnonzero(missed[:m]).tolist()
        if not bad:
            break
        require(kind != "fallback", "failed fallback")
        if len(attempts) <= 3:
            active = active + bad[: math.ceil(m / D)]
            kind, mask = "repair", coordinates(h, r[active], params)
        else:
            kind, mask = "fallback", coordinates(h, r[:m], params)

    require(run["attempts"] == attempts and run["fallback"] == (kind == "fallback"), "attempt log")
    require(run["initial_raw_misses"] == len(misses) and not missed[:m].any(), "bank verdict")
    for key, value in (
        ("peak0", peak0),
        ("peak", raw[:m].max()),
        ("later_peak", raw[m:].max(initial=0)),
    ):
        require(abs(run[key] - value) < TOL, key)
    later = future[missed[m:]].tolist()
    rounded = future[rejected[m:]].tolist()
    require(run["later_misses"] == len(later), "later misses")
    total["counts"].update(
        banks=1,
        attempts=len(attempts),
        initial_rejected_banks=int(bool(initial)),
        initial_rejected=len(initial),
        initial_raw_misses=len(misses),
        repairs=sum(a["kind"] == "repair" for a in attempts),
        fallbacks=int(kind == "fallback"),
        final_rejected=len(bad),
        later=len(future),
        later_raw_misses=len(later),
        later_rejected=len(rounded),
    )
    if initial or rounded:
        total["events"].append(
            dict(
                expert=expert,
                initial_rows=initial,
                initial_raw_rows=misses,
                later_raw_tokens=later,
                later_rejected_tokens=rounded,
            )
        )


@torch.inference_mode()
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("root", "evidence", "output"):
        parser.add_argument(arg, type=Path)
    args = parser.parse_args()
    torch.set_num_threads(1)
    torch.set_num_interop_threads(1)
    root = args.root
    paths = [root / "capture/capture.json", root / "fp8/fp8.json", root / "routed_tensors.json"]
    inputs = {p.name: digest(p) for p in paths}
    sources = {k: digest(HERE / k) for k in SOURCES.split()}
    capture = read(paths[0])
    gate, pair, down = bf16(root, capture)
    matrix = fp8(root / "fp8")
    hidden, ids, norm = routing(root / "capture", capture, gate)
    tables = arrays(np.ones(D))
    info = read(args.evidence / "expert0.json")["tables"]
    require(set(info) == {"walsh", "mixed"}, "tables")
    tables = {k: validate(tables[k], v) for k, v in info.items()}
    totals = {arm: {k: dict(counts=Counter(), events=[]) for k in tables} for arm in ("bf16", "fp8")}
    report = dict(
        checker=digest(Path(__file__)),
        check_banks=digest(HERE / "check_banks.py"),
        torch=torch.__version__,
        numpy=np.__version__,
        inputs=inputs,
        receipts={},
        normalized_routing=norm,
        weight_only=[],
        tolerance=TOL,
        results=totals,
    )
    tokens = np.zeros(4, dtype=int)
    for first in range(0, 256, 32):
        path = args.evidence / f"expert{first}.json"
        batch = read(path)
        report["receipts"][path.name] = digest(path)
        require(
            batch["first"] == first and batch["inputs"] == inputs and batch["sources"] == sources, path
        )
        require(batch["tables"] == info and batch["max_router_delta"] == 0, path)
        for i, row in zip(range(first, first + 32), batch["runs"], strict=True):
            where = np.flatnonzero((ids == i).any(1))
            counts = [len(v) for v in np.split(where, where.searchsorted([576, 2304, 4032]))]
            require(row["expert"] == i and row["token_counts"] == counts, i)
            tokens += counts
            require(sha256(where.tobytes()).hexdigest() == row["positions"], i)
            if not counts[0]:
                report["weight_only"].append(i)
            bf = (*pair[i].float().split(D), down[i].float())
            fp = tuple(matrix(i, proj) for proj in ("gate", "up", "down"))
            delta = [float((b - a).norm() / a.norm()) for a, b in zip(bf, fp)]
            require(delta == row["relative_l2"], (i, "paired weight differences"))
            for arm, (g, u, w) in (("bf16", bf), ("fp8", fp)):

                def project(index):
                    x = hidden[index]
                    return (torch.nn.functional.silu(x @ g.T) * (x @ u.T)).numpy()

                bank = np.vstack((project(where[: counts[0]]), w.numpy()))
                future = where[counts[0] :]
                later = project(future)
                for key, a in (("bank", bank), ("later", later)):
                    require(sha256(a.tobytes()).hexdigest() == row[arm][key], (i, arm, key))
                data = prepare(np.vstack((bank, later)).astype(float), len(bank))
                require(row[arm]["tests"].keys() == tables.keys(), "table coverage")
                for k, h in tables.items():
                    audit(h, data, len(bank), future, row[arm]["tests"][k], totals[arm][k], i)
        print("Checked experts", first, "through", first + 31, flush=True)
    report["token_counts"] = tokens.tolist()
    require(report["token_counts"] == [4608, 13824, 13824, 13824], "routed totals")
    with args.output.open("x") as out:
        json.dump(report, out, indent=2, allow_nan=False)
        out.write("\n")


if __name__ == "__main__":
    main()
