import argparse
import gzip
import hashlib
import json
import math
from functools import lru_cache
from pathlib import Path

import numpy as np


WIDTHS = (32, 16, 8, 4)
FACTORS = np.exp2(-np.arange(161) / 4.)
LOG_GRID = math.log(161 * 4 / .05)
LOG_TWO_GRID = LOG_GRID + math.log(2.)


def decode(words):
    return (words.astype(np.uint32) * (1 << 16)).view(np.float32).astype(float)


def as_integer(words):
    exp = (words >> 7) & 255
    frac = words & 127
    vals = np.where(exp == 0, frac, frac + 128)
    signed = np.where(words >> 15, -vals.astype(int), vals)
    return signed.astype(object) << np.maximum(exp.astype(int) - 1, 0).astype(object)


@lru_cache(None)
def mass_radius(count):
    if count == 0:
        return LOG_TWO_GRID
    lo, hi = 0., count * 2 + LOG_TWO_GRID * 4
    for _ in range(60):
        mid = (lo + hi) / 2
        if mid - count * math.log1p(mid / count) > LOG_TWO_GRID:
            hi = mid
        else:
            lo = mid
    return hi


def direct_stops(weights, values, uniforms):
    m = len(uniforms)
    vsq = (values ** 2).sum(axis=1)
    vmax = math.sqrt(vsq[:m].max())
    stops, errors = {}, {}
    for h, w in enumerate(weights):
        actual = w @ values / w.sum()
        rms = math.sqrt(w @ vsq / w.sum())
        for step, tau in enumerate(FACTORS):
            deterministic = np.arange(len(w)) >= m
            deterministic[:m] = w[:m] >= tau
            light = (w[:m] >= tau * uniforms) & ~deterministic[:m]
            k = np.count_nonzero(light)
            dw = w[deterministic]
            dv = values[deterministic]
            mass_d = dw.sum()
            mass_hat = mass_d + tau * k
            d = tau * mass_radius(k)
            if mass_hat <= d:
                continue
            center = dw @ dv / mass_d
            estimate = (dw @ dv + tau * values[:m][light].sum(axis=0)) / mass_hat
            light_sq_sum = np.sum((values[:m][light] - center) ** 2)
            residual_cap = vmax + np.linalg.norm(center)
            envelope = tau * residual_cap ** 2 * LOG_GRID
            rad = ((math.sqrt(2 * envelope)
                    + math.sqrt(2 * envelope + 4 * (tau * light_sq_sum + envelope / 3))) / 2) ** 2
            noise = math.sqrt(2 * tau * rad * LOG_TWO_GRID) + (2 / 3) * tau * residual_cap * LOG_TWO_GRID
            beta = (noise + np.linalg.norm(estimate - center) * d) / (mass_hat - d)
            factor = tau * vmax ** 2 * LOG_GRID
            lower_second_moment = ((math.sqrt(2 * factor + 4 * max(0., tau * vsq[:m][light].sum() - factor / 3.))
                                    - math.sqrt(2 * factor)) / 2) ** 2
            scale = math.sqrt((dw @ vsq[deterministic] + lower_second_moment) / (mass_hat + d))
            for eps in (.05, .1, .2, .3):
                if (h, eps) not in stops and beta <= eps * scale:
                    stops[h, eps] = step
                    errors[h, eps] = np.linalg.norm(estimate - actual) / rms
            if (h, .05) in stops:
                break
    return stops, errors


def split(keys, leaves):
    points = keys[leaves]
    mean = points.mean(axis=1)
    diff = points - mean[:, None, :]
    farthest = (diff ** 2).sum(axis=2).argmax(axis=1)
    direction = diff[np.arange(len(mean)), farthest]
    for it in range(4):
        order = np.argsort((points * direction[:, None, :]).sum(axis=2), axis=1, kind="stable")
        if it < 3:
            left_points = points[np.arange(len(mean))[:, None], order[:, :order.shape[1] // 2]]
            direction = mean - left_points.mean(axis=1)
    return leaves[np.arange(len(mean))[:, None], order].reshape(-1, leaves.shape[1] // 2)


def layouts(keys):
    end = len(keys) // 1024 * 1024
    members = np.arange(end).reshape(-1, 1024)
    for step in range(5):
        members = split(keys, members)
    out = {32: np.vstack((members, np.arange(end, len(keys)).reshape(-1, 32)))}
    for w in WIDTHS[1:]:
        out[w] = split(keys, out[2 * w])
    return out


def bf16_nearest(values):
    x = values.astype(np.float32).view(np.uint32)
    upper = x // 65536
    lower = x % 65536
    return decode((upper + ((lower > 32768) | ((lower == 32768) & (upper % 2 == 1)))).astype(np.uint16))


def independently_route(keys, queries, log_weights, uniforms, sample_rows, out, expected):
    shifted = log_weights[:, :len(uniforms)] - np.log(FACTORS[expected["levels"]])[:, None]
    log_uniforms = np.log(uniforms)
    scores = shifted.max(axis=0)
    q_norms = np.linalg.norm(queries, axis=1)
    parents = parent_mask = None
    visits = 0
    for w, members in out.items():
        marks = sample_rows[members]
        tickets = log_uniforms[members]
        oracle = scores[members].max(axis=1, keepdims=True) >= tickets
        record = expected["widths"][str(w)]
        assert oracle[marks].all()
        assert oracle.sum() == record["oracle"]["candidate_rows"]
        assert w * oracle.any(axis=1).sum() == record["oracle"]["whole_leaf_rows"]
        assert w * marks.any(axis=1).sum() == record["oracle"]["necessary_whole_leaf_rows"]

        raw = keys[members]
        c = bf16_nearest(raw.mean(axis=1))
        r = np.linalg.norm(raw - c[:, None, :], axis=2).max(axis=1)
        f32 = r.astype(np.float32)
        r = np.where(f32 < r, np.nextafter(f32, np.float32(np.inf)), f32)
        caps = (queries @ c.T + q_norms[:, None] * r) / math.sqrt(128)
        caps -= np.asarray(expected["shifts"])[:, None] + np.log(FACTORS[expected["levels"]])[:, None]
        assert (caps[:, :, None] >= shifted[:, members]).all()
        flat = caps.max(axis=0)[:, None] >= tickets
        if parents is None:
            visits += caps.shape[1]
            parents = caps
        else:
            visits += 2 * parent_mask.sum()
            parents = np.minimum(caps, np.repeat(parents, 2, axis=1))
        nested = parents.max(axis=0)[:, None] >= tickets
        parent_mask = nested.any(axis=1)
        assert nested[oracle].all() and flat[nested].all()
        assert flat.sum() == record["flat_ball"]["candidate_rows"]
        assert nested.sum() == record["tree_ball"]["candidate_rows"]
        assert visits == record["tree_ball"]["headers_read"]
        assert w * flat.any(axis=1).sum() == record["flat_ball"]["whole_leaf_rows"]
        assert w * nested.any(axis=1).sum() == record["tree_ball"]["whole_leaf_rows"]


parser = argparse.ArgumentParser(description="Independently audit eight frozen leaf-replay calls.")
parser.add_argument("captures", type=Path)
parser.add_argument("manifest", type=Path)
parser.add_argument("receipt", type=Path)
args = parser.parse_args()

with gzip.open(args.receipt, "rt") as stream:
    receipt = json.load(stream)
manifest = json.loads(args.manifest.read_bytes())
tests = (
    (0, 0, 0, 0),
    (0, 27, 1, 63),
    (3, 0, 1, 36),
    (3, 27, 0, 18),
    (4, 0, 0, 63),
    (4, 27, 1, 0),
    (7, 0, 1, 18),
    (7, 27, 0, 45),
)
for pidx, layer, group, offset in tests:
    prompt = manifest["prompts"][pidx]
    pos = prompt["query_positions"][0] + offset
    rows = [r for r in receipt["rows"] if (r["prompt"], r["layer"], r["group"], r["offset"])
            == (prompt["id"], layer, group, offset)]
    n, m = pos + 1, (pos + 1 - 64) // 128 * 128
    name = f"layer_{layer:02d}.npz"
    entry = args.captures / prompt["id"] / name
    with entry.open("rb") as f:
        assert hashlib.file_digest(f, "sha256").hexdigest() == prompt["layer_file_sha256"][name]
    with np.load(entry, allow_pickle=False) as f:
        qw = f["q"][offset, 6 * group:6 * group + 6]
        kw = f["k"][:n, group]
        vw = f["v"][:n, group]
    q, k, v = map(decode, (qw, kw, vw))
    numerators = as_integer(qw) @ as_integer(kw).T
    log_w = np.ldexp((numerators - numerators.max(axis=1, keepdims=True)).astype(float), -266) / math.sqrt(128)
    weights = np.exp(log_w)
    binary64 = q @ k.T / math.sqrt(128)
    raw_error = np.max(np.abs(binary64.max(axis=1)[:, None] - binary64 + log_w))
    assert raw_error < 1.e-10, (raw_error, binary64.min(), binary64.max())
    u = 1 - np.random.Generator(np.random.PCG64(np.random.SeedSequence([7, pidx, layer, group, pos]))).random(m)
    stops, err = direct_stops(weights, v, u)
    partition = layouts(k[:m])
    for row in rows:
        eps = row["epsilon"]
        assert [stops[h, eps] for h in range(6)] == row["levels"]
        assert abs(max(err[h, eps] for h in range(6)) - row["worst_rms_error"]) < 1.e-11
        factor = FACTORS[row["levels"], None]
        sample_mask = (weights[:, :m] >= factor * u).any(axis=0)
        rounded_shift = binary64 - binary64.max(axis=1, keepdims=True)
        sample_by_logs = (rounded_shift[:, :m] - np.log(factor) >= np.log(u)).any(axis=0)
        assert np.array_equal(sample_mask, sample_by_logs)
        assert sample_mask.sum() == row["sampled_rows"]
        independently_route(k[:m], q, log_w, u, sample_mask, partition, row)
        for label, perm in (("chronological", np.arange(m)), ("spatial", partition[4].ravel())):
            assert 128 * sample_mask[perm].reshape(-1, 128).any(axis=1).sum() == row["sampled_physical_tile_rows"][label]
    tight = next(row for row in rows if row["epsilon"] == .05)
    print(prompt["id"], layer, group, offset, "all four stops, masks, oracle/ball ledgers match",
          "0.05 samples", tight["sampled_rows"], "tile rows", tight["sampled_physical_tile_rows"], "pool", m,
          "max binary64 shifted-score error", raw_error, flush=True)
