"""Independent integer review of the seal-127 four-group native hull controls."""
from argparse import ArgumentParser
from decimal import Context, Decimal
from fractions import Fraction
from hashlib import file_digest, sha256
from itertools import combinations
import json
import math
from pathlib import Path
import sys

import numpy as np


M, N = 65152, 65216
ROW, LINE = 256, 128
WIDTHS = (4, 8, 16, 32, 64, 128, 256)
KNOWN = np.r_[0, M:N]
ORDERS = {"contiguous": np.arange(128), "rotary_pairs": np.arange(128).reshape(2, 64).T.ravel()}
PILOTS = Path("artifacts/kv-cache-reuse/rolling-pilots")
GRANTS = PILOTS / "length-scaled-regions/review/grants"
FIXED = GRANTS / "fixed64.json"
TRANSCRIPT = GRANTS / "captured64.json"
SPLIT = PILOTS / "split-prefix/actual_22.json"
MATCHED = PILOTS / "native-discovery-follow-up/aggregate/receipts/matched-seals.json"
TAPE = "340d987357b33a0f4d703893a55479a1ef32bf00da89fd9296abf90f27152dec"
ARCHIVE = "539513c095e67b09f93d491e54ae78cad258966fd43eecc6d3a289ef64753495"
PINS = {
    "inputs.py": "a2be0f754349fa0446bedb065e100ea33e843c13c2e15d8ece6a9ccaa8ff2b39",
    "support.py": "d8fae8382592a82f70f55b76d07a87a5800ad23efaa96d08923192ee6ab80d62",
    "prototype.py": "4cfb9a80857906dcc280a7233c595e4e31959540e672577f8e9ac57e60582888",
    "evidence/support-127.json": "d0ef730122b6b265e21e71cd43d1c81949543941b219724ab16fa9ea0e23aa64",
    "evidence/prototypes-127.json": "8fc3fb90e4f875c88690e5ad77d87faa1f4890e3d5256ab0413e7c5dd7536c59",
    "evidence/historical-split-127.json": "a4e09b6d674d50405f0a403f2c5ffa52de47d18bff92881a6fbdbfbdaae159e0",
}


def file_sha(path):
    with path.open("rb") as src:
        return file_digest(src, "sha256").hexdigest()


def digest(a):
    return sha256(a.tobytes()).hexdigest()


def ids(mask):
    return digest(np.flatnonzero(mask).astype("<u4"))


def read(path):
    return json.loads(path.read_bytes())


def units(words, scale):
    """Exact coordinates on the three verified native dyadic lattices."""
    assert words.dtype == np.dtype("<u2") and ((words & 0x7f80) < 0x7f80).all()
    lifted = (words.astype("<u4") << 16).view("<f4").astype(float)
    grid = np.ldexp(lifted, scale)
    assert np.max(abs(grid)) < 2**32
    result = grid.astype(np.int64)
    assert np.array_equal(grid, result)
    return result


# Raw dot units are 2^-35, before dividing by sqrt(128). Bound the additive
# thresholds in these units. Decimal ln and sqrt are correctly rounded.
CTX = Context(prec=45)
FACTOR = CTX.sqrt(Decimal(128 * 2**70))
SCALE_LO, SCALE_HI = CTX.next_minus(FACTOR), CTX.next_plus(FACTOR)


def logbounds(x):
    low = Decimal.from_float(math.nextafter(float(x), -math.inf))
    high = Decimal.from_float(math.nextafter(float(x), math.inf))
    assert low > 0 and high <= 2
    lo, hi = CTX.next_minus(CTX.ln(low)), CTX.next_plus(CTX.ln(high))
    return (math.floor(CTX.next_minus(CTX.multiply(lo, SCALE_HI if lo < 0 else SCALE_LO))),
            math.ceil(CTX.next_plus(CTX.multiply(hi, SCALE_LO if hi < 0 else SCALE_HI))))


def decide(score, threshold, spread=0):
    """Any disagreement would require more precision."""
    yes = score >= threshold[1]
    maybe = score + spread >= threshold[0]
    assert np.array_equal(yes, maybe), "unresolved threshold"
    return yes


def historical_split(subject, shifted, logu):
    """Independent quarter-octave first-entry and heavy masks. Audit the frozen line ledger."""
    matched = next(r for c in read(MATCHED)["cases"] if c["nominal"] == 65536
                   for r in c["rows"] if r["offset"] == 127)
    archived = next(r for r in read(SPLIT) if r["offset"] == 127)
    old = read(subject / "evidence/historical-split-127.json")
    assert matched["shared_mark_sha256"] == TAPE and old["archive_sha256"] == ARCHIVE
    assert matched["stops"] == archived["stops"] and np.all(shifted.max(axis=1) == 0)
    first = np.full((4, M), 161, dtype="<u2")
    heavy = np.zeros_like(first, bool)
    for h, stop in enumerate(matched["stops"]):
        for j in range(stop + 1):
            tau = 2.**(-j / 4.)
            assert (Fraction(math.nextafter(tau, 0.))**4 < Fraction(1, 2**j)
                    < Fraction(math.nextafter(tau, 2.))**4)
            logtau = np.array(logbounds(tau))[:, None]
            hit = decide(shifted[h, :M], logu + logtau)
            first[h, hit & (first[h] == 161)] = j
        heavy[h] = decide(shifted[h, :M], logtau)
    union = (first != 161).any(axis=0)
    masks = dict(first_entry_sha256=digest(first), heavy_sha256=digest(heavy), union_sha256=digest(union))
    assert masks == matched["transcript"] == archived["transcript"] == old["transcript"]
    assert old["terms"] == dict(matched["split"]["terms"], retained_id_B=0)
    for name, key in [("third", "third"), ("fine", "fine"), ("rank", "rank"),
                      ("checkpoint_directory", "checkpoint")]:
        assert old["line_ids_sha256"][name + "_B"] == archived[key + "_line_ids_sha256"]
    assert all(cost % LINE == 0 for cost in old["terms"].values())
    k = sum(old["terms"].values())
    v = ROW * (int(union.sum()) + N - M)
    assert k == archived["paid_K_B"] == old["original_split_K_B"] == 3650176
    assert v == archived["common_V_B"] == old["original_split_V_B"] == 158208
    assert matched["common"]["norm_read_B"] == LINE
    return dict(K_B=k, V_B=v, joint_B=k + v, stops=matched["stops"])


def verify_rounding(x, exact, light, shifted, values, mass, divisor):
    """Verify one actual sampled vector by exact integer midpoint comparisons."""
    assert np.array_equal(exact[:len(KNOWN)], KNOWN)
    scale = 1 << 112
    tau = Fraction(mass) * scale / divisor
    lows, highs = [], []
    for raw in shifted[exact]:
        assert raw <= 0  # checked origin on this capture
        value = Decimal(int(raw))
        lower = CTX.next_minus(CTX.divide(value, SCALE_LO))
        upper = CTX.next_plus(CTX.divide(value, SCALE_HI))
        lows.append(math.floor(Fraction(CTX.next_minus(CTX.exp(lower))) * scale))
        highs.append(math.ceil(Fraction(CTX.next_plus(CTX.exp(upper))) * scale))
    assert sum(lows[:len(KNOWN)]) >= Fraction(mass) * scale
    lows += [math.floor(tau)] * len(light)
    highs += [math.ceil(tau)] * len(light)
    v = np.ldexp(values[np.r_[exact, light]], 30).astype(np.int64).astype(object)
    lo, hi = np.array(lows, dtype=object), np.array(highs, dtype=object)
    assert (0 < lo).all() and (lo <= hi).all()
    nlo = lo @ v + (hi-lo) @ np.minimum(v, 0)
    nhi = lo @ v + (hi-lo) @ np.maximum(v, 0)
    dlo, dhi = sum(lows) << 30, sum(highs) << 30
    left = np.nextafter(x, np.float32(-np.inf))
    right = np.nextafter(x, np.float32(np.inf))
    for a, b, y, below, above in zip(nlo, nhi, x, left, right, strict=True):
        midlo = (Fraction(float(below)) + Fraction(float(y))) / 2
        midhi = (Fraction(float(above)) + Fraction(float(y))) / 2
        assert a > max(midlo * dlo, midlo * dhi)
        assert b < min(midhi * dlo, midhi * dhi)


def granted(grant, audit, shifted, values, marks, logu):
    """Reconstruct every reached check, address and output from complete operands."""
    tape = next(r for r in read(TRANSCRIPT) if r["array"] == "65216_65_mass-sparse")
    divisors = [512, 896, 1280, 1792, 2560]
    grid = np.array(grant["paid_D_lo"])[:, None] / divisors
    for h, mass in enumerate(grant["paid_D_lo"]):
        for j, divisor in enumerate(divisors):
            t = grid[h, j]
            assert Fraction(math.nextafter(t, 0.)) <= Fraction(mass)/divisor <= Fraction(math.nextafter(t, 1.))
    logt = np.array([[logbounds(t) for t in row] for row in grid]).transpose(2, 0, 1)
    w = np.exp(np.ldexp(shifted.astype(float), -35) / math.sqrt(128.))
    first = np.full((4, M), -1)
    stops = [-1] * 4
    outputs = np.zeros((4, 128), dtype="<f4")
    paid = np.zeros(N, bool)
    paid[KNOWN] = True
    checks, ratios = [], np.zeros(4)
    vmax = np.linalg.norm(values[:M], axis=1).max()
    for j, stage in enumerate(grant["attempts"]):
        assert stage["active"] == [s == -1 for s in stops]
        assert stage["tau"] == grid[:, j].tolist()
        for observed in stage["checks"]:
            h = observed["h"]
            threshold = logt[:, h, j, None]
            hit = decide(shifted[h, :M], threshold + logu)
            heavy = decide(shifted[h, :M], threshold)
            hit[0] = heavy[0] = False
            assert (heavy <= hit).all() and stops[h] == -1
            checks.append(dict(h=h, j=j, hit=ids(hit), heavy=ids(heavy)))
            paid[:M] |= hit
            first[h, hit & (first[h] == -1)] = j
            exact = np.r_[KNOWN, np.flatnonzero(heavy)]
            light = np.flatnonzero(hit & ~heavy)
            vh, vl = values[exact], values[light]
            wh, t = w[h, exact], grid[h, j]
            x = ((wh @ vh + t * vl.sum(axis=0)) / (wh.sum() + t * len(light))).astype("<f4")
            admission = grid[h, first[h, light]] * marks[light]
            ratio = audit.independent_guard(wh, vh, vl, admission, t, vmax, x, len(divisors))
            assert abs(ratio - observed["rms_upper"]) < 1.e-10
            assert (ratio <= .05) == (observed["rms_upper"] <= .05)
            if ratio <= .05:
                verify_rounding(x, exact, light, shifted[h], values, grant["paid_D_lo"][h], divisors[j])
                stops[h], outputs[h], ratios[h] = j, x, observed["rms_upper"]
        assert ROW * int(paid.sum()) == stage["V_B"]
    assert checks == tape["checks"] and ids(paid) == tape["V_ids"]
    assert grant["issued"] and grant["group_risk"] and grant["norm_B"] == LINE
    assert stops == grant["stops"] and digest(outputs) == grant["output_sha256"]
    assert [row.tobytes().hex() for row in outputs] == grant["output_hex"]
    dense = (w @ values) / w.sum(axis=1, keepdims=True)
    rms = np.sqrt((w @ np.einsum("ij,ij->i", values, values)) / w.sum(axis=1))
    actual = np.linalg.norm(outputs - dense, axis=1) / rms
    assert (actual < .05).all() and np.allclose(actual, grant["actual_RMS"], rtol=0, atol=1.e-12)
    tau = grid[np.arange(4), stops]
    assert tau.tolist() == grant["physical_budget"]["earned_tau"]
    logtau = logt[:, np.arange(4), stops, None]
    assert grant["V_B"] == int(paid.sum()) * ROW
    sample = dict(stops=stops, checks=len(checks), midpoint_verified_words=outputs.size,
                  issued_RMS_upper=ratios.tolist(),
                  realized_RMS=actual.round(10).tolist(), V_B=grant["V_B"],
                  output_sha256=digest(outputs), V_ids_sha256=ids(paid))
    return sample, tau, logtau, w


def square(x):
    return np.einsum("...i,...i->...", x, x, optimize=False)


def score_lower(dot, q2, r2):
    """Exact floor per group of sqrt(q2*r2). The total slack is <4 dot units."""
    total = dot.copy()
    for h in range(4):
        for g in range(4):
            factor = int(q2[h, g])
            total[h] += np.fromiter((math.isqrt(factor * int(x)) for x in r2[:, g]),
                                    dtype=np.int64, count=len(r2))
    return total


def proposals(lower, width, cut, spread=0):
    expanded = np.repeat(lower, width, axis=1)[:, :cut.shape[-1]]
    hit = decide(expanded, cut, spread).any(axis=0)
    hit[0] = False
    return hit


def overhead(nodes):
    return LINE + ((nodes * 16 + LINE - 1) // LINE) * LINE


def singleton(points, dots, q2, width, cut, base):
    """Try every local ID, minimizing the union after seeing the query and tape."""
    nodes = len(points)
    cost = np.full((nodes, width), width + 1)
    for j in range(width):
        dist = square(points - points[:, j:j + 1])
        dist[0, 0] = 0
        lower = score_lower(dots[:, :, j::width].sum(axis=0), q2, dist.max(axis=1))
        hit = proposals(lower, width, cut, 4).reshape(nodes, width)
        hit[:, j] = True
        cost[:, j] = hit.sum(axis=1)
    cost[0, 0] = width + 1
    minimum = cost.min(axis=1)
    sealed = int(minimum.sum())
    return dict(rows=sealed, index_B=overhead(nodes), joint_B=base + ROW*sealed + overhead(nodes),
                best_offsets_sha256=digest(cost.argmin(axis=1).astype("u1")),
                histogram=np.bincount(minimum, minlength=width+1).tolist())


def segment_ok(a, b, c):
    """Verify 65536*a - 512*t*b + t*t*c <= 0 exactly for a proposed dyadic t/256."""
    t = np.divide(b, c, out=np.zeros_like(b, dtype=float), where=c != 0)
    t = np.rint(256 * t.clip(0, 1)).astype(np.int64)
    assert ((0 <= t) & (t <= 256)).all()
    # Each argument has magnitude below 2^59. Products with the high 35
    # bits or the low 24 bits and both signed sums all fit int64.
    radix = 1 << 24
    hi = 65536*(a//radix) - 512*t*(b//radix) + t*t*(c//radix)
    lo = 65536*(a % radix) - 512*t*(b % radix) + t*t*(c % radix)
    return hi + (lo - 1)//radix < 0  # F <= 0 iff floor((F-1)/radix) < 0


def verify_wire(wire, points, count):
    nodes, width = points.shape[:2]
    packet = np.frombuffer(wire, "u1").reshape(nodes, 16)
    rel = packet[:, :count].astype(np.int64)
    assert (packet[:, count:8] == 0).all() and (rel < width).all() and (rel[0] > 0).all()
    assert (np.diff(np.sort(rel, axis=1), axis=1) > 0).all()
    radii = np.ldexp(packet[:, 8:].copy().view("<f2").astype(float), 21)
    assert (radii >= 0).all() and (radii < 2**28).all()
    assert (radii == radii.astype(np.int64)).all()
    r2 = radii.astype(np.int64)**2
    pts = points[np.arange(nodes)[:, None], rel]
    covered = np.zeros(points.shape[:-1], bool)
    for j in range(count):
        covered |= square(points - pts[:, j:j+1]) <= r2[:, None]
    for j, k in combinations(range(count), 2):
        if covered.all():
            break
        first = pts[:, j:j+1]
        diff, direction = points - first, pts[:, k:k+1] - first
        a = square(diff) - r2[:, None]
        b = np.einsum("...i,...i->...", diff, direction, optimize=False)
        covered |= segment_ok(a, b, square(direction))
    covered[0, 0] = True
    assert covered.all(), "candidate omitted from radius witness"
    return rel + width * np.arange(nodes)[:, None], r2


def rounded(publisher, kw, q, origin, order, points, dots, q2, width, observed, cut, tau, logtau, marks, v, split):
    count = observed["count"]
    wire = publisher.publish(kw[:M], order, width, count)
    chosen, r2 = verify_wire(wire, points, count)
    center = dots[:, :, chosen].max(axis=-1).sum(axis=0)
    lower = score_lower(center, q2, r2)
    hit = proposals(lower, width, cut, 4)
    # Compare each address against the actual outward binary64 consumer.
    reader_caps, reader_ids, _ = publisher.consume(
        kw, q, origin.astype(object) << 231, order, width, count, wire)
    assert np.array_equal(reader_ids, chosen)
    cutoff = np.nextafter(reader_caps / np.nextafter(tau[:, None], 0.), np.inf).max(axis=0)
    actual = np.nextafter(marks, 0.) <= np.repeat(cutoff, width)
    actual[0] = False
    assert np.array_equal(actual, hit)
    saturation = decide(lower, logtau + origin[None, :, None], 4).any(axis=0)
    assert np.array_equal(saturation, cutoff >= 1)
    paid = hit.copy()
    paid[chosen] = paid[0] = True
    nrows = int(paid.sum()) + N - M
    nodes = len(points)
    key_cost = ROW * nrows + overhead(nodes)
    record = dict(order=observed["order"], width=width, count=count, nodes=nodes,
                  record_sha256=sha256(wire).hexdigest(), index_B=overhead(nodes),
                  prototype_K_B=ROW * chosen.size, proposals=int(hit.sum()),
                  skipped_after_prototypes=int((~hit.reshape(nodes, width).any(axis=1)).sum()),
                  saturated=int((cutoff >= 1).sum()), raw_K_rows=nrows, K_B=key_cost,
                  V_B=v, joint_B=key_cost + v, margin_B=split - key_cost - v)
    assert record == observed and record["margin_B"] < 0
    return hit, paid


def diagnostics(weights, bought):
    """Retrospective ordinary missing mass. It is independent of sampled-hit recovery."""
    return ((weights[:, :M][:, ~bought].sum(axis=1)) / weights.sum(axis=1)).round(10).tolist()


def fixture():
    # Exact midpoint fits a zero-radius pair. Endpoints shifted by a
    # positive orthogonal component cannot pass this same zero-radius test.
    neg = np.array([1 << 56, (1 << 56)+1, 2, 3], dtype=np.int64)
    eye = np.array([1 << 57, 1 << 57, 0, -1], dtype=np.int64)
    length = np.array([1 << 58, 1 << 58, 0, 2], dtype=np.int64)
    assert segment_ok(neg, eye, length).tolist() == [True, False, False, False]
    assert decide(np.array([0, 1]), (1, 1)).tolist() == [False, True]
    assert np.maximum([0, 3, 1], 2).sum() == 7
    assert overhead(9) == 384
    assert np.array_equal(units(np.array([0x3f80, 0xbf80], dtype="<u2"), 0), [1, -1])
    assert np.array_equal(proposals(np.array([[4, 1]]), 2, np.full((2, 1, 4), 4)),
                          [False, True, False, False])
    return True


def check(args, audit, grant):
    assert all(file_sha(args.subject / name) == pin for name, pin in PINS.items())
    sys.path.insert(0, str(args.subject.resolve()))
    import prototype as publisher
    path = args.raw / "pg19-65536/layer_17.npz"
    assert file_sha(path) == ARCHIVE
    assert (grant["pool"], grant["visible"]) == (M, N)
    with np.load(path, allow_pickle=False) as capture:
        assert capture["query_positions"][127] == N - 1
        qi = units(capture["q"][127, :4], 14)
        kw = capture["k"][:N, 0].copy()
        ki = units(kw, 21)
        values = np.ldexp(units(capture["v"][:N, 0], 30).astype(float), -30)
    assert np.abs(qi).max() < 2**18 and np.abs(ki).max() < 2**26
    # All 128-component integer dots and their differences fit int64.
    # The squared norm of a group difference is <32*2^54 = 2^59.
    q = np.ldexp(qi.astype(float), -14)
    full = qi @ ki.T
    origin = full[:, KNOWN].max(axis=1)
    assert KNOWN[full[:, KNOWN].argmax(axis=1)].tolist() == grant["origin_rows"]
    shifted = full - origin[:, None]
    local, seed = audit.clock_tape(65536, N-1, M)
    marks = np.load(args.tape, allow_pickle=False) if args.tape else local
    assert seed == grant["seed"] and marks.shape == (M,) and marks.dtype.str == "<f8"
    print("clock mismatch count on this host", int(np.count_nonzero(marks != local)), flush=True)
    assert digest(marks) == TAPE, "provide archived --tape when the host clock differs"
    assert ((marks > 0) & (marks < 1)).all()
    logu = np.array([logbounds(x) for x in marks]).T
    split = historical_split(args.subject, shifted, logu)
    sample, tau, logtau, weights = granted(grant, audit, shifted, values, marks, logu)
    budget = split["joint_B"]
    v = sample["V_B"]
    assert budget == 3808384 and v == 166656
    base = (N - M + 1) * ROW + v
    cut = logtau + logu[:, None, :] + origin[None, :, None]
    pinned = read(args.subject / "evidence/support-127.json")
    assert pinned["earned"] == tau.tolist() and pinned["stops"] == sample["stops"]
    assert pinned["output_sha256"] == sample["output_sha256"]
    for key, val in dict(offset=127, nominal=65536, m=M, n=N, origin_rows=grant["origin_rows"],
                         split_K_B=split["K_B"], split_V_B=split["V_B"], common_norm_B=LINE).items():
        assert pinned[key] == val
    supports = {(r["groups"], r["width"]): r for r in pinned["observations"]}
    attempts = read(args.subject / "evidence/prototypes-127.json")["attempts"]
    assert len(attempts) == 34 and len(supports) == len(pinned["observations"]) == 21
    assert {(r["order"], r["width"], r["count"]) for r in attempts} == {
        (name, w, c) for name in ORDERS for w in WIDTHS[:-1] for c in (1, 2, 4) if c < w}
    report = dict(
        call="SmolLM3 PG-19 nominal 65536, layer 17, KV group 0, offset 127",
        pool=M, visible=N, template="sink:0:16 mass-sparse", common_norm_B=LINE, split=split,
        fixed_base_B=base, sample=sample, pins=PINS, npz_sha256=ARCHIVE, tape_sha256=TAPE,
        repo_sha256={str(p): file_sha(p) for p in [FIXED, TRANSCRIPT, MATCHED, SPLIT, GRANTS / "audit.py"]},
        widths=list(WIDTHS), support={}, singleton={}, rounded={}, fixture=fixture())
    print("gate", sample, flush=True)
    hits_hash = sha256()
    receipts = []
    variable = {}
    for name, order in {"joint": np.arange(128), **ORDERS}.items():
        groups = order.reshape(1 if name == "joint" else 4, -1)
        dots = np.array([qi[:, g] @ ki[:M, g].T for g in groups])
        assert np.array_equal(dots.sum(axis=0), full[:, :M])
        dots[:, :, 0] = dots[:, :, 1]  # All tested regions containing the sink also contain row one.
        if name != "joint":
            q2 = square(qi[:, groups])
            points = ki[:M, groups].copy()
            points[0] = points[1]
            report["singleton"][name] = {}
        previous = np.zeros(M, dtype=bool)
        summary = dict(proposals=[], room_before_index_B=[], skipped=[])
        if name != "joint":
            summary.update(c1_floor_B=[], c2_floor_B=[], c2_sealed_rows=[])
        for width in WIDTHS:
            starts = np.arange(0, M, width)
            nodes = len(starts)
            support = np.maximum.reduceat(dots, starts, axis=2).sum(axis=0)
            hit = proposals(support, width, cut)
            assert (previous <= hit).all()
            previous = hit
            counts = np.add.reduceat(hit.astype(np.int64), starts)
            total = int(counts.sum())
            ideal = base + total * ROW
            obs = supports[name, width]
            skipped = int((counts == 0).sum())
            for key, val in dict(proposals=total, regions=nodes, skipped=skipped, raw_K_B=ideal - v,
                                 V_B=v, before_index_joint_B=ideal, room_B=budget - ideal).items():
                assert obs[key] == val
            # Diagnostics use the earned cuts as constants, without assigning
            # them the interpretation of an adaptive expected-cost theorem.
            exact_full = full[:, :M].copy()
            exact_full[:, 0] = exact_full[:, 1]
            joint = np.maximum.reduceat(exact_full, starts, axis=1)
            assert (support >= joint).all()
            scale = math.ldexp(1., -35) / math.sqrt(128.)
            excess = (support - joint) * scale
            p = (np.exp((support - origin[:, None]) * scale) / tau[:, None]).max(axis=0)
            fixed_expectation = np.repeat(np.minimum(1., p), width)[1:M].sum()
            assert abs(obs["expected"] - fixed_expectation) < 1.e-7
            assert abs(obs["median_excess"] - np.median(excess)) < 1.e-12
            assert abs(obs["p95_excess"] - np.quantile(excess, .95)) < 1.e-12
            summary["proposals"].append(total)
            summary["room_before_index_B"].append(budget - ideal)
            summary["skipped"].append(skipped)
            hits_hash.update(np.packbits(hit, bitorder="little").tobytes())
            if width == 16:
                bought = hit.copy()
                bought[0] = True
                summary["W16_unread_ordinary_fraction_observed"] = diagnostics(weights, bought)
                if name == "joint":
                    tape = next(r for r in read(TRANSCRIPT) if r["array"] == "65216_65_mass-sparse")
                    assert ids(hit) == tape["proposals"]
                    assert ids(np.r_[bought, np.ones(N-M, bool)]) == tape["K_ids"]
                    assert budget - ideal - 32 * nodes - LINE == grant["split_joint_margin_B"]
            if name == "joint":
                continue
            n1, n2 = (int(np.maximum(counts, c).sum()) for c in (1, 2))
            summary["c1_floor_B"].append(base + ROW * n1 + overhead(nodes))
            summary["c2_floor_B"].append(base + ROW * n2 + overhead(nodes))
            summary["c2_sealed_rows"].append(n2)
            assert base + ROW * n2 > budget
            if base + ROW * n1 <= budget:
                assert width in (8, 16)
                panels = points.reshape(nodes, width, 4, 32)
                best = singleton(panels, dots, q2, width, cut, base)
                assert best["joint_B"] - best["index_B"] > budget
                report["singleton"][name][str(width)] = best
            if width >= 32:
                assert ideal > budget
            for obs in attempts:
                if (obs["order"], obs["width"]) != (name, width):
                    continue
                panels = points.reshape(nodes, width, 4, 32)
                proposed, paid = rounded(publisher, kw, q, origin, order, panels, dots, q2, width, obs,
                                         cut, tau, logtau, marks, v, budget)
                assert (hit <= proposed).all()
                receipts.append([name, width, obs["count"], ids(proposed), ids(paid)])
                assert obs["joint_B"] >= summary["c1_floor_B"][-1]
                if obs["count"] > 1:
                    assert obs["joint_B"] >= summary["c2_floor_B"][-1]
                if obs["joint_B"] == min(t["joint_B"] for t in attempts):
                    report["rounded"]["best"] = {**obs,
                        "unread_ordinary_fraction_observed": diagnostics(weights, paid)}
        report["support"][name] = summary
        print("verified", name, flush=True)
        if name != "joint" and args.variable:
            from variable import node_costs
            variable[name] = node_costs(points, dots, q2, cut)
    if args.variable:
        from variable import summary_dp
        report["variable"] = summary_dp(variable, base, budget)
    assert len(receipts) == len(attempts)
    assert set(report["singleton"]["contiguous"]) == set(report["singleton"]["rotary_pairs"]) == {"8", "16"}
    report["support_masks_sha256"] = hits_hash.hexdigest()
    report["rounded"].update(attempts=len(receipts),
        address_sets_sha256=sha256(json.dumps(receipts, separators=(",", ":")).encode()).hexdigest())
    print("rounded", report["rounded"]["best"]["joint_B"], flush=True)
    if args.prior:
        previous = read(args.prior)
        assert previous["source_sha256"] == PINS
        assert previous["sample"]["output_sha256"] == sample["output_sha256"]
        for row, item in zip(receipts, previous["prototype_replay"], strict=True):
            assert row == [item[k] for k in ("order", "width", "count", "proposal_ids_sha256", "paid_sealed_K_ids_sha256")]
        for entry in previous["singleton_oracle"]:
            actual = report["singleton"][entry["groups"]][str(entry["width"])]
            assert actual["best_offsets_sha256"] == entry["best_id_offsets_sha256"]
            assert actual["joint_B"] == entry["minimum_joint_B"]
    args.out.write_text(json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n")


def main():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled.")
    p = ArgumentParser(description=__doc__)
    for key in ("subject", "raw", "tape", "out", "make-tape", "prior"):
        p.add_argument("--" + key, type=Path)
    p.add_argument("--self-test", action="store_true")
    p.add_argument("--variable", action="store_true")
    args = p.parse_args()
    if args.self_test:
        print("fixture", fixture())
        if args.variable:
            from variable import fixture as variable_fixture
            print("variable fixture", variable_fixture())
        return
    sys.path.insert(0, str(GRANTS.resolve()))
    import audit
    grant, = (r for r in read(FIXED)["results"]
              if (r["offset"], r["arm"], r["grid"]) == (127, "sink:0:16", "mass-sparse"))
    if args.make_tape:
        marks, seed = audit.clock_tape(65536, N-1, M)
        assert digest(marks) == TAPE and seed == grant["seed"]
        np.save(args.make_tape, marks, allow_pickle=False)
        print(TAPE)
        return
    if None in (args.subject, args.raw, args.out):
        p.error("--subject, --raw, and --out are required for native checks")
    check(args, audit, grant)


if __name__ == "__main__":
    main()

