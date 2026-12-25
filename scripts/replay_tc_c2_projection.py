#!/usr/bin/env python3
"""Checked C2 calibration when new weight rows arrive for frozen activations.

Internal cache objects belong to exactly one run. A changing input, order,
damping or numerical contract requires rebuilding every one of them.
"""
import argparse
import ctypes as ct
from dataclasses import dataclass
from fractions import Fraction as F
import hashlib
import json
from pathlib import Path
import platform
from statistics import median
from time import perf_counter

import numpy as np
import torch

import audit_tc_c2_directional as integer
import replay_tc_c2_directional as base
import replay_tc_c2_fast as packet
from check_tc_c2_boundaries import exact_restart
from replay_tc_c2_packed import BITS, HEADER, screen

ORDER = ("fresh", "fp64", "fp32", "projection", "full", "joint")
BATCH, CALLS, CAP = 16, 5, 230
LIMIT = 1_000_000


def load(path):
    lib = packet.load(path)
    lib.check_keys.argtypes = [ct.c_int]*3 + [ct.c_void_p]*4
    lib.check_keys.restype = ct.c_double
    lib.read_keys.argtypes = [ct.c_int]*4 + [ct.c_void_p]*6 + [ct.c_double]
    lib.read_keys.restype = ct.c_int
    lib.project_keys.argtypes = [ct.c_int]*3 + [ct.c_void_p]*6
    lib.project_keys.restype = ct.c_int
    return lib


@dataclass(frozen=True)
class Keys:
    y: torch.Tensor
    error: torch.Tensor
    length: torch.Tensor
    propagation: float

    def payload(self):
        arrays = self.y, self.error, self.length
        if any(a.untyped_storage().nbytes() != a.nbytes for a in arrays):
            raise ValueError("unaccounted backing allocation")
        return HEADER.size + 8 + sum(a.nbytes for a in arrays)


def verified(lib, x, p, y):
    """Verify the supplied suffix trial. No residual allocated by a full packet."""
    n, d = x.shape
    if (not 1 <= p < d <= 1024 or not 1 <= n <= 1024 or y.shape != (n, d-p)
            or any(a.device.type != "cpu" or not a.is_contiguous() or a.dtype != torch.float64
                   for a in (x, y))):
        raise ValueError("unsupported solve")
    error, length = x.new_empty(d-p), x.new_empty(d-p)
    dp = lib.check_keys(n, d, p, x.data_ptr(), y.data_ptr(), error.data_ptr(), length.data_ptr())
    if not 0 <= dp < float("inf"):
        raise ValueError("failed key verification")
    return Keys(y, error, length, dp)


def solve(lib, x, p, lam):
    trial = base.sample_factor(x[:, p:], lam, base.BLOCK).contiguous()
    return verified(lib, x, p, trial)


def apply_keys(lib, x, raw, p, keys, codes):
    n, d = x.shape
    m = len(raw)
    if (not 1 <= m <= 1024 or raw.shape != (m, d) or codes.shape != raw.shape
            or codes.dtype != torch.int8 or codes.device.type != "cpu" or not codes.is_contiguous()
            or keys.y.shape != (n, d-p) or keys.error.shape != keys.length.shape
            or keys.error.shape != (d-p,) or any(a.dtype != torch.float64 or not a.is_contiguous()
            or a.device.type != "cpu" for a in (x, raw, keys.y, keys.error, keys.length))):
        raise ValueError("incompatible read operands")
    cut = lib.read_keys(n, d, m, p, x.data_ptr(), raw.data_ptr(), keys.y.data_ptr(), codes.data_ptr(),
                        keys.error.data_ptr(), keys.length.data_ptr(), keys.propagation)
    if not p <= cut <= d:
        raise ValueError("invalid forward sweep")
    return cut


def project(lib, x, keys, k):
    """Keys are indexed by 1..d-1. Retain records for 1..k-1 only."""
    n, d = x.shape
    if keys.y.shape != (n, d-1) or not 2 <= k <= d:
        raise ValueError("need a full set of checked keys")
    y = keys.y[:, :k-1].contiguous()
    z = x.new_empty((k-1, k-1))
    buf = bytearray(packet.size(k))
    stored = lib.project_keys(n, d, k, x.data_ptr(), y.data_ptr(), keys.error.data_ptr(),
                              keys.length.data_ptr(), z.data_ptr(), ct.addressof(ct.c_char.from_buffer(buf)))
    if not 1 <= stored <= k:
        raise ValueError("invalid projection")
    HEADER.pack_into(buf, 0, d, stored, BITS, packet.size(stored))
    return bytes(memoryview(buf)[:packet.size(stored)])


def keep(keys, count, narrow):
    """Round the checked trials if requested, increasing both bounds."""
    y = keys.y[:, :count]
    if not 1 <= count <= keys.y.shape[1]:
        raise ValueError("invalid cache size")
    if not narrow:
        return Keys(y.contiguous().clone(), keys.error[:count].clone(),
                    keys.length[:count].clone(), keys.propagation)

    def up(z):
        return torch.where(z == 0, z, torch.nextafter(z, torch.full_like(z, torch.inf)))

    length = keys.length[:count]
    # All nonzero trials passed [2^-80,2^80], including the exponent extremes.
    error = up(keys.error[:count] + length*2.**-24)
    extended = up(length*(1+2.**-24))
    return Keys(y.float().contiguous(), error, extended, keys.propagation)


def join(early, rest):
    return Keys(torch.cat((early.y.double(), rest.y), dim=1),
                torch.cat((early.error, rest.error)), torch.cat((early.length, rest.length)),
                max(early.propagation, rest.propagation))


def terms(n, width):
    if not width:
        return 0
    blocks = [min(32, j) for j in range(width, 0, -32)]
    return n*n*(2*width-blocks[-1]) + 2*n*sum(b*b for b in blocks)


def one_call(lib, x, raw, xx, ww, lam, method, cached, k, key_cap, limit):
    """Only this batch's rows are available here. Time through completed output and retention."""
    n, d = xx.shape
    m = len(ww)
    start = perf_counter()
    writing = method == "projection" and cached is None
    state = cached if isinstance(cached, bytes) else HEADER.pack(d, 1, BITS, HEADER.size)
    codes, lengths, distinct, traffic, native = packet.readout(lib, state, raw, ww)
    p = int(lengths.min())
    first = codes.clone()
    scanned = perf_counter()
    if isinstance(cached, Keys):
        used = cached.y.shape[1]
        if p != 1:
            raise AssertionError("prefix and keys cannot share this budget")
        keys = cached if used == d-1 else join(cached, solve(lib, xx, 1+used, lam))
        # Partial caches are widened by join. A full FP32 cache needs the
        # same exact conversion to the sweep's FP64 operand type.
        if used == d-1 and keys.y.dtype == torch.float32:
            keys = Keys(keys.y.double(), keys.error, keys.length, keys.propagation)
    else:
        used = 0
        keys = solve(lib, xx, p, lam) if p < d else None
    verified_at = perf_counter()
    cut = apply_keys(lib, xx, ww, p, keys, codes) if p < d else d
    first_stop = cut
    swept = perf_counter()
    retry = 0
    if method == "fp32" and cut <= used:
        # Remove uncertainty from conversion and charge the full new sweep.
        retry = d-cut
        fresh = solve(lib, xx, cut, lam)
        cut = apply_keys(lib, xx, ww, cut, fresh, codes)
    second = perf_counter()
    if cut < d:
        work = m*(d-cut)*n*n*(n+d-cut)
        if limit is not None and work > limit:
            raise RuntimeError(f"unresolved at column {cut}, exact repair exceeds budget")
        codes = torch.tensor(exact_restart(x, raw, codes[:, :cut].tolist()), dtype=torch.int8)
    repaired = perf_counter()
    if cached is None:
        if method == "projection":
            cached = project(lib, xx, keys, k)
        elif method in ("fp32", "fp64"):
            cached = keep(keys, key_cap, method == "fp32")
        elif method == "full":
            cached = keys
    end = perf_counter()
    times = dict(scan=scanned-start, solve=verified_at-scanned, sweep=swept-verified_at,
                 retry=second-swept, repair=repaired-second, retain=end-repaired, total=end-start)
    width = d-p-used
    # Logical columns as in the moment comparison. Projection uses two passes
    # over the first k-1 activation columns, for the product and norm bound.
    projected = k-1 if writing else 0
    forward = min(first_stop, d-1) if p < d else 0
    if retry:
        forward += min(cut, d-1)
    columns = (d + 2*width if width else 0) + (d + 2*retry if retry else 0) + forward + 2*projected
    ledger = dict(rows=m, prefix=lengths.tolist(), shortest=p, native=native, distinct_bytes=distinct,
                  packet_operand_bytes=traffic, reused_keys=used, new_keys=width, first_stop=first_stop,
                  retry_keys=retry, exact_solves=m*(d-cut), activation_columns=columns,
                  projection_terms=n*projected**2, verifier_terms=terms(n, width)+terms(n, retry))
    return cached, codes, first, ledger, {j: 1000*t for j, t in times.items()}


def hash_cache(cache):
    if isinstance(cache, bytes):
        return hashlib.sha256(cache).hexdigest()
    if cache is not None:
        h = hashlib.sha256()
        for a in (cache.y, cache.error, cache.length):
            h.update(a.numpy().tobytes())
        h.update(cache.propagation.hex().encode())
        return h.hexdigest()


def run(lib, x, raw, xx, ww, truth, method, k, key_cap, batch, limit):
    """Top-level driver. The harness keeps copies of outputs for untimed checks only."""
    n, d = x.shape
    start = perf_counter()
    lam = float(xx.square().sum())/(50*d)
    if not 0 < lam < float("inf"):
        raise ValueError("unsupported energy")
    step = len(ww) if method == "joint" else batch
    ready = perf_counter()
    cache = None
    calls, snapshots = [], []
    times = dict(damping=1000*(ready-start))
    for i in range(0, len(ww), step):
        sl = slice(i, i+step)
        cache, codes, first, ledger, ms = one_call(lib, x, raw[sl], xx, ww[sl], lam, method, cache,
                                                  k, key_cap, limit)
        calls.append(ledger)
        snapshots.append((sl, codes, first))
        times.update({f"call{i//step}_{name}": value for name, value in ms.items()})
    times["wall"] = 1000*(perf_counter()-start)
    elapsed = times["damping"]
    for j in range(len(calls)):
        elapsed += times[f"call{j}_total"]
        times[f"through{j+1}"] = elapsed
    times["total"] = elapsed

    # Outside the timer check every actual output and prefix, even overwritten codes.
    for (sl, codes, first), ledger in zip(snapshots, calls, strict=True):
        if not torch.equal(codes, truth[sl]):
            raise AssertionError("final code mismatch")
        if isinstance(cache, bytes):
            rows, read = screen(cache, raw[sl])
            if any(row != codes[i, :len(row)].tolist() for i, row in enumerate(rows)):
                raise AssertionError("independent packet read disagrees")
            if sl.start:
                if read != ledger["distinct_bytes"] or list(map(len, rows)) != ledger["prefix"]:
                    raise AssertionError("packet ledger differs")
        for i, length in enumerate(ledger["prefix"]):
            if not torch.equal(first[i, :length], codes[i, :length]):
                raise AssertionError("wrong initial codes")
        ledger["codes_sha256"] = base.digest(codes)
    payload = len(cache) if isinstance(cache, bytes) else cache.payload() if cache else 0
    return dict(cache_sha256=hash_cache(cache), retained_bytes=8+payload, calls=calls,
                activation_columns=d+sum(c["activation_columns"] for c in calls),
                verifier_terms=sum(c["verifier_terms"] for c in calls),
                projection_terms=sum(c["projection_terms"] for c in calls)), times


@torch.inference_mode()
def compare(lib, x, raw, truth, k, batch, capacities, limit=LIMIT, repeats=len(ORDER)):
    xx, ww = packet.resident(x), packet.resident(raw)
    records = {key: dict(samples_ms=[]) for key in ORDER}
    for rep in range(repeats+1):
        shift = rep % len(ORDER)
        for label in ORDER[shift:]+ORDER[:shift]:
            record = records[label]
            if "failure" in record:
                continue
            try:
                info, times = run(lib, x, raw, xx, ww, truth, label, k, capacities.get(label), batch, limit)
            except RuntimeError as e:
                if "exact repair exceeds budget" not in str(e):
                    raise
                record["failure"] = str(e)
                continue
            if rep == 0:
                record["ledger"] = info
            else:
                if record["ledger"] != info:
                    raise AssertionError("work or output changed")
                record["samples_ms"].append(times)
    for record in records.values():
        if "failure" not in record:
            samples = record["samples_ms"]
            record["median_ms"] = {k: median(s[k] for s in samples) for k in samples[0]}
    return records


@torch.inference_mode()
def trace(lib, path, pins, previous):
    checksum = integer.sha256(path)
    pin = pins[path.name]
    if checksum != pin["sha256"]:
        raise ValueError("input changed")
    with np.load(path, allow_pickle=False) as data:
        x, raw = data["activations"], data["weight"]
    if pin["shapes"] != dict(activations=list(x.shape), weight=list(raw.shape)):
        raise ValueError("shape changed")
    n, d = x.shape
    raw = raw[:CALLS*BATCH]
    if (n, d, len(raw)) != (248, 896, 80):
        raise ValueError("unexpected panel")
    cap = 8*base.fd_slots(n, d)
    capacities = {name: (cap-32)//(n*unit+16) for name, unit in (("fp64", 8), ("fp32", 4))}
    if not (packet.size(CAP)+8 <= cap < packet.size(CAP+1)+8):
        raise AssertionError("packet capacity mismatch")
    start = perf_counter()
    audit = integer.audit(x, raw)
    elapsed = perf_counter()-start
    result = dict(source=dict(file=path.name, sha256=checksum, pin_verified=True, shapes=pin["shapes"]),
                  batch=BATCH, calls=CALLS, cap_bytes=cap, capacities=capacities,
                  prefix_cap=CAP, audit_seconds=elapsed, audit=audit,
                  proposal_block=base.BLOCK, verifier_block=32, repair_limit=LIMIT)
    if not audit["complete"]:
        return dict(**result, failure="integer audit was incomplete")

    # Untimed second reference, independent of the sample proposals and all readers.
    start = perf_counter()
    xx, ww = packet.resident(x), packet.resident(raw)
    normal, lam, _ = base.prepare(xx, ww)
    truth = base.dense_suffix(xx, normal, lam, normal[:, :0].to(torch.int8))
    result["dense_reference_ms"] = 1000*(perf_counter()-start)
    result["codes_sha256"] = base.digest(truth)
    result["batch_sha256"] = [base.digest(rows) for rows in truth.split(BATCH)]
    if result["codes_sha256"] != audit["codes_sha256"] or result["batch_sha256"][0] != previous[checksum]:
        return dict(**result, failure="reference mismatch")
    records = compare(lib, x, raw, truth, CAP, BATCH, capacities)
    for label, rec in records.items():
        if "ledger" in rec and label != "full" and rec["ledger"]["retained_bytes"] > cap:
            raise AssertionError("retention cap exceeded")
    return dict(**result, warmups=1, repeats=len(ORDER), methods=records)


@torch.inference_mode()
def self_test(lib):
    from struct import Struct
    from exact_tc_c2_independent import dot, outer_sum, solve as rational
    from exact_tc_c2_schur import ref_keys, ref_path

    rng = np.random.default_rng(4427)
    key_checks = certificates = banks = 0
    for d in (3, 5, 8, 9, 17, 32, 33, 34, 65):
        n = 1+d % 4
        x = rng.integers(-8, 9, (n, d)).astype(np.float32)/8
        raw = rng.integers(-12, 13, (6, d)).astype(np.float32)
        raw[0] = 0
        xx = packet.resident(x)
        cols = [list(map(F, a)) for a in x.T.tolist()]
        lam = sum(dot(a, a) for a in cols)/(50*d)
        exact = [rational(outer_sum(cols[j:], [F(1)]*(d-j), lam), a) for j, a in enumerate(cols)]
        trial = base.sample_factor(xx[:, 1:], float(lam), base.BLOCK).contiguous()
        for candidate in (trial, trial*.9999, trial*0.):
            verified_set = verified(lib, xx, 1, candidate)
            for keys in (verified_set, keep(verified_set, d-1, True)):
                for j, y in enumerate(keys.y.T.tolist(), 1):
                    err = [F(v)-u for v, u in zip(y, exact[j], strict=True)]
                    assert dot(err, err) <= F(keys.error[j-1].item())**2
                    assert sum(F(v)**2 for v in y) <= F(keys.length[j-1].item())**2
                    key_checks += 1
            # Rebuild each true slope independently of the C++ projection.
            buf = project(lib, xx, verified_set, d)
            _, stored, bits, size = HEADER.unpack_from(buf)
            offset = HEADER.size
            for j in range(1, stored):
                fmt = Struct(f"<{j}iQ")
                *t, e = fmt.unpack_from(buf, offset)
                lost = sum((a+(1<<bits)*dot(v, exact[j]))**2 for a, v in zip(t, cols[:j], strict=True))
                assert lost <= e*e
                offset += fmt.size
                certificates += 1
            assert size == offset == len(buf)
        if d <= 17:
            reference = ref_keys(cols, lam)
            truth = []
            for row in raw.tolist():
                width = max(map(abs, row)) or 1
                truth.append(ref_path(reference, [3*F(v)/F(width) for v in row])[0])
            checked = compare(lib, x, raw, torch.tensor(truth, dtype=torch.int8),
                              d-1, 2, {"fp64": 1, "fp32": d-2}, None, 1)
            assert all("failure" not in r for r in checked.values())
            banks += len(checked)

    # In a two-column bank even one cached key fills the whole suffix.
    x = np.array([[1, 1]], np.float32)
    raw = np.array([[0, 0], [0, 1]], np.float32)
    truth = torch.tensor([[0, 0], [0, 3]], dtype=torch.int8)
    full = compare(lib, x, raw, truth, 2, 1, {"fp64": 1, "fp32": 1}, 0, 1)
    assert full["fp32"]["ledger"]["calls"][1]["new_keys"] == 0

    # A narrowed key can land too close to a half-step. Rechecking the
    # remaining suffix separates the perturbed case, but not the exact tie.
    raw = np.array([[127, 135, 0], [-127, -135, 0]], np.float32)
    for perturb, digit, repairs in ((1, 3, 0), (0, 2, 4)):
        x = np.array([[3+perturb*2.**-22, 1+perturb*2.**-23, 0]], np.float32)
        xx, ww = packet.resident(x), packet.resident(raw)
        lam = float(xx.square().sum())/150
        early = keep(solve(lib, xx, 1, lam), 1, True)
        args = lib, x, raw, xx, ww, lam, "fp32", early, 2, 1
        _, codes, _, ledger, _ = one_call(*args, 12)
        assert ledger["first_stop"] == 1 and ledger["retry_keys"] == 2
        assert codes.tolist() == [[3, digit, 0], [-3, -digit, 0]]
        assert ledger["exact_solves"] == repairs
        if not perturb:
            try:
                one_call(*args, 11)
            except RuntimeError as e:
                if "exact repair exceeds budget" not in str(e):
                    raise
            else:
                raise AssertionError("retry ignored the repair cap")

    # Equal dimension and damping cannot authorize a stale interpretation.
    x = np.array([[1, 1, 0]], np.float32)
    raw = np.array([[.25, .375, 3]], np.float32)
    xx, ww = packet.resident(x), packet.resident(raw)
    xx2 = xx.clone()
    xx2[0, 1] = -1
    keys = solve(lib, xx, 1, 1/75)
    old, *_ = screen(project(lib, xx, keys, 2), raw)
    new, *_ = screen(project(lib, xx2, solve(lib, xx2, 1, 1/75), 2), raw)
    assert old == [[0, 1]] and new == [[0, 0]]
    # Certify a deliberately poor proposal and make the reader retry its suffix.
    weak = verified(lib, xx, 1, torch.zeros_like(keys.y))
    result = one_call(lib, x, raw, xx, ww, 1/75, "fp32", keep(weak, 1, True), 2, 1, 0)
    assert result[1].tolist() == [[0, 1, 3]] and result[3]["retry_keys"] == 2

    # An exact tie at the last code must charge repair or stop at the cap.
    x = np.array([[3, 1]], np.float32)
    raw = np.array([[169, 180]], np.float32)
    xx, ww = packet.resident(x), packet.resident(raw)
    args = lib, x, raw, xx, ww, .1, "fresh", None, 2, None
    result = one_call(*args, None)
    assert result[1].tolist() == [[3, 2]] and result[3]["exact_solves"] == 1
    try:
        one_call(*args, 0)
    except RuntimeError as e:
        if "exact repair exceeds budget" not in str(e):
            raise
    else:
        raise AssertionError("budget ignored")
    return dict(seed=4427, key_checks=key_checks, certificates=certificates, treatments=banks,
                original=old, changed=new, retry=2, exact_tie=[3, 2], cap_stop=True,
                full_fp32=True, narrowed_retry=True, retry_cap=12)


def main():
    if not __debug__:
        raise RuntimeError("enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lib", type=Path, required=True)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--self-test", action="store_true")
    group.add_argument("--trace", type=Path, nargs="+")
    parser.add_argument("--manifest", type=Path)
    parser.add_argument("--previous", type=Path)
    args = parser.parse_args()
    torch.set_num_threads(1)
    lib = load(args.lib)
    deps = ("tc_projection.cpp", "tc_moments.cpp", "tc_prefix.cpp", "audit_tc_c2_directional.py",
            "replay_tc_c2_directional.py", "replay_tc_c2_fast.py", "replay_tc_c2_sample_space.py",
            "replay_tc_c2_packed.py", "check_tc_c2_boundaries.py", "exact_tc_c2_directional.py",
            "exact_tc_c2_independent.py", "exact_tc_c2_schur.py", "replay_tc_c2.py", "replay_tc_c2_schur.py")
    meta = dict(script_sha256=integer.sha256(Path(__file__)), library_sha256=integer.sha256(args.lib),
                python=platform.python_version(), torch=torch.__version__, numpy=np.__version__,
                threads=torch.get_num_threads(),
                dependencies_sha256={n: integer.sha256(Path(__file__).with_name(n)) for n in deps})
    if args.self_test:
        print(json.dumps(dict(**meta, **self_test(lib)), indent=2))
        return
    if not args.manifest or not args.previous:
        parser.error("provide the pinned manifest and earlier integer audit")
    pins = json.loads(args.manifest.read_text())["files"]
    records = [json.loads(row) for row in args.previous.read_text().splitlines()]
    expected = {a["source"]["sha256"]: a["codes_sha256"] for a in records if a["complete"]}
    for path in args.trace:
        result = trace(lib, path, pins, expected)
        print(json.dumps(dict(**meta, manifest_sha256=integer.sha256(args.manifest),
                              previous_sha256=integer.sha256(args.previous), **result)), flush=True)


if __name__ == "__main__":
    main()
