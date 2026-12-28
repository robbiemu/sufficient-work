#!/usr/bin/env python3
"""Compare a packed C2 prefix to direct-first-only, with checked completion."""
import argparse
import ctypes as ct
from fractions import Fraction as F
import hashlib
import json
from pathlib import Path
import platform
from statistics import median
from struct import Struct
from time import perf_counter

import numpy as np
import torch

import replay_tc_c2_fast as fast
from audit_tc_c2_directional import sha256
from check_tc_c2_boundaries import exact_restart
from replay_tc_c2_directional import BLOCK, fd_slots, prepare
from replay_tc_c2_packed import BITS, HEADER, screen
from replay_tc_c2_sample_space import sample_factor


def load(path):
    lib = fast.load(path)
    lib.certify_range.argtypes = [ct.c_int]*4 + [ct.c_void_p]*5
    lib.certify_range.restype = ct.c_int
    return lib


def extend(lib, x, state, p, y):
    """Keep the first p columns of this X's trusted packet. Verify fresh keys after p."""
    n, d = x.shape
    width, stored, bits, length = HEADER.unpack_from(state)
    if (width != d or not 1 <= p <= stored <= d <= 1024 or p == d or not 1 <= n <= 1024
            or length != len(state) or length != fast.size(stored) or bits != BITS
            or y.shape != (n, d-p) or any(
                a.device.type != "cpu" or a.dtype != torch.float64 or not a.is_contiguous()
                for a in (x, y))):
        raise ValueError("incompatible packet or trial")
    data = bytearray(fast.size(d))
    stop = fast.size(p)
    memoryview(data)[HEADER.size:stop] = memoryview(state)[HEADER.size:stop]
    z, r = x.new_empty((d, d-p)), torch.empty_like(y)
    end = lib.certify_range(n, d, p, d-p, x.data_ptr(), y.data_ptr(), z.data_ptr(),
                            r.data_ptr(), ct.addressof(ct.c_char.from_buffer(data)))
    if not p <= end <= d:
        raise ValueError("unsupported verifier input or arithmetic")
    HEADER.pack_into(data, 0, d, end, BITS, fast.size(end))
    return bytes(memoryview(data)[:fast.size(end)])


def once(lib, x, raw, xx, ww, k, max_exact_work):
    """xx and ww must be exact resident widenings of x and raw. Time to int8 bank."""
    n, d = x.shape
    start = perf_counter()
    _, lam, _ = prepare(xx, ww)
    common = perf_counter()
    if k == 1:  # No solve or verifier products for direct rounding alone.
        trial = common
        packet = HEADER.pack(d, 1, BITS, HEADER.size)
    else:
        y = fast.propose(xx, k, lam)
        trial = perf_counter()
        packet = fast.certify(lib, xx, y)
        del y
    ready = perf_counter()
    first = fast.readout(lib, packet, raw, ww)
    p = int(first[1].min())
    screened = perf_counter()

    joined = None
    last = first
    proposed = packed = checked = screened
    cut = p
    if p < d:
        y = sample_factor(xx[:, p:], lam, BLOCK).contiguous()
        proposed = perf_counter()
        joined = extend(lib, xx, packet, p, y)
        del y
        packed = perf_counter()
        last = fast.readout(lib, joined, raw, ww)
        cut = int(last[1].min())
        if cut < p:
            raise AssertionError("lost a previously certified column")
        checked = perf_counter()
    full, lengths = last[:2]
    end = checked
    if cut < d:
        missing = int((lengths < d).sum())
        work = missing*(d-cut)*n*n*(n+d-cut)
        if max_exact_work is not None and work > max_exact_work:
            raise RuntimeError(f"no bank returned, rational repair exceeds budget ({work} > {max_exact_work})")
        rows = exact_restart(x, raw, fast.prefixes(full, lengths))
        full = torch.tensor(rows, dtype=torch.int8, device="cpu")
        end = perf_counter()
    sample = dict(common=common-start, trial=trial-common, verify_pack=ready-trial,
                  screen=screened-ready, suffix_trial=proposed-screened,
                  suffix_verify_pack=packed-proposed, rescreen=checked-packed,
                  exact=end-checked, fallback=end-screened, total=end-start)
    return full, (packet, first), (joined, last), {key: 1000*v for key, v in sample.items()}


def check_packet(packet, result, full, raw, warm):
    d, stored, _, _ = HEADER.unpack_from(packet)
    partial, lengths, read, traffic, native = result
    rows = fast.prefixes(partial, lengths)
    if rows != fast.prefixes(full, lengths):
        raise AssertionError("screen and final bank differ")
    if warm and screen(packet, raw) != (rows, read):
        raise AssertionError("screen differs from unbounded integer replay")
    prefix = lengths.tolist()
    radii = [Struct("<Q").unpack_from(packet, fast.size(j+1)-8)[0] for j in range(1, stored)]
    # Native reads one full peak scan per row, then visits up to the first failure.
    # On retry allow two full FP64 scans plus a full binary32 lattice conversion.
    weight_bytes = (8*(raw.size + sum(min(z+1, stored) for z in prefix))
                    if native else 20*raw.size)
    return dict(sha256=hashlib.sha256(packet).hexdigest(), stored=stored, packet_bytes=len(packet),
                prefix=prefix, shortest=min(prefix), accepted_codes=sum(prefix),
                incomplete_rows=sum(z < d for z in prefix), native=native,
                max_radius_ticks=max(radii, default=0), distinct_read_bytes=read,
                readout_operand_bytes=traffic, weight_operand_bytes_upper=weight_bytes)


def account(full, first, last, raw, n, k, expected, warm):
    m, d = raw.shape
    if full.dtype != torch.int8 or full.shape != (m, d):
        raise AssertionError("invalid bank")
    digest = hashlib.sha256(full.numpy().tobytes()).hexdigest()
    if digest != expected:
        raise AssertionError("bank differs from integer audit")
    a = check_packet(*first, full, raw, warm)
    p = a["shortest"]
    b = check_packet(*last, full, raw, warm) if p < d else None
    final = b or a
    cut, missing = final["shortest"], final["incomplete_rows"]
    solves = missing*(d-cut)
    # Upper bounds count original input operands. Lattice conversion reads binary32.
    columns = dict(common=d, trial=2*d if k > 1 else 0, verifier=3*d+k-1 if k > 1 else 0,
                   suffix_trial=d-p, suffix_verifier=3*d+d-p if b else 0)
    join = fast.size(p) if b else 0  # original header read, records copied
    packets = [a, b] if b else [a]
    serialize = (a["packet_bytes"] if k > 1 else 0) + (b["packet_bytes"] if b else 0)
    first_width = k if k > 1 else 0
    return dict(k=k, retained_bytes=a["packet_bytes"], initial=a, repair=b,
                codes_sha256=digest, total_codes=m*d, join_operand_bytes=join,
                serialization_copy_bytes=serialize,
                packet_operand_bytes=serialize+join+sum(r["readout_operand_bytes"] for r in packets),
                weight_operand_bytes_upper=16*raw.size+sum(r["weight_operand_bytes_upper"] for r in packets)
                                           +(4*raw.size if missing else 0),
                activation_columns_fp64_upper=columns, exact_input_columns_fp32=d if missing else 0,
                activation_operand_bytes_upper=8*n*sum(columns.values())+(4*n*d if missing else 0),
                verifier_dot_terms=2*n*d*(first_width+d-p),
                workspace_examples_bytes=dict(initial_verifier=8*first_width*(n+d),
                                              initial_buffer=fast.size(k) if k > 1 else 0,
                                              suffix_verifier=8*(d-p)*(n+d),
                                              suffix_buffer=fast.size(d) if b else 0,
                                              suffix_inverse=8*n*n if b else 0),
                exact=dict(rows=missing, cut=cut, solves=solves,
                           repeated_codes=final["accepted_codes"]+solves-m*d,
                           outer_sum_terms=missing*n*n*(d-cut)*(d-cut+1)//2))


@torch.inference_mode()
def measure(lib, x, raw, k, repeats, expected, max_exact_work=None):
    xx, ww = fast.resident(x), fast.resident(raw)
    n, d = x.shape
    if not 1 < k <= d or raw.shape[1] != d or repeats < 1:
        raise ValueError("need matching widths, 1 < k <= d and positive repeats")
    order = [1, k]
    records = {}
    for rep in range(repeats+1):
        for cap in order:
            full, first, last, sample = once(lib, x, raw, xx, ww, cap, max_exact_work)
            receipt = account(full, first, last, raw, n, cap, expected, rep == 0)
            if not rep:
                records[cap] = (receipt, [])
            elif receipt != records[cap][0]:
                raise AssertionError("summary or decisions changed")
            else:
                records[cap][1].append(sample)
            del first, last, full
        order.reverse()
    methods = []
    for receipt, samples in records.values():
        medians = {key: median(s[key] for s in samples) for key in samples[0]}
        methods.append(dict(**receipt, samples_ms=samples, median_ms=medians))
    return dict(n=n, d=d, outputs=len(raw), bits=BITS, block=BLOCK, fd16_cap_bytes=8*fd_slots(n, d),
                warmups=1, repeats=repeats, max_exact_work=max_exact_work, methods=methods)


@torch.inference_mode()
def self_test(lib):
    from exact_tc_c2_schur import ref_keys, ref_path
    from replay_tc_c2_directional import restart

    checks = split_checks = exact_solves = 0

    def check(x, raw, k):
        nonlocal checks, split_checks, exact_solves
        xx, ww = fast.resident(x), fast.resident(raw)
        n, d = x.shape
        cols = [list(map(F, col)) for col in x.T.tolist()]
        keys = ref_keys(cols, sum(a*a for col in cols for a in col)/(50*d))
        refs = []
        for row in raw.tolist():
            peak = F(max(map(abs, row))) or 1
            refs.append(ref_path(keys, [3*F(z)/peak for z in row]))
        expected = np.array([r[0] for r in refs], dtype=np.int8)
        digest = hashlib.sha256(expected.tobytes()).hexdigest()
        full, first, last, _ = once(lib, x, raw, xx, ww, k, None)
        row = account(full, first, last, raw, n, k, digest, True)
        assert full.tolist() == expected.tolist()
        exact_solves += row["exact"]["solves"]
        checks += full.numel()
        for packet in (first[0], last[0]):
            if packet is None:
                continue
            for j in range(1, HEADER.unpack_from(packet)[1]):
                *t, e = Struct(f"<{j}iQ").unpack_from(packet, fast.size(j))
                assert sum((a*(1 << BITS)+b)**2 for a, b in zip(keys[j], t, strict=True)) <= e*e
            visits = []
            screen(packet, raw, visits)
            for i, j, center, r2 in visits:
                assert (refs[i][1][j]-center)**2 <= r2
        # With identical keys, changing the split must preserve every byte.
        y = fast.propose(xx, d, prepare(xx, ww)[1])
        for trial in (y, 0.99*y, torch.zeros_like(y)):
            whole = fast.certify(lib, xx, trial)
            p = min(k, d-1, HEADER.unpack_from(whole)[1])
            head = fast.certify(lib, xx, trial[:, :p].contiguous())
            assert extend(lib, xx, head, p, trial[:, p:].contiguous()) == whole
            split_checks += 1
        return row, refs, first[1]

    x = np.array([[3, 1, 0]], dtype=np.float32)
    raw = np.array([[1, 19/16, 24], [1, -13/16, 12], [.5, 3, 0], [-.5, -3, 0],
                    [0, 0, 0]], dtype=np.float32)
    row, refs, first = check(x, raw, 2)
    assert all(q == [0, 0, 3] and v[1] == F(1, 2) for q, v in refs[:2])
    assert refs[2][1][1] > 3 and refs[3][1][1] < -3
    assert row["initial"]["prefix"] == [1, 1, 2, 2, 2]
    assert row["repair"]["prefix"] == [1, 1, 3, 3, 3] and row["exact"]["solves"] == 4
    xx, ww = fast.resident(x), fast.resident(raw)
    w, lam, _ = prepare(xx, ww)
    old = restart(xx, w, lam, *first[:2]).tolist()[:2]  # May vary with the platform.
    try:
        once(lib, x, raw, xx, ww, 2, 0)
    except RuntimeError as error:
        assert "rational repair exceeds budget" in str(error)
    else:
        raise AssertionError("returned an unchecked bank")
    test = measure(lib, x, raw, 2, 3, row["codes_sha256"])
    assert all(r["exact"]["rows"] == 2 for r in test["methods"])
    x = np.array([[3, 1]], dtype=np.float32)
    row, refs, _ = check(x, np.array([[169, 180]], dtype=np.float32), 2)
    assert refs == [([3, 2], [F(169, 60), F(5, 2)])] and row["exact"]["solves"] == 1
    # Exact repair starts at the shortest cut, repeating row 1's second code.
    x = np.eye(4, dtype=np.float32)
    raw = np.array([[.5, 1.5, 0, 3], [.5, 0, 1.5, 3], [0, 0, 0, 0]], dtype=np.float32)
    row, _, _ = check(x, raw, 4)
    assert row["initial"]["prefix"] == row["repair"]["prefix"] == [1, 2, 4]
    assert row["exact"]["repeated_codes"] == 1 and row["exact"]["solves"] == 6
    x = np.eye(3, dtype=np.float32)
    raw = np.array([[.5, 3, -3], [0, 0, 0]], dtype=np.float32)
    assert check(x, raw, 3)[0]["repair"] is None
    raw[0, 0] = 2.**-50
    assert not check(x, raw, 2)[0]["initial"]["native"]
    xx = fast.resident(x)
    head = HEADER.pack(3, 1, BITS, HEADER.size)
    for bad in (float("nan"), float("inf"), 2.**-81):
        try:
            extend(lib, xx, head, 1, xx.new_full((3, 2), bad))
        except ValueError:
            pass
        else:
            raise AssertionError("unsupported trial admitted")
    # Real coefficient -32/(1+41/42) cannot fit the signed Q27 record at j=2.
    x = np.array([[0, 32, 1]+[0]*18], dtype=np.float32)
    raw = np.array([[0, .375, 3]+[0]*18], dtype=np.float32)
    row, _, _ = check(x, raw, 4)
    assert row["initial"]["stored"] == row["repair"]["stored"] == 2
    assert row["exact"]["solves"] == 19

    rng = np.random.default_rng(739)
    for i in range(32):
        n, d = 1+i%5, 3+i%10
        x = rng.normal(size=(n, d)).astype(np.float32)
        raw = rng.normal(size=(4, d)).astype(np.float32)
        check(x, raw, 1 + i % d)
    return dict(rational_codes=checks, split_packets=split_checks, exact_solves=exact_solves,
                tie_exact=[[0, 0, 3]]*2, tie_observed_fp64=old)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lib", type=Path, required=True)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--self-test", action="store_true")
    source.add_argument("--trace", type=Path, nargs="+")
    parser.add_argument("--audit", type=Path)
    parser.add_argument("--k", type=int, default=230)
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--max-exact-work", type=int, help="abort before oversized rational completion")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("enable assertions")
    torch.set_num_threads(1)
    torch.set_num_interop_threads(1)
    lib = load(args.lib)
    if args.self_test:
        print(json.dumps(self_test(lib)))
        return
    if not args.audit or args.repeats < 3:
        parser.error("need integer audit and at least three repeats")
    if args.max_exact_work is not None and args.max_exact_work < 0:
        parser.error("negative rational repair budget")
    pins = {r["source"]["sha256"]: r for r in map(json.loads, args.audit.read_text().splitlines())}
    files = ("tc_prefix.cpp", "replay_tc_c2_fast.py", "replay_tc_c2_packed.py",
             "replay_tc_c2_directional.py", "replay_tc_c2_sample_space.py", "replay_tc_c2.py",
             "replay_tc_c2_schur.py", "audit_tc_c2_directional.py", "check_tc_c2_boundaries.py",
             "exact_tc_c2_directional.py", "exact_tc_c2_independent.py", "exact_tc_c2_schur.py")
    deps = {name: sha256(Path(__file__).with_name(name)) for name in files}
    for path in args.trace:
        pin = pins[sha256(path)]
        if (not pin["complete"] or not pin["source"]["pin_verified"] or pin["outputs"] != 16
                or pin["certified_codes"] != 16*pin["d"] or pin["unresolved"]
                or pin["script_sha256"] != deps["audit_tc_c2_directional.py"]):
            raise ValueError("need complete pinned reference")
        with np.load(path, allow_pickle=False) as f:
            x, raw = f["activations"], f["weight"][:16]
        if x.shape != (pin["n"], pin["d"]) or raw.shape != (16, pin["d"]):
            raise ValueError("reference shape mismatch")
        result = measure(lib, x, raw, args.k, args.repeats, pin["codes_sha256"], args.max_exact_work)
        print(json.dumps(dict(source=pin["source"], script_sha256=sha256(Path(__file__)),
                              dependencies_sha256=deps, library_sha256=sha256(args.lib),
                              audit_sha256=sha256(args.audit), audit_seconds=pin["audit_seconds"],
                              python=platform.python_version(), torch=torch.__version__, numpy=np.__version__,
                              threads=torch.get_num_threads(), **result), allow_nan=False), flush=True)


if __name__ == "__main__":
    main()
