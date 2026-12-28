#!/usr/bin/env python3
"""Replay the C2 packed prefix with a strict binary64 residual check."""
import argparse
import ctypes as ct
from fractions import Fraction as F
import hashlib
import json
from pathlib import Path
from statistics import median
from struct import Struct
import sys
from time import perf_counter

import numpy as np
import torch

from audit_tc_c2_directional import sha256
from replay_tc_c2_directional import fd_slots, prepare, restart
from replay_tc_c2_packed import BITS, HEADER, screen


def load(path):
    if sys.byteorder != "little" or BITS != 27 or HEADER.format != "<4I":
        raise RuntimeError("need little-endian packed format with 27 fractional bits")
    lib = ct.CDLL(str(path.resolve()))
    lib.certify.argtypes = [ct.c_int]*3 + [ct.c_void_p]*5
    lib.readout.argtypes = [ct.c_int]*3 + [ct.c_void_p, ct.c_char_p] + [ct.c_void_p]*3
    lib.certify.restype = lib.readout.restype = ct.c_int
    return lib


def resident(a):
    if a.ndim != 2 or a.dtype != np.float32 or not a.size or max(a.shape) > 1024:
        raise ValueError("need nonempty native binary32 matrices with dimensions <= 1024")
    bits = a.view(np.uint32) & 0x7fffffff
    if ((bits >= 0x7f800000) | ((bits > 0) & (bits < 0x800000))).any():
        raise ValueError("nonfinite or subnormal input")
    return torch.tensor(a, dtype=torch.float64, device="cpu").contiguous()


def propose(x, k, lam):
    """Untrusted batched sample keys, using the same reverse factor as sample_factor."""
    a, b = x[:, :k], x[:, k:]
    gram = b @ b.T
    gram.diagonal().add_(lam)
    u = torch.cholesky_solve(a, torch.linalg.cholesky(gram))
    h = a.T @ u
    h.diagonal().add_(1)
    chol = torch.linalg.cholesky(h.flip((0, 1)))
    v = torch.linalg.solve_triangular(chol, u.T.flip(0), upper=False).T
    return (v / chol.diagonal()).flip(1).contiguous()


def size(k):
    return HEADER.size + 2*k*(k-1) + 8*(k-1)


def certify(lib, x, y):
    n, d = x.shape
    k = y.shape[1]
    if y.shape != (n, k) or not 1 <= k <= d or any(
            a.device.type != "cpu" or a.dtype != torch.float64 or not a.is_contiguous()
            for a in (x, y)):
        raise ValueError("incompatible trial")
    z, r = x.new_empty((d, k)), torch.empty_like(y)
    data = bytearray(size(k))
    stored = lib.certify(n, d, k, x.data_ptr(), y.data_ptr(), z.data_ptr(), r.data_ptr(),
                         ct.addressof(ct.c_char.from_buffer(data)))
    if not 1 <= stored <= k:
        raise ValueError("unsupported verifier input or arithmetic")
    HEADER.pack_into(data, 0, d, stored, BITS, size(stored))
    return bytes(memoryview(data)[:size(stored)])


def readout(lib, state, raw, weights):
    """weights is the exact resident widening of raw. Retry the entire bank on overflow."""
    d, k, bits, length = HEADER.unpack_from(state)
    m = len(raw)
    if (not 1 <= k <= d <= 1024 or not 1 <= m <= 1024 or bits != BITS or
            not length == len(state) == size(k) or raw.shape != (m, d) or
            weights.shape != (m, d) or weights.device.type != "cpu" or
            not weights.is_contiguous() or weights.dtype != torch.float64):
        raise ValueError("incompatible readout")
    codes = torch.zeros_like(weights, dtype=torch.int8)
    lengths = torch.empty(m, device="cpu", dtype=torch.int64)
    traffic = ct.c_int64()
    read = lib.readout(m, d, k, weights.data_ptr(), state, codes.data_ptr(),
                       lengths.data_ptr(), ct.byref(traffic))
    native = bool(read)
    if not native:
        rows, read = screen(state, raw)
        traffic.value += read
        codes.zero_()
        for i, row in enumerate(rows):
            lengths[i] = len(row)
            codes[i, :len(row)] = torch.tensor(row, dtype=torch.int8)
    return codes, lengths, read, traffic.value, native


def prefixes(codes, lengths):
    return [row[:n].tolist() for row, n in zip(codes, lengths.tolist(), strict=True)]


@torch.inference_mode()
def measure(lib, x, raw, k, repeats, expected):
    xx, ww = resident(x), resident(raw)
    n, d = x.shape
    if not 1 <= k <= d or raw.shape[1] != d:
        raise ValueError("incompatible cap or widths")
    samples = []
    for rep in range(repeats+1):
        start = perf_counter()
        w, lam, _ = prepare(xx, ww)
        common = perf_counter()
        y = propose(xx, k, lam)
        trial = perf_counter()
        state = certify(lib, xx, y)
        del y
        ready = perf_counter()
        partial, lengths, read, traffic, native = readout(lib, state, raw, ww)
        screened = perf_counter()
        full = restart(xx, w, lam, partial, lengths)
        end = perf_counter()
        if hashlib.sha256(full.numpy().tobytes()).hexdigest() != expected:
            raise AssertionError("bank differs from integer audit")
        rows = prefixes(partial, lengths)
        if prefixes(full, lengths) != rows:
            raise AssertionError("prefix differs from final bank")
        if not rep and screen(state, raw) != (rows, read):
            raise AssertionError("native screen differs from unbounded integer replay")
        cut = int(lengths.min())
        missing = int((lengths < d).sum())
        stored = HEADER.unpack_from(state)[1]
        radii = [Struct("<Q").unpack_from(state, size(j+1)-8)[0] for j in range(1, stored)]
        columns = dict(common=d, trial=2*d, verifier=3*d+k-1,
                       fallback=3*(d-cut)+cut if missing else 0)
        receipt = dict(packed_sha256=hashlib.sha256(state).hexdigest(), retained_bytes=len(state),
                       distinct_read_bytes=read, summary_operand_bytes=traffic, native=native,
                       k=k, stored=stored, bits=BITS, max_radius_ticks=max(radii, default=0),
                       fd16_cap_bytes=8*fd_slots(n, d),
                       prefix=lengths.tolist(), shortest=cut, fallback_width=d-cut, fallback_rows=missing,
                       fallback_codes=missing*(d-cut), codes_sha256=expected,
                       activation_columns_upper=columns, activation_operand_bytes_upper=8*n*sum(columns.values()),
                       verifier_matrix_bytes=8*k*(n+d), verifier_dot_terms=2*n*d*k)
        if rep:
            if receipt != first:
                raise AssertionError("unstable summary or decisions")
            samples.append(dict(common=1000*(common-start), trial=1000*(trial-common),
                                verify_pack=1000*(ready-trial), build=1000*(ready-start),
                                screen=1000*(screened-ready), fallback=1000*(end-screened),
                                total=1000*(end-start)))
        else:
            first = receipt
    return dict(**first, samples_ms=samples, median_ms={k: median(s[k] for s in samples) for k in samples[0]})


def self_test(lib):
    from exact_tc_c2_schur import ref_keys, ref_path
    rng = np.random.default_rng(217)
    checks = visits = native = 0
    for run in range(24):
        n, d = 1+run%6, 3+run%9
        k = d-(run % 2)
        x = rng.normal(size=(n, d)).astype(np.float32)
        raw = rng.normal(size=(4, d)).astype(np.float32)
        xx, ww = resident(x), resident(raw)
        cols = [list(map(F, col)) for col in x.T.tolist()]
        keys = ref_keys(cols, sum(a*a for col in cols for a in col)/(50*d))
        trial = propose(xx, k, prepare(xx, ww)[1])
        for y in (trial, trial*0.99, torch.zeros_like(trial)):
            state = certify(lib, xx, y)
            _, stored, _, _ = HEADER.unpack_from(state)
            for j in range(1, stored):
                *t, e = Struct(f"<{j}iQ").unpack_from(state, size(j))
                assert sum((a*(1 << BITS)+b)**2 for a, b in zip(keys[j], t, strict=True)) <= e*e
                checks += 1
            out, lengths, read, _, fast = readout(lib, state, raw, ww)
            native += fast
            history = []
            rows = prefixes(out, lengths)
            assert screen(state, raw, history) == (rows, read)
            refs = []
            for row in raw.tolist():
                peak = F(max(map(abs, row))) or F(1)
                refs.append(ref_path(keys, [3*F(a)/peak for a in row]))
            for row, (codes, _) in zip(rows, refs, strict=True):
                assert row == codes[:len(row)]
            for i, j, center, r2 in history:
                value = refs[i][1][j]
                assert isinstance(value, F) and (value-center)**2 <= r2
                visits += 1
    x = resident(np.eye(3, dtype=np.float32))
    raw = np.array([[.5, 1.5, 3], [-1.5, 0, 3], [0, 0, 0]], dtype=np.float32)
    ww = resident(raw)
    state = certify(lib, x, propose(x, 3, .02))
    out, lengths, _, _, fast = readout(lib, state, raw, ww)
    assert fast and prefixes(out, lengths) == [[0], [-2, 0, 3], [0, 0, 0]]
    assert len(certify(lib, x, torch.full_like(x, 20.))) == HEADER.size
    bad = x.clone()
    bad[0, 0] = 2.**-81
    try:
        certify(lib, x, bad)
    except ValueError:
        pass
    else:
        raise AssertionError("unsupported trial admitted")
    raw[0, 0] = 2.**-50
    out, lengths, read, _, fast = readout(lib, state, raw, resident(raw))
    assert not fast and screen(state, raw) == (prefixes(out, lengths), read)
    # Force large-gap clipping, exact ties, and a Python retry on the radius cap.
    raw = np.array([[.25, .375, 3], [-.25, .375, 3], [.5, 1.5, 3]], dtype=np.float32)
    for e in (0, 1 << 20, (1 << 20)+1):
        packet = HEADER.pack(3, 3, BITS, size(3)) + Struct("<iQiiQ").pack(
            -(1 << 31), e, (1 << 31)-1, -(1 << 31), 0)
        out, lengths, read, _, fast = readout(lib, packet, raw, resident(raw))
        assert fast == (e <= 1 << 20) and screen(packet, raw) == (prefixes(out, lengths), read)
    return dict(coefficient_bounds=checks, decision_bounds=visits, native_banks=native)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lib", type=Path, required=True)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--self-test", action="store_true")
    source.add_argument("--trace", type=Path, nargs="+")
    parser.add_argument("--audit", type=Path)
    parser.add_argument("--k", type=int, default=230)
    parser.add_argument("--repeats", type=int, default=3)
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
    pins = {r["source"]["sha256"]: r for r in map(json.loads, args.audit.read_text().splitlines())}
    files = ("tc_prefix.cpp", "replay_tc_c2_packed.py", "audit_tc_c2_directional.py",
             "replay_tc_c2_directional.py", "replay_tc_c2_sample_space.py", "replay_tc_c2.py",
             "replay_tc_c2_schur.py")
    deps = {name: sha256(Path(__file__).with_name(name)) for name in files}
    for path in args.trace:
        pin = pins[sha256(path)]
        if not pin["complete"] or not pin["source"]["pin_verified"] or pin["outputs"] != 16:
            raise ValueError("need complete pinned reference")
        with np.load(path, allow_pickle=False) as f:
            x, raw = f["activations"], f["weight"][:16]
        if x.shape != (pin["n"], pin["d"]) or raw.shape != (16, pin["d"]):
            raise ValueError("reference shape mismatch")
        result = measure(lib, x, raw, args.k, args.repeats, pin["codes_sha256"])
        print(json.dumps(dict(source=pin["source"], script_sha256=sha256(Path(__file__)),
                              dependencies_sha256=deps, library_sha256=sha256(args.lib),
                              audit_sha256=sha256(args.audit), torch=torch.__version__, numpy=np.__version__,
                              threads=torch.get_num_threads(), warmups=1, **result)), flush=True)


if __name__ == "__main__":
    main()
