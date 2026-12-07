"""Read actual encoded K/V records and certify the returned weighted-RMS error.

Arguments are the capture directory, its JSON manifest, the all-code comparator
receipt and a new .json.gz output. The receipt is used after each decision to
check byte counts and the numerical result. The sparse mixed-precision reader
uses this same row-interleaved payload geometry when pricing its line gathers.
"""

import argparse
import gzip
import hashlib
import json
from pathlib import Path
import struct
import numpy as np
import greedy_baselines as b
import check_mass_formats as codec
import kv_cert_intervals as ci
from retained_rms import root_lower
from replay_kv_decoder_certificates import rounded_residual


WIDTHS = (4, 6, 8, 16)


def pad(data):
    return data + b"\0" * (-len(data) % 128)


def cast_bf16(x):
    return (np.asarray(x, dtype="<f4").view("<u4") >> 16).astype("<u2")


def starts(widths):
    fees = 16 * widths.astype(np.int64) + 4 * (widths < 16)
    return 32 + np.cumsum(fees) - fees, int(32 + fees.sum())


class WireCache:
    """Independent 128-row value records and the published lossless key format."""

    def __init__(self, kwords, vwords, pool):
        self.pool = pool
        self.tail_k = kwords[pool:]
        self.tail_v = vwords[pool:]
        self.keys = codec.DeflateCache()
        for i in range(0, pool, 379):
            self.keys.append(kwords[i : min(i + 379, pool)])
        self.values = bytearray()
        offsets = [0]
        for i in range(0, pool, 128):
            raw = b.li.decode(vwords[i : i + 128])
            bits, _ = b.encode(raw, b.CODE_BUDGET)
            tags = np.searchsorted(WIDTHS, bits).astype("u1").reshape(32, 4)
            at, used = starts(bits)
            record = np.zeros(b.align(used), dtype="u1")
            record[:32] = (
                tags[:, 0] | (tags[:, 1] << 2) | (tags[:, 2] << 4) | (tags[:, 3] << 6)
            )
            for width in WIDTHS:
                ids = np.flatnonzero(bits == width)
                if not len(ids):
                    continue
                off = at[ids, None]
                if width == 16:
                    data = vwords[i : i + 128][ids].astype("<u2").view("u1")
                else:
                    vv = raw[ids]
                    codes, scales = b.quantize(vv, np.abs(vv).max(1), width)
                    record[off + np.arange(4)] = (
                        scales.astype("<f4").view("u1").reshape(-1, 4)
                    )
                    off = off + 4
                    data = b.pack(codes, width)
                record[off + np.arange(16 * width)] = data
            self.values.extend(record.tobytes())
            offsets.append(len(self.values))
            assert b.coded_bytes(bits) == len(record) + 128
        self.directory = pad(
            struct.pack("<8sQQQ", b"KVVAL001", pool, 128, 1)
            + np.asarray(offsets, dtype="<u8").tobytes()
        )

    def begin(self):
        self.reader = codec.DeflateReader(self.keys)
        magic, pool, width, version = struct.unpack_from("<8sQQQ", self.directory)
        assert (magic, pool, width, version) == (b"KVVAL001", self.pool, 128, 1)
        self.offsets = np.frombuffer(
            self.directory, dtype="<u8", offset=32, count=pool // 128 + 1
        )
        self.ktail_read = 0
        self.vread = len(self.directory)
        self.kmetadata_extra = 0

    def traffic(self):
        r = self.reader
        return (
            r.fixed
            + r.raw
            + r.prefix
            + r.suffix
            + self.ktail_read
            + self.kmetadata_extra,
            self.vread,
        )

    def charge_retry_directories(self):
        # Charge cold directories on both new key passes and the new value pass.
        self.kmetadata_extra += 2 * self.reader.fixed
        self.vread += len(self.directory)

    def key(self, i, j):
        if i >= self.pool:
            data = self.tail_k[i - self.pool : j - self.pool]
            self.ktail_read += data.nbytes
            return b.li.decode(data)
        index = i // 128
        high, width = self.reader.peek(index)
        return b.li.decode(self.reader.reveal(index, high, width, codec.packed.REGIONS))

    def value(self, i, j):
        if i >= self.pool:
            data = self.tail_v[i - self.pool : j - self.pool]
            self.vread += data.nbytes
            return b.li.decode(data)
        start, end = map(int, self.offsets[i // 128 : i // 128 + 2])
        self.vread += end - start
        record = np.frombuffer(self.values, dtype="u1", count=end - start, offset=start)
        head = record[:32]
        tags = ((head[:, None] >> np.arange(0, 8, 2, dtype="u1")) & 3).ravel()
        at, used = starts(np.array(WIDTHS)[tags])
        out = np.empty((128, 128))
        for tag, width in enumerate(WIDTHS):
            ids = np.flatnonzero(tags == tag)
            count = len(ids)
            if not count:
                continue
            off = at[ids, None]
            if width == 16:
                out[ids] = b.li.decode(record[off + np.arange(256)].view("<u2"))
            else:
                scales = record[off + np.arange(4)].view("<f4").ravel()
                payload = record[off + 4 + np.arange(16 * width)]
                codes = b.unpack(payload, width)
                out[ids] = codes.astype(float) * scales.astype(float)[:, None]
        assert not np.any(record[used:])
        return out


def lsum(a, b):
    return np.maximum(0.0, ci.down(a + b))


def usum(a, b):
    return ci.up(a + b)


def uprod(a, b):
    return ci.up(a * b)


def reference_shifted_weight(q, kt, maximum):
    raw = next(ci.iter_bf16_dots(q, kt))[1]
    lo, hi = ci.shifted_dot_bounds(raw, maximum, q.shape[1])
    return ci.exp_bounds(lo, hi)


def decision(q, cache, n, eta):
    """Enclose the coded attention, then transfer its error to original values.

    The tail defines the initial score shift and is retained while scoring.
    Every subsequent tile contributes a denominator/energy lower bound, an
    upper numerator error and an ordinary point numerator and denominator.
    The exact-integer retry first finds true maxima from the paid BF16 keys.
    An upper bound on nonzero signal mass also certifies a zero candidate.
    """
    D = q.shape[1]
    H = len(q)
    pool = cache.pool

    def blocks():
        yield pool, n
        for i in range(0, pool, 128):
            yield i, i + 128

    assert n - pool <= 256
    cache.begin()

    def emit(full_retry=False):
        maximum = None
        shift = None
        if full_retry:
            for i, j in blocks():
                if i == j:
                    continue
                raw = next(ci.iter_bf16_dots(q, cache.key(i, j)))[1]
                local = raw.max(1)
                maximum = local if maximum is None else np.maximum(maximum, local)
        z = np.zeros(H)
        zl = np.zeros(H)
        zh = np.zeros(H)
        ql = np.zeros(H)
        we = np.zeros(H)
        signal = np.zeros(H)
        num = np.zeros((H, D))
        vcap = 0.0
        for i, j in blocks():
            if i == j:
                continue
            kt, vt = cache.key(i, j), cache.value(i, j)
            if full_retry:
                w, hi = reference_shifted_weight(q, kt, maximum)
            else:
                low_s, high_s = ci.scores(q, kt)
                if shift is None:
                    shift = high_s.max(1, keepdims=True)
                w, hi = ci.exp_bounds(ci.down(low_s - shift), ci.up(high_s - shift))
            if not np.all(np.isfinite(hi)):
                raise ArithmeticError("nonfinite weight")
            vl, vh = ci.norm_bounds(vt)
            vcap = max(vcap, vh.max())
            z += w.sum(1)
            num += w @ vt
            zl = lsum(zl, ci.positive_sum_bounds(w)[0])
            zh = usum(zh, ci.positive_sum_bounds(hi)[1])
            we = usum(we, ci.positive_sum_bounds(np.maximum(0.0, ci.up(hi - w)))[1])
            ql = lsum(
                ql,
                ci.positive_sum_bounds(
                    np.maximum(0.0, ci.down(w * np.maximum(0.0, ci.down(vl * vl))))
                )[0],
            )
            nonempty = (vt != 0).any(1)
            signal = (
                usum(signal, ci.positive_sum_bounds(hi[:, nonempty])[1])
                if nonempty.any()
                else signal
            )
        if vcap == 0.0:
            return np.zeros((H, D)), np.zeros(H)
        root = np.maximum(0.0, ci.down(root_lower(zl) * root_lower(ql)))
        if np.any(zl <= 0.0):
            raise ArithmeticError("vanishing denominator")
        rr = usum(
            uprod(ci._slack(4 * n + 2048), uprod(zh, vcap)),
            uprod(2.0**-620, max(1.0, vcap)),
        )
        out = num / z[:, None]
        ze = np.maximum(ci.up(z - zl), ci.up(zh - z))
        err = usum(
            usum(uprod(we, vcap), rr),
            usum(rounded_residual(num, z, out), uprod(ze, ci.norm_bounds(out)[1])),
        )
        p = np.full(H, np.inf)
        np.divide(err, root, where=root > 0.0, out=p)
        p = ci.up(p)
        bad = (p > 0.00475) | ~np.isfinite(p)
        if bad.any():
            mass = np.minimum(1.0, ci.up(signal / zl))
            small = (mass > 0.0) & (mass < np.finfo(float).tiny)
            alt = ci.sqrt_upper(np.where(small, np.ldexp(mass, 1022), mass))
            alt = np.where(small, ci.up(np.ldexp(alt, -511)), alt)
            replace = bad & (alt < p)
            out[replace] = 0.0
            p[replace] = alt[replace]
        bound = usum(uprod(ci.up(1.0 + eta), p), eta)
        if not np.all(np.isfinite(bound) & (bound <= b.TOL)):
            raise ArithmeticError("excess pressure")
        return out, bound

    with np.errstate(all="ignore"):
        try:
            out, bound = emit()
            return out, bound, False, (0, 0)
        except (ArithmeticError, ValueError):
            before = cache.traffic()
            cache.charge_retry_directories()
            out, bound = emit(full_retry=True)
            return (
                out,
                bound,
                True,
                tuple(x - y for x, y in zip(cache.traffic(), before)),
            )


def sha(p):
    with open(p, "rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def main():
    ap = argparse.ArgumentParser()
    for arg in ("capture", "manifest", "baseline", "output"):
        ap.add_argument(arg, type=Path)
    args = ap.parse_args()
    orig = b.read_json_gzip(args.baseline)["rows"]
    rows = {(r["prompt"], r["group"], r["layer"], r["position"]): r for r in orig}
    man = json.loads(args.manifest.read_bytes())
    results = []
    for prompt in man["prompts"]:
        positions = prompt["query_positions"]
        pool = max(0, (positions[0] + 1 - 64) // 128) * 128
        for fn, digest in prompt["layer_file_sha256"].items():
            path = args.capture / prompt["id"] / fn
            assert sha(path) == digest
            with np.load(path, allow_pickle=False) as dat:
                kk, vv, qq = [dat[a] for a in ("k", "v", "q")]
            layer = int(fn[6:8])
            for group in range(2):
                key = b.li.decode(kk[:, group])
                raw = b.li.decode(vv[:, group])
                qs = b.li.decode(qq[:, group * 6 : group * 6 + 6])
                cache = WireCache(kk[:, group], vv[:, group], pool)
                # Append metadata, all payload modes and complete exact keys round-trip before replay.
                cache.begin()
                for i in range(0, pool, 128):
                    _, recon = b.encode(raw[i : i + 128], b.CODE_BUDGET)
                    assert np.array_equal(cache.value(i, i + 128), recon)
                    assert np.array_equal(cache.key(i, i + 128), key[i : i + 128])
                for j in man["primary_offsets"]:
                    pos = positions[j]
                    n = pos + 1
                    ref = rows[prompt["id"], group, layer, pos]
                    owner, p, y, extra = decision(qs[j], cache, n, b.CODE_BUDGET)
                    key_traffic, value_traffic = cache.traffic()
                    assert not y and (key_traffic, value_traffic) == (
                        ref["packed_exact_key"],
                        ref["value_code"],
                    )
                    w = qs[j] @ key[:n].T / np.sqrt(128)
                    w = np.exp(w - w.max(1)[:, None])
                    w /= w.sum(1)[:, None]
                    real = w @ raw[:n]
                    rms = np.sqrt(w @ np.einsum("nd,nd->n", raw[:n], raw[:n]))
                    observed = np.linalg.norm(real - owner, axis=1) / rms
                    assert np.all(observed <= p)
                    assert abs(max(observed) - ref["code_observed_error"]) < 1.0e-9
                    results.append(
                        {
                            "prompt": prompt["id"],
                            "layer": layer,
                            "group": group,
                            "offset": j,
                            "retry": y,
                            "pressure": max(p),
                            "observed": max(observed),
                            "key_bytes": key_traffic,
                            "value_bytes": value_traffic,
                            "retry_extra": list(extra),
                        }
                    )
    n = 129
    q = np.zeros((6, 128))
    q[:, 0] = 2.0**60
    q[:, 1] = 1.0
    k = np.zeros((n, 128))
    k[:, 0] = 2.0**60
    k[0, 1] = 128.0
    v = np.zeros_like(k)
    v[0, 0] = 1.0
    cache = WireCache(cast_bf16(k), cast_bf16(v), 128)
    out, pr, retry, extra = decision(q, cache, 129, b.CODE_BUDGET)
    a = np.exp(np.sqrt(128))
    dense = a / (128 + a)
    assert retry and max(pr) < 0.05 and abs(out[0, 0] - dense) < 1.0e-5
    rec = {
        "sha256": {
            "source": sha(__file__),
            "baseline": sha(args.baseline),
            "manifest": sha(args.manifest),
        },
        "boundary": {
            "true": dense,
            "emitted": out[0, 0],
            "bound": pr[0],
            "retry": retry,
            "retry_extra": list(extra),
            "total_read": list(cache.traffic()),
        },
        "rows": results,
    }
    args.output.write_bytes(
        gzip.compress(json.dumps(rec, separators=(",", ":")).encode() + b"\n", mtime=0)
    )


if __name__ == "__main__":
    main()
