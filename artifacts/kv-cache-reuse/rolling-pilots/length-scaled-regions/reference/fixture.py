"""Physical BF16 replay of the paid reference-row theorem. Python standard library."""

import argparse
from collections import Counter
from decimal import Context, Decimal, ROUND_CEILING, ROUND_FLOOR
from fractions import Fraction as F
from functools import lru_cache
import hashlib
import json
import math
import mmap
from pathlib import Path
import random
import struct
import tempfile


D = 128
ROW = 2 * D
UNITS = 1 << 133
SQUARE = UNITS * UNITS
FMT = struct.Struct("<128H")
HEADS = ((0, 1), (0, -1), (1, 1), (1, -1))
TARGETS = (1024, 4096, 16384, 65536)
DELTA = F(1, 20)
L = 8


def as_units(w):
    exponent = (w >> 7) & 255
    fraction = w & 127
    assert exponent != 255
    mag = ((128 + fraction) << (exponent - 1)) if exponent else fraction
    return -mag if w & 32768 else mag


def as_word(v):
    if v == 0:
        return 0
    u = abs(v)
    if u < 128:
        bits = u
    else:
        exponent = u.bit_length() - 7
        mantissa = u >> (exponent - 1)
        assert u == mantissa << (exponent - 1) and exponent < 255
        bits = (exponent << 7) | (mantissa - 128)
    return bits | (32768 if v < 0 else 0)


@lru_cache(None)
def decode(row):
    return tuple(as_units(word) for word in FMT.unpack(row))


def pack(fields):
    row = [0] * D
    for j, value in fields:
        row[j] = as_word(value * UNITS)
    return FMT.pack(*row)


def records():
    ref = pack(()), pack(((16, 1),))
    period = []
    for sign in (-1, 1):
        for b in (-1, 0, 1):
            for a in (-1, 0, 1):
                key = pack(((0, a), (1, b)))
                value = pack(((16, a),) if a else ((17, sign),))
                period.append((key, value))
    return ref, period


def publish(directory, m):
    ref, period = records()
    lows = [None] * D
    highs = [None] * D
    vmax2 = energy = 0
    previous = 0
    checkpoints = [1 + (1 << b) for b in range(16, m.bit_length())]
    with (directory / "K").open("wb") as kf, (directory / "V").open("wb") as vf:
        for n in checkpoints:
            for a in range(previous, n, 2048):
                arrivals = [ref if i == 0 else period[(i - 1) % len(period)]
                            for i in range(a, min(n, a + 2048))]
                kf.write(b"".join(row[0] for row in arrivals))
                vf.write(b"".join(row[1] for row in arrivals))
                # The query receives only the packed header. Count repeated
                # words inside this incoming batch to accelerate the sums.
                for (key, value), count in Counter(arrivals).items():
                    for j, x in enumerate(decode(key)):
                        lows[j] = x if lows[j] is None else min(x, lows[j])
                        highs[j] = x if highs[j] is None else max(x, highs[j])
                    norm2 = sum(x * x for x in decode(value))
                    vmax2 = max(vmax2, norm2)
                    energy += count * norm2
            kf.flush()
            vf.flush()
            wire = FMT.pack(*map(as_word, lows)) + FMT.pack(*map(as_word, highs))
            wire += struct.pack("<Q", n) + vmax2.to_bytes(96, "little") + energy.to_bytes(96, "little")
            with (directory / f"header-{n}").open("xb") as out:
                out.write(wire.ljust(768, b"\0"))
            previous = n
    return {"rows": m + 1, "append_K_B": (m + 1) * ROW,
            "append_V_B": (m + 1) * ROW, "headers_written_B": 768 * len(checkpoints),
            "committed_prefixes": checkpoints}


def sqrt_bound(x, up, b=80):
    assert x >= 0
    num = x.numerator << (2 * b)
    den = x.denominator
    s = math.isqrt(num // den)
    return F(s + int(up and s * s * den < num), 1 << b)


@lru_cache(None)
def weight_bounds(dot, bits):
    if not dot:
        return F(1), F(1)
    d = 15 + (bits * 32) // 100
    near = Context(prec=d)
    down = Context(prec=d, rounding=ROUND_FLOOR)
    up = Context(prec=d, rounding=ROUND_CEILING)
    r = near.sqrt(Decimal(D))
    rl, ru = near.next_minus(r), near.next_plus(r)
    dl = down.divide(Decimal(dot), ru if dot > 0 else rl)
    du = up.divide(Decimal(dot), rl if dot > 0 else ru)
    return F(near.next_minus(near.exp(dl))), F(near.next_plus(near.exp(du)))


class SharedBits:
    def __init__(self, generator):
        self.generator = generator
        self.size = self.prefix = 0

    def extend(self, bits):
        if self.size < bits:
            extra = bits - self.size
            self.prefix = (self.prefix << extra) | self.generator.getrandbits(extra)
            self.size = bits


@lru_cache(None)
def survival(p, power, b):
    unit = 1 << b
    r = 1 - p
    a = r.numerator * unit // r.denominator
    z = -(-r.numerator * unit // r.denominator)
    l = u = unit
    while power:
        if power & 1:
            l = l * a // unit
            u = min(unit, -(-u * z // unit))
        power >>= 1
        if power:
            a = a * a // unit
            z = min(unit, -(-z * z // unit))
    return l, u


def next_gap(remaining, p, rng):
    u = SharedBits(rng)
    precision = max(64, 4 * (1 + remaining).bit_length())

    def less(power):
        nonlocal precision
        while True:
            lower, upper = survival(p, power, precision)
            u.extend(precision)
            if u.prefix + 1 <= lower:
                return True
            if u.prefix >= upper:
                return False
            precision += 32

    low, high = 0, 1
    while high < remaining and less(high):
        low, high = high, min(remaining, 2 * high)
    if high == remaining and less(high):
        return remaining, u.size
    while high - low > 1:
        mid = (low + high) // 2
        if less(mid):
            low = mid
        else:
            high = mid
    return low, u.size


class Mark:
    def __init__(self, low, high, rng):
        self.low, self.width = low, high - low
        self.u = SharedBits(rng)

    def interval(self, bits):
        self.u.extend(bits)
        value = self.low + self.width * F(self.u.prefix, 1 << self.u.size)
        return value, value + self.width / (1 << self.u.size)

    def hit(self, dot, t, cap):
        bits = max(64, self.u.size)
        while True:
            low, high = self.interval(bits)
            a, b = weight_bounds(dot, bits)
            if high <= a * t / cap:
                return True
            if low >= b * t / cap:
                return False
            bits += 32


def new_rows(m, old, s, t, rng):
    p = (t - s) / (1 - s)
    start = seen = 0
    remaining = m - len(old)
    while start < remaining:
        gap, bits = next_gap(remaining - start, p, rng)
        start += gap
        if start >= remaining:
            yield None, bits
            return
        address = start + 1 + seen
        while seen < len(old) and old[seen] <= address:
            seen += 1
            address += 1
        assert address <= m
        yield address, bits
        start += 1


def power2(e):
    return F(1 << e) if e >= 0 else F(1, 1 << -e)


def rn32(value):
    if not value:
        return 0, F(0)
    v = abs(value)
    e = v.numerator.bit_length() - v.denominator.bit_length()
    if v < power2(e):
        e -= 1
    quantum = max(-149, e - 23)
    scaled = v / power2(quantum)
    q, r = divmod(scaled.numerator, scaled.denominator)
    q += int(2 * r > scaled.denominator or (2 * r == scaled.denominator and q & 1))
    if q < 1 << 23:
        bits = q
        assert quantum == -149
    else:
        if q == 1 << 24:
            e += 1
            q >>= 1
        e = max(-126, e)
        assert e <= 127
        bits = ((e + 127) << 23) | (q - (1 << 23))
    bits |= (1 << 31) if value < 0 else 0
    exact = F(struct.unpack("<f", struct.pack("<I", bits))[0])
    return bits, exact


def raw_row(mm, i):
    return mm[i * ROW:(i + 1) * ROW]


def active_dots(key):
    xy = decode(key)
    ds = [sgn * xy[ax] for ax, sgn in HEADS]
    assert all(x % UNITS == 0 for x in ds)
    return [x // UNITS for x in ds]


def value_pair(value):
    x = decode(value)
    assert not any(x[:16]) and not any(x[18:])
    assert x[16] % UNITS == 0 and x[17] % UNITS == 0
    return (x[16] // UNITS, x[17] // UNITS)


def read_header(wire, ref):
    lows = decode(wire[:ROW])
    highs = decode(wire[ROW:2 * ROW])
    n = struct.unpack_from("<Q", wire, 2 * ROW)[0]
    j = 2 * ROW + 8
    v2 = F(int.from_bytes(wire[j:j + 96], "little"), SQUARE)
    energy = F(int.from_bytes(wire[j + 96:j + 192], "little"), SQUARE)
    v = sqrt_bound(v2, True)
    bounds = []
    for (axis, sign), shift in zip(HEADS, ref):
        l, u = sorted((sign * lows[axis] // UNITS - shift,
                       sign * highs[axis] // UNITS - shift))
        lw = weight_bounds(l, 96)[0]
        uw = weight_bounds(u, 96)[1]
        a, b = F(math.floor(8 * lw), 8), F(math.ceil(8 * uw), 8)
        assert a > 0 and a <= lw <= uw <= b
        bounds.append((a, b))
    return n, v, energy, bounds


def assess(known, positions, vals, tau, a, b, n, energy, vmax):
    den = 1 + tau * len(positions)
    z = [F(known[l] + tau * sum(vals[i][l] for i in positions), den) for l in (0, 1)]
    words, actual = zip(*(rn32(x) for x in z))
    e = sqrt_bound(sum((x - y) ** 2 for x, y in zip(z, actual)), True)
    z_norm = sqrt_bound(sum(x * x for x in z), True)
    r = sqrt_bound(2 * tau * n * b * L, True) + F(2, 3) * tau * L
    ce = a * sqrt_bound(n * energy, False)
    rms = sqrt_bound(a * energy / (b * n), False)
    gamma = (vmax + z_norm) * r / ce
    ub = min(gamma + e / rms, F(3, 1000) + 2 * gamma)
    return ub, list(words), list(map(float, actual)), float(gamma), float(e)


def shadow(km, vm, n, opened, outputs):
    # Complete second traversal AFTER sparse issuance.
    observed = Counter()
    opens = Counter()
    for i in range(n):
        item = tuple(active_dots(raw_row(km, i))), value_pair(raw_row(vm, i))
        observed[item] += 1
        if i in opened:
            opens[item] += 1
    ratios = []
    missing = []
    for h, y in enumerate(outputs):
        weights = {x: math.exp(x[0][h] / math.sqrt(D)) for x in observed}
        d = math.fsum(weights[x] * k for x, k in observed.items())
        mean = [math.fsum(weights[x] * k * x[1][j] for x, k in observed.items()) / d
                for j in (0, 1)]
        rms = math.sqrt(math.fsum(weights[x] * k * sum(t*t for t in x[1])
                                  for x, k in observed.items()) / d)
        ratios.append(math.dist(mean, y) / rms)
        missing.append(1 - math.fsum(weights[x] * k for x, k in opens.items()) / d)
    return ratios, missing


def dense_completion(km, vm, n):
    counts = Counter()
    for i in range(n):
        dots = tuple(active_dots(raw_row(km, i)))
        value = value_pair(raw_row(vm, i))
        assert sum(x * x for x in value) == 1
        counts[(dots, value)] += 1
    info = []
    for h in range(len(HEADS)):
        dl = du = F(0)
        nl = [F(0), F(0)]
        nu = [F(0), F(0)]
        for (dots, value), count in counts.items():
            wl, wu = weight_bounds(dots[h], 160)
            dl += wl * count
            du += wu * count
            for j, x in enumerate(value):
                l, u = sorted((count * wl * x, count * wu * x))
                nl[j] += l
                nu[j] += u
        word = []
        e2 = F(0)
        for l, u in zip(nl, nu):
            lo = min(l / dl, l / du)
            hi = max(u / dl, u / du)
            bits, value = rn32((lo + hi) / 2)
            word.append(bits)
            e2 += max(abs(lo - value), abs(hi - value))**2
        e = sqrt_bound(e2, True)
        assert e <= DELTA
        info.append({"words_16_17": word, "original_RMS_bound": float(e)})
    return info


def run(directory, n_endpoint, seed, hard_cap=None):
    wire = (directory / f"header-{n_endpoint}").read_bytes()
    rng = random.Random(seed)
    with (directory / "K").open("rb") as kf, (directory / "V").open("rb") as vf, \
            mmap.mmap(kf.fileno(), 0, access=mmap.ACCESS_READ) as km, \
            mmap.mmap(vf.fileno(), 0, access=mmap.ACCESS_READ) as vm:
        ref = active_dots(raw_row(km, 0))
        known = value_pair(raw_row(vm, 0))
        n, vmax, energy, bounds = read_header(wire, ref)
        assert n == n_endpoint
        m = n - 1
        assert m & (m - 1) == 0 and TARGETS[-1] <= m
        assert all(a == F(7, 8) and b == F(9, 8) for a, b in bounds)
        assert sum(F(L**i, math.factorial(i)) for i in range(20)) > 4 * len(HEADS) * len(TARGETS) / DELTA
        assert vmax == 1 and energy == n
        cap = hard_cap if hard_cap is not None else max(4 * TARGETS[-1], 8 * (n + 1).bit_length())
        docs = []
        pool_dots, vals, marks = {}, {}, {}
        stages = []
        done, outputs = {}, {}
        gap_bits = calls = 0
        last_t = F(0)
        for j, target in enumerate(TARGETS):
            t = F(target, m)
            old = sorted(marks)
            for row, bits in new_rows(m, old, last_t, t, rng):
                calls += 1
                gap_bits += bits
                if row is None:
                    break
                if len(marks) == cap:
                    dense = dense_completion(km, vm, n)
                    return dict(fallback="candidate cap", cap=cap,
                                sparse_K_B=len(wire) + (1 + len(pool_dots)) * ROW,
                                sparse_V_B=(1 + len(vals)) * ROW,
                                dense_K_B=n * ROW, dense_V_B=n * ROW,
                                dense_emitted=dense, reread_included=True)
                assert row not in marks
                pool_dots[row] = [a - b for a, b in zip(active_dots(raw_row(km, row)), ref)]
                marks[row] = Mark(last_t, t, rng)
            last_t = t
            stage = {"level": j, "t": str(t), "rows": len(marks), "heads": []}
            for h, (a, b) in enumerate(bounds):
                if h in done:
                    continue
                hits = [i for i in sorted(marks) if marks[i].hit(pool_dots[i][h], t, b)]
                for i in hits:
                    if i not in vals:
                        vals[i] = value_pair(raw_row(vm, i))
                ub, words, y, gamma, e = assess(known, hits, vals, b / t, a, b, n, energy, vmax)
                stage["heads"].append({"h": h, "hits": len(hits), "bound_upper": float(ub),
                                       "rational_ratio_bound": gamma, "rounding_radius": e,
                                       "hit_sha256": hashlib.sha256(b"".join(struct.pack("<Q", i) for i in hits)).hexdigest()})
                docs.append((h, t, b, j, set(hits), set(marks)))
                if ub <= DELTA:
                    done[h] = {"level": j, "words_16_17": words, "certificate": float(ub)}
                    outputs[h] = y
            stages.append(stage)
            if len(done) == len(HEADS):
                break
        assert len(done) == len(HEADS)
        # Same observed mark prefixes, evaluated again from paid dots at
        # higher precision; absent rows have U>t by construction.
        for h, t, b, j, hits, eligible in docs:
            seen = set()
            for i in eligible:
                low, high = marks[i].interval(144)
                wl, wu = weight_bounds(pool_dots[i][h], 175)
                assert high <= wl * t / b or low >= wu * t / b
                if high <= wl * t / b:
                    seen.add(i)
            assert seen == hits
        errors, missing = shadow(km, vm, n, set(pool_dots) | {0}, [outputs[h] for h in range(4)])
        assert all(errors[h] <= done[h]["certificate"] for h in done)
        return dict(n=n, seed=seed, cap=cap, stages=stages, stop=done,
                    paid_K_B=len(wire) + (1 + len(pool_dots)) * ROW,
                    paid_V_B=(1 + len(vals)) * ROW, header_B=len(wire), dense_K_B=n * ROW,
                    dense_V_B=n * ROW, gap_bits=gap_bits, gap_calls=calls,
                    opened_K_rows=1 + len(pool_dots), opened_V_rows=1 + len(vals),
                    dense_observer_RMS=errors, ordinary_mass_on_unopened_K=missing,
                    fallback=None)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    p.add_argument("--log-pool", type=int, default=18)
    p.add_argument("--seed", type=int, default=372911)
    args = p.parse_args()
    assert __debug__
    with tempfile.TemporaryDirectory() as tmp:
        base = Path(tmp)
        writer = publish(base, 1 << args.log_pool)
        results = [run(base, n, args.seed + i) for i, n in enumerate(writer["committed_prefixes"])]
        regression = run(base, writer["committed_prefixes"][0], args.seed, 11)
    assert rn32(F(1, 1 << 150))[0] == 0
    assert rn32(F(3, 1 << 150))[0] == 2
    receipt = {"source_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
               "writer": writer, "queries": results, "forced_cap": regression,
               "sharp_subnormal": {"n": 1 << 17, "one_nonzero_BF16_word": 1,
                                   "dense_mean": "2^-150", "emitted_FP32_word": 0,
                                   "squared_RMS_relative_error": "2^-17"}}
    args.output.write_text(json.dumps(receipt, indent=2) + "\n")
    for result in results:
        print(json.dumps({k: result[k] for k in ("n", "opened_K_rows", "opened_V_rows", "paid_K_B",
                                                 "paid_V_B", "ordinary_mass_on_unopened_K", "stop")}))


if __name__ == "__main__":
    main()
