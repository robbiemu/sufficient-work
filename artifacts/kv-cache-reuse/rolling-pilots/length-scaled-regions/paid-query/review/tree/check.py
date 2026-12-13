"""Independent checks of published bytes, range sums, query receipts and FP32 words.

Run from the repository root with the paid-query directory on PYTHONPATH.
Fixtures use at most two varying coordinates in nonleaf arrangements.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations
from math import comb, isqrt
from pathlib import Path
import json
import struct
from unittest.mock import patch

import numpy as np

import range_tree
import native_tree

LINE = 128
H = 2**263
N = 128


def blank(n):
    return np.zeros((n, N), dtype="<u2")


def units(word):
    # Every finite BF16 number is represented exactly as a Python float.
    x, = struct.unpack("<f", b"\0\0" + int(word).to_bytes(2, "little"))
    a, b = x.as_integer_ratio()
    assert (a << 133) % b == 0
    return (a << 133) // b


def vector(row):
    return tuple(map(units, row))


def dot(x, y):
    return sum(u*v for u, v in zip(x, y, strict=True))


def sum_rows(V, ids):
    result = [0]*N
    for i in ids:
        for j, x in enumerate(V[i]):
            result[j] += x
    return tuple(result)


def parse(data):
    """Read the posted wire independently, including padding and tag checks."""
    pos = 0

    def take():
        nonlocal pos
        start = pos
        while data[pos] >= 128:
            pos += 1
        pos += 1
        digits = data[start:pos]
        assert len(digits) == 1 or digits[-1]
        tag = 0
        for b in reversed(digits):
            tag = tag*128 + b % 128
        if tag % 2:
            return tuple(take() for _ in range(tag//2))
        assert tag != 2  # no negative zero
        return tag//4 if tag % 4 == 0 else -(tag//4)

    value = take()
    assert len(data) % LINE == 0 and data[pos:] == bytes((-pos) % LINE)
    return value


def layout(w, K, V, stats):
    """Reconstruct all row memberships from the original words and packed records."""
    n, roots = parse(w.directory)
    assert n == len(w.raw) == len(K) == len(V)
    sizes = [2**i for i in reversed(range(n.bit_length())) if (n >> i) & 1]
    assert [m for _, m, _ in roots] == sizes
    assert set(w.blocks) == {a for a, _, _ in roots}
    expected = 0
    for block, size, root in roots:
        assert block == expected
        expected += size
        arena = w.blocks[block]
        lines = set()

        def visit(addr, ids):
            off, length = addr
            assert ids and off >= 0 and length > 0
            span = set(range(off, off+length))
            assert not lines.intersection(span)
            lines.update(span)
            node = parse(arena[off*LINE:(off+length)*LINE])
            first = K[ids[0]]
            active = tuple(j for j in range(N) if any(K[i][j] != first[j] for i in ids))
            if node[0] == 0:
                assert node == (0, ids)
                stats["posting_lists"] += 1
                return
            if node[0] == 1:
                assert not active and node == (1, first, len(ids), sum_rows(V, ids))
                stats["aggregates"] += 1
                return
            kind, common, axes, bounds, sample, vertices, children = node
            assert kind == 2 and 1 <= len(axes) <= 2 and axes == active
            assert common == tuple(0 if j in active else x for j, x in enumerate(first))
            keys = {i: tuple(K[i][j] for j in axes) for i in ids}
            assert bounds == tuple((min(c), max(c)) for c in zip(*keys.values()))
            assert set(sample) <= set(keys.values())
            pts = [tuple(Fraction(a, b) for a, b in z) for z in vertices]
            assert len(pts) == len(set(pts))
            assert all(len(z) == len(axes)+1 and max(map(abs, z)) <= 1 for z in pts)
            signatures = {}
            for k in set(keys.values()):
                diff = [dot(k, z[:-1])-z[-1] for z in pts]
                signatures[k] = tuple((x > 0)-(x < 0) for x in diff)
            hist = Counter(keys.values())
            for x, y in combinations(range(len(pts)), 2):
                sep = {k for k, s in signatures.items() if s[x]*s[y] == -1}
                if sep.isdisjoint(sample):
                    limit = 2*comb(len(axes)+2, 2)
                    assert limit*sum(hist[k] for k in sep) <= len(ids)
            groups = defaultdict(list)
            for i in ids:
                groups[signatures[keys[i]]].append(i)
            expected_parts = []
            for sign, group in sorted(groups.items()):
                if len(group) > (len(ids)+1)//2:
                    half = len(group)//2
                    expected_parts.extend([(sign, group[:half]), (sign, group[half:])])
                    stats["split_classes"] += 1
                else:
                    expected_parts.append((sign, group))
            for (sign, part), (sig, count, value, child) in zip(expected_parts, children, strict=True):
                assert sign == sig and count == len(part) and value == sum_rows(V, part)
                visit(child, tuple(part))
            stats["arrangements"] += 1

        visit(root, tuple(range(block, block+size)))
        assert lines == set(range(len(arena)//LINE))
    assert expected == n
    assert w.size() == dict(index_B=len(w.directory)+sum(map(len, w.blocks.values())),
                            native_B=512*n)


def no_random(width):
    raise AssertionError(f"unexpected large random construction ({width} bits)")


class Writer(range_tree.Writer):
    def __init__(self):
        super().__init__(bits=no_random)
        self.rebuilt = []

    def build(self, start, size):
        result = super().build(start, size)
        self.rebuilt.append((start, size, len(self.blocks[start])))
        return result


class Meter:
    """Observe actual fetches separately from requested node and row visits."""
    def __init__(self, w):
        r = self.reader = w.reader()
        self.index, self.native = set(), set()
        self.directory = self.unstaged = len(w.directory)
        self.visits = 0
        get, row = r.get, r.row
        index, native, raw = self.index, self.native, r.raw

        class Arena:
            def __init__(self, start, data):
                self.start, self.data = start, data

            def __getitem__(self, s):
                assert s.step is None and 0 <= s.start < s.stop <= len(self.data)
                assert s.start % LINE == s.stop % LINE == 0
                for off in range(s.start, s.stop, LINE):
                    key = self.start, off
                    assert key not in index
                    index.add(key)
                return self.data[s]

        class Raw:
            def __getitem__(self, i):
                assert 0 <= i < r.n and i not in native
                data = raw[i]
                assert len(data) == 512
                native.add(i)
                return data

        def node_visit(block, address):
            self.unstaged += LINE*address[1]
            self.visits += 1
            return get(block, address)

        def row_visit(i):
            self.unstaged += 512
            return row(i)

        r.blocks = {a: Arena(a, b) for a, b in r.blocks.items()}
        r.raw, r.get, r.row = Raw(), node_visit, row_visit

    def check(self):
        got = self.reader.cost()
        assert got["directory_B"] == self.directory
        assert got["index_B"] == LINE*len(self.index)
        assert got["native_B"] == 512*len(self.native)
        assert got["paid_B"] == self.directory+LINE*len(self.index)+512*len(self.native)
        assert got["visits"] == self.visits and got["unstaged_B"] == self.unstaged
        assert got["query_bits"] == 0
        return got


def rank(x, d):
    """Independent nearest-even conversion of x/d in units of 2^-133."""
    if not x:
        return 0
    a = abs(x) << 16  # in units of the smallest positive FP32
    e = a.bit_length()-d.bit_length()
    if e > 0 and a < (d << e):
        e -= 1
    shift = max(0, e-23)
    denom = d << shift
    mantissa, rest = divmod(a, denom)
    if 2*rest > denom or (2*rest == denom and mantissa % 2):
        mantissa += 1
    mag = (shift << 23) + mantissa
    return mag + (2**31 if x < 0 and mag else 0)


GRID = 1 << 192
checks = Counter()


def weight(deficit):
    """Enclose exp(-x) on the fixture range by (1-x/m)^m and (1+x/m)^(-m)."""
    m = 1 << 80
    root = isqrt(128*GRID*GRID)
    # x/m lies between a/c and a/b. Scale both bounds outward.
    a = deficit*GRID
    b = ((1 << 266)*m)*root
    c = ((1 << 266)*m)*(root+1)
    lo = ((b-a)*GRID)//b
    hi = (c*GRID+c+a-1)//(c+a)
    assert 0 < lo <= hi <= GRID
    for _ in range(80):
        lo = lo*lo//GRID
        hi = (hi*hi+GRID-1)//GRID
    assert lo > 0
    return lo, hi


def rms(deficits, values, result):
    """Verify the actual FP32 vector by interval sums in native units."""
    scores = list(map(weight, deficits))
    mass = sum(a for a, _ in scores)
    energy = 0
    lower, upper = [0]*N, [0]*N
    x = []
    for word in result:
        a, b = float(word).as_integer_ratio()
        assert (a << 149) % b == 0
        x.append((a << 149)//b)
    for (a, b), v in zip(scores, values, strict=True):
        energy += a*dot(v, v)
        for j in range(N):
            d = (v[j] << 16)-x[j]
            lower[j] += min(a*d, b*d)
            upper[j] += max(a*d, b*d)
    err = sum(max(y*y, z*z) for y, z in zip(lower, upper))
    assert 1000**2*err <= 36**2*mass*energy*2**32
    if energy:
        scaled = isqrt((10**16*err)//(mass*energy*2**32))+1
        checks["max_rms_e8"] = max(checks["max_rms_e8"], scaled)


def queries(w, keys, vals, heads, *, cursor=False):
    K, V = list(map(vector, keys)), list(map(vector, vals))
    n = len(K)
    meter = Meter(w)
    r = meter.reader
    # Test the public call. Collect all the actual cumulative replies.
    direct = []

    def trace(run):
        def ge(q, t):
            c, v = run(q, t)
            direct.append((q, t, c, v))
            return c, v
        return ge

    if cursor:
        original_head = native_tree.head

        def head(length, q, run):
            return original_head(length, q, trace(run))

        with patch.object(native_tree, "head", head):
            x, records = native_tree.staged_raw(r, heads)
        out = list(zip(x, records, strict=True))
    else:
        r.ge = trace(r.ge)
        out = r.query(heads)
    charged = meter.check()
    assert len(direct) == charged["ranges"]
    replies = iter(direct)
    movement = 0
    for q, (output, rec) in zip(map(vector, heads), out, strict=True):
        scores = [dot(q, k) for k in K]
        A = max(scores)
        assert int(rec["maximum"]) == A
        p = n.bit_length()+24
        deficits = [A-s for s in scores]
        bins = defaultdict(list)
        for i, d in enumerate(deficits):
            if d < H*96*p:
                bins[d//H].append(i)
        assert rec["precision"] == p
        assert rec["tail"] == n-sum(map(len, bins.values()))
        count = 96*p if rec["tail"] else max(bins)+1
        assert rec["calls"] == 530+count
        memo = {}
        previous_count = 0
        for j in range(rec["calls"]):
            got_q, t, c, v = next(replies)
            movement += abs(c-previous_count)
            previous_count = c
            assert q == got_q
            if j >= 530:
                assert t == A-(j-529)*H+1
            ids = tuple(i for i, score in enumerate(scores) if score >= t)
            if ids not in memo:
                memo[ids] = sum_rows(V, ids)
            assert c == len(ids) and v == memo[ids]
        numer = [0]*N
        denom = 0
        for j, (t, m, coeff) in zip(sorted(bins), rec["bins"], strict=True):
            assert t == j and m == len(bins[j])
            lo, hi = weight((j+1)*H)
            assert 0 <= coeff*GRID <= lo << p <= hi << p <= (coeff+2)*GRID
            denom += m*coeff
            for i in bins[j]:
                for k, val in enumerate(V[i]):
                    numer[k] += coeff*val
        assert int(rec["weighted_count"], 16) == denom > 0
        assert output.view("<u4").tolist() == [rank(x, denom) for x in numer]
        rms(deficits, V, output)
    assert next(replies, None) is None
    if cursor:
        assert movement == charged["cursor_rows"]
    checks.update(heads=len(out), replies=len(direct))
    return charged, out


def snapshot():
    keys, vals, q = blank(4), blank(4), blank(1)
    keys[:, 0] = [0, 0x3f80, 0x4280, 0x4280]
    vals[:, 0] = [0, 0, 0x3f80, 0x3f80]
    q[0, 0] = 0x3f80
    w = Writer()
    w.extend(keys[:2], vals[:2])
    saved = w.reader()
    w.extend(keys[2:], vals[2:])
    old = saved.query(q)[0][0]
    assert not old.view("<u4").any()
    _, current = queries(w, keys, vals, q)
    print("Saved and current", float(old[0]), float(current[0][0][0]))


def original_values(n):
    # Include opposite extremes, cancellation and signed zeros.
    v = blank(n)
    base = [0, 1, 0x8001, 0x8000, 0x7f7f, 0xff7f, 0x3f80, 0xbf80]
    v[:] = np.resize(base, N)
    for i in range(n):
        v[i] = np.roll(v[i], i)
        v[i, -1] = i+1
    return v


def ranges(keys, cols, stops):
    vals = original_values(len(keys))
    K, V = list(map(vector, keys)), list(map(vector, vals))
    w = Writer()
    stats = Counter()
    calls = mixed = start = writes = 0
    reads = 0
    for n in stops:
        reads += len(w.directory)
        w.extend(keys[start:n], vals[start:n])
        writes += len(w.directory)
        start = n
        assert w.raw == [k.tobytes()+v.tobytes() for k, v in zip(keys[:n], vals[:n])]
        layout(w, K[:n], V[:n], stats)
        meter = Meter(w)
        r = meter.reader
        for a, b in cols:
            x = blank(1)
            x[0, (7, 39, 34)] = (a, b, 0x3f80)
            q = vector(x[0])
            scores = [dot(q, k) for k in K[:n]]
            tests = {t+d for t in scores for d in (-1, 0, 1)} | {0, 1 << 530, -(1 << 530)}
            for t in sorted(tests):
                ids = [i for i, s in enumerate(scores) if s >= t]
                assert r.ge(q, t) == (len(ids), sum_rows(V, ids))
        got = meter.check()
        calls += got["ranges"]
        mixed += got["mixed"]
    assert w.bill["directory_write_B"] == writes+LINE and w.bill["directory_read_B"] == reads
    assert w.bill["native_write_B"] == 512*len(keys)
    assert w.bill["native_read_B"] == 512*sum(m for _, m, _ in w.rebuilt)
    assert w.bill["index_write_B"] == sum(b for _, _, b in w.rebuilt)
    assert w.bill["writer_bits"] == 0
    assert mixed > 0
    checks.update(thresholds=calls)
    print("Publication checks", stops, calls, "ranges", mixed, "mixed visits", dict(stats))
    return w, stats


def recursive():
    keys = blank(128)
    keys[:, 34] = 0x7f7f
    keys[97:106, 7] = np.arange(4, 13)
    keys[106:, 7] = 20
    keys[97:, 39] = 2
    keys[::2, 118] = 0x8000
    # Shuffle the input chronology while preserving the sorted quantile trials.
    keys = keys[(np.arange(128)*37) % 128]
    cols = [(1, 0x8001), (0, 0), (0x8001, 2), (0x7f7f, 0xff7f)]
    w, stats = ranges(keys, cols, [128])
    assert stats["split_classes"] and stats["arrangements"] == 2
    m = Meter(w)
    q = blank(1)
    q[0, (7, 39, 34)] = (1, 0x8001, 0x3f80)
    q = vector(q[0])
    count, _ = m.reader.ge(q, units(0x7f7f)*units(0x3f80)+6)
    assert count == 27
    bill = m.check()
    assert bill["simplexes"] == 2 and bill["mixed"] == 1
    print("Two arrangements", bill)
    head = blank(1)
    head[0, (7, 39)] = (1, 0x8001)
    bill, _ = queries(w, keys, original_values(128), head)
    assert bill["mixed"] > 0
    print("Nested query", bill)


def appends():
    keys = blank(65)
    keys[:, 7] = (19*np.arange(65)+13) % 65
    keys[:, 34] = 0x8001
    cols = [(1, 0), (0x8001, 0)]
    w, _ = ranges(keys, cols, [1, 3, 4, 13, 17, 31, 32, 48, 63, 65])
    cold = Writer()
    cold.extend(keys, original_values(len(keys)))
    assert (cold.directory, cold.blocks, cold.raw) == (w.directory, w.blocks, w.raw)


def boundary():
    keys, q = blank(8), blank(1)
    # Integer deficits 0, H-1, H, H+1, 2H-1, 2H, JH-1, JH.
    keys[:, 0] = [0, 0xbe00, 0xbe00, 0xbe00, 0xbe80, 0xbe80, 0xc3a8, 0xc3a8]
    keys[:, 1] = [0, 1, 0, 0x8001, 1, 0, 1, 0]
    q[0, :2] = [0x3f80, 1]
    vals = original_values(8)
    w = Writer()
    w.extend(keys, vals)
    bill, out = queries(w, keys, vals, q)
    rec = out[0][1]
    assert rec["tail"] == 1 and rec["bins"][-1] == (2687, 1, 0)
    print("Boundaries", rec["bins"], bill)


def batch():
    keys, vals, qs = blank(16), original_values(16), blank(4)
    # Exactly representable -i/8, generated separately from the integer decoder.
    keys[:, 0] = (-np.arange(16, dtype="<f4")/8).view("<u4") >> 16
    qs[:, 0] = [0x3f80, 0xbf80, 0, 0x3f00]
    w = Writer()
    w.extend(keys, vals)
    bill, _ = queries(w, keys, vals, qs)
    assert bill["simplexes"] > 0 and bill["ranges"] == 2161
    print("Four heads", bill)
    # Constant-key aggregate, zero RMS and opposite maximal dots.
    keys[:] = 0x7f7f
    vals[:] = 0x8000
    qs[:2] = np.array([0xff7f, 0x7f7f], dtype="<u2")[:, None]
    w = Writer()
    w.extend(keys, vals)
    bill, out = queries(w, keys, vals, qs[:2])
    assert not bill["native_B"] and all(not x.view("<u4").any() for x, _ in out)
    print("Maximal words and zero RMS", bill)


def halfway():
    keys, vals, q = blank(2), blank(2), blank(1)
    # Means ±(1 + 2^-24) and ±(1 + 3*2^-24). Both tie parities.
    vals[0, :4] = [0x4000, 0x4000, 0xc000, 0xc000]
    vals[1, :4] = [0x3400, 0x34c0, 0xb400, 0xb4c0]
    w = Writer()
    w.extend(keys, vals)
    _, out = queries(w, keys, vals, q)
    words = out[0][0].view("<u4")[:4].tolist()
    assert words == [0x3f800000, 0x3f800002, 0xbf800000, 0xbf800002]
    print("Even ties", list(map(hex, words)))


def subnormal():
    keys, vals, q = blank(3), blank(3), blank(1)
    keys[:, 0] = [0, 0xc300, 0xc310]  # 0, -128, -144
    vals[1, :2] = [1, 0x8001]
    vals[2, 2:4] = [1, 0x8001]
    q[0, 0] = 0x3f80
    w = Writer()
    w.extend(keys, vals)
    _, out = queries(w, keys, vals, q)
    words = out[0][0].view("<u4")[:4].tolist()
    assert words == [1, 0x80000001, 0, 0]
    print("Subnormal", list(map(hex, words)))


def raw_cursor():
    keys, vals, q = blank(24), original_values(24), blank(4)
    keys[:, 0] = [0, 0x3f80, 0xbf80, 0x4000, 0xc000, 0x8000]*4
    keys[:, 1] = np.arange(24)
    keys[:, 2] = np.arange(24)[::-1]
    q[:, 0] = [0x3f80, 0xbf80, 0x8000, 0x3e80]
    w = Writer()
    w.extend(keys, vals)
    ordinary, ref = queries(w, keys, vals, q)
    cursor, got = queries(w, keys, vals, q, cursor=True)
    for (x, rec), (y, rec2) in zip(ref, got, strict=True):
        assert x.tobytes() == y.tobytes() and rec == rec2
    assert cursor["paid_B"] == ordinary["paid_B"] == sum(w.size().values())
    assert cursor["visits"] == 2 and cursor["cursor_rows"] > 4*len(keys)
    print("Raw cursor", cursor)


def native_receipts():
    """Analytic line lengths from the posted all-raw layout, without capture data."""
    path = Path(native_tree.__file__).parent/"evidence/native-tree.json"
    native = json.loads(path.read_bytes())
    assert native["case"] == "pg19-65536"
    # Block membership at each publication, followed by the four new builds.
    first = [(0, 32768), (32768, 16384), (49152, 8192), (57344, 4096),
             (61440, 2048), (63488, 1024), (64512, 512), (65024, 128), (65152, 64)]
    extra = [(65216, 64), (65152, 128), (65024, 256), (65280, 64)]
    second = first[:-2] + extra[-2:]

    def varint(tag):
        return max(1, (tag.bit_length()+6)//7)

    def lines(size):
        return (size+127)//128

    def posting_lines(a, m):
        # Each nonnegative ID uses 1 byte, plus bytes at 32 and 4096.
        assert a+m <= 524288
        ids = m+sum(max(0, a+m-t)-max(0, a-t) for t in (32, 4096))
        return lines(2+varint(2*m+1)+ids)

    for i, (offset, roots, builds) in enumerate([(127, first, first), (255, second, first+extra)]):
        row = native["results"][i]
        n = sum(m for _, m in roots)
        assert n == row["visible"] and row["offset"] == offset
        directory = 1+varint(4*n)+varint(2*len(roots)+1)
        for a, m in roots:
            directory += 3+varint(4*a)+varint(4*m)+varint(4*posting_lines(a, m))
        assert lines(directory) == 1
        index = 128*sum(posting_lines(a, m) for a, m in roots)
        writer = 128*sum(posting_lines(a, m) for a, m in builds)
        assert row["backing"] == dict(index_B=128+index, native_B=512*n)
        assert row["cumulative_writer"] == dict(
            builds=len(builds), nodes=len(builds), writer_bits=0, checks=0,
            native_read_B=512*sum(m for _, m in builds), native_write_B=512*n,
            index_write_B=writer, directory_read_B=128*(i+1), directory_write_B=128*(i+2))
        cost = row["query"]
        assert cost["visits"] == len(roots) and cost["ranges"] == sum(h["calls"] for h in row["heads"])
        assert cost["directory_B"] == 128 and cost["index_B"] == index
        assert cost["native_B"] == row["dense_B"] == 512*n
        assert cost["paid_B"] == cost["unstaged_B"] == 512*n+128+index
        assert cost["query_bits"] == cost["simplexes"] == cost["mixed"] == 0
        print("All-raw ledger", offset, "paid", cost["paid_B"], "dense", 512*n, "over", 128+index)


if __name__ == "__main__":
    snapshot()
    recursive()
    appends()
    boundary()
    batch()
    halfway()
    subnormal()
    raw_cursor()
    native_receipts()
    print("Independent checks", dict(checks))

