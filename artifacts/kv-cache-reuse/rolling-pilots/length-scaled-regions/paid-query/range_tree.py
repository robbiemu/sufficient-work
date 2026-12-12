"""Executable reference for proof.md. Exact integers, no float score tests.

The writer keeps one byte arena per live static block, addressed by its
chronological start. A record spans whole lines. Child references give an
offset and a length in lines. The query gets a packed directory, these
arenas and raw backing only. All offsets are unbounded integer fields.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from secrets import randbits

import numpy as np

from bucket import DIM, ZEROS, head, units
from geometry import certificate, witness

LINE = 128


def packet(record):
    """Self-delimiting nested tuples and integers, zero padded to a line."""
    out = bytearray()

    def put(x):
        if type(x) is int:
            v = 4*abs(x)+(2 if x < 0 else 0)
        else:
            assert type(x) is tuple
            v = 2*len(x)+1
        while v >= 128:
            out.append(128+(v & 127))
            v >>= 7
        out.append(v)
        if type(x) is tuple:
            for item in x:
                put(item)

    put(record)
    out.extend(bytes(-len(out) % LINE))
    return bytes(out)


def decode(data):
    it = iter(data)

    def take():
        x = shift = 0
        while True:
            b = next(it)
            x |= (b & 127) << shift
            if b < 128:
                break
            shift += 7
        if x & 1:
            return tuple(take() for _ in range(x >> 1))
        return -(x >> 2) if x & 2 else x >> 2

    result = take()
    assert not any(it)
    return result


def unpack(row):
    words = np.frombuffer(row, dtype="<u2")
    return units(words[:DIM]), units(words[DIM:])


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def total(rows):
    return tuple(map(sum, zip(*(r[2] for r in rows))))


class Writer:
    def __init__(self, bits=randbits):
        self.bits = bits
        self.raw = []
        self.blocks = {}
        self.directory = packet((0, ()))
        self.bill = Counter(directory_write_B=LINE, writer_bits=0, checks=0)

    def build(self, start, size):
        arena = bytearray()
        self.bill["native_read_B"] += 512*size
        self.bill["builds"] += 1

        def store(record):
            address = len(arena)//LINE
            data = packet(record)
            arena.extend(data)
            self.bill["nodes"] += 1
            return address, len(data)//LINE

        def rec(rows):
            m = len(rows)
            a = rows[0][1]
            active = tuple(i for i in range(DIM) if any(r[1][i] != a[i] for r in rows))
            if not active:
                return store((1, a, m, total(rows)))
            # Fixed per-dimension leaf cutoff. High-rank examples at ordinary
            # lengths deliberately pay a scan instead of building huge cells.
            if m <= 8 or (len(active) > 2 and m <= 1 << (8*len(active))):
                return store((0, tuple(r[0] for r in rows)))
            keys = [tuple(k[i] for i in active) for _, k, _ in rows]
            sample, pts, sig = certificate(keys, self.bits, self.bill)
            common = tuple(0 if i in active else x for i, x in enumerate(a))
            classes = defaultdict(list)
            for key, row in zip(keys, rows):
                classes[sig[key]].append(row)
            children = []
            for signs, group in sorted(classes.items()):
                half = len(group)//2
                parts = (group[:half], group[half:]) if len(group) > (m+1)//2 else (group,)
                for part in parts:
                    assert 0 < len(part) <= (m+1)//2
                    children.append((signs, len(part), total(part), rec(part)))
            packed = tuple(tuple((x.numerator, x.denominator) for x in z) for z in pts)
            bounds = tuple((min(c), max(c)) for c in zip(*keys))
            return store((2, common, active, bounds, sample, packed, tuple(children)))

        root = rec([(i, *unpack(self.raw[i])) for i in range(start, start+size)])
        self.blocks[start] = bytes(arena)
        self.bill["index_write_B"] += len(arena)
        return start, size, root

    def extend(self, keys, values):
        """Append one batch. A cold batch builds its aligned blocks directly."""
        if keys.dtype != "<u2" or values.dtype != "<u2" or keys.shape != values.shape or \
                keys.ndim != 2 or keys.shape[1] != DIM:
            raise ValueError("expected matching n x 128 native BF16 arrays")
        if any(np.any((x & 0x7f80) == 0x7f80) for x in (keys, values)):
            raise ValueError("nonfinite input")
        self.bill["directory_read_B"] += len(self.directory)
        n, old = decode(self.directory)
        assert n == len(self.raw)
        roots = list(old)
        self.raw.extend(k.tobytes()+v.tobytes() for k, v in zip(keys, values))
        self.bill["native_write_B"] += 512*len(keys)
        while n < len(self.raw):
            size = 1 << ((len(self.raw)-n).bit_length()-1)
            if n:
                size = min(size, n & -n)
            roots.append(self.build(n, size))
            n += size
            while len(roots) >= 2 and roots[-1][1] == roots[-2][1]:
                b, w, _ = roots.pop()
                a, v, _ = roots.pop()
                assert a+v == b
                del self.blocks[a], self.blocks[b]
                roots.append(self.build(a, v+w))
        self.directory = packet((n, tuple(roots)))
        self.bill["directory_write_B"] += len(self.directory)

    def size(self):
        return dict(index_B=len(self.directory)+sum(map(len, self.blocks.values())),
                    native_B=512*len(self.raw))

    def reader(self):
        # Snapshot O(log n) block references. Directory entries pay for their
        # handles. Arena bytes are immutable and the raw array only grows.
        return Reader(self.directory, self.blocks.copy(), self.raw)


class Reader:
    """One frozen call. Staging is local and shared across heads and thresholds."""
    def __init__(self, directory, blocks, raw):
        self.n, self.roots = decode(directory)
        self.blocks, self.raw = blocks, raw
        self.nodes, self.rows = {}, {}
        self.bill = Counter(directory_B=len(directory), index_B=0, native_B=0,
                            unstaged_B=len(directory), query_bits=0, ranges=0,
                            visits=0, mixed=0, simplexes=0)

    def cost(self):
        return dict(self.bill, paid_B=sum(self.bill[k] for k in ("directory_B", "index_B", "native_B")))

    def get(self, block, addr):
        off, size = addr
        key = (block, off)
        self.bill["unstaged_B"] += size*LINE
        if key not in self.nodes:
            self.bill["index_B"] += size*LINE
            data = self.blocks[block][off*LINE:(off+size)*LINE]
            assert len(data) == size*LINE
            node = decode(data)
            if node[0] == 2:
                pts = tuple(tuple(Fraction(a, b) for a, b in z) for z in node[5])
                node = node[:5]+(pts, node[6])
            self.nodes[key] = node
        self.bill["visits"] += 1
        return self.nodes[key]

    def row(self, i):
        self.bill["unstaged_B"] += 512
        if i not in self.rows:
            self.bill["native_B"] += 512
            self.rows[i] = unpack(self.raw[i])
        return self.rows[i]

    def ge(self, q, threshold):
        self.bill["ranges"] += 1
        count = 0
        sums = list(ZEROS)

        def add(m, v):
            nonlocal count
            count += m
            for i, x in enumerate(v):
                sums[i] += x

        def visit(block, addr):
            node = self.get(block, addr)
            if node[0] == 0:
                for i in node[1]:
                    k, v = self.row(i)
                    if dot(q, k) >= threshold:
                        add(1, v)
                return
            if node[0] == 1:
                _, k, m, v = node
                if dot(q, k) >= threshold:
                    add(m, v)
                return
            _, common, active, bounds, sample, pts, children = node
            t = threshold-dot(q, common)
            a = tuple(q[i] for i in active)
            # Optional paid shortcut using the same stored integer coordinates.
            if sum(max(x*u, x*v) for x, (u, v) in zip(a, bounds)) < t:
                return
            if sum(min(x*u, x*v) for x, (u, v) in zip(a, bounds)) >= t:
                for _, m, v, _ in children:
                    add(m, v)
                return
            chosen = witness(a, t, sample, pts)
            self.bill["simplexes"] += 1
            unresolved = 0
            for sig, m, v, child in children:
                lo, hi = min(sig[i] for i in chosen), max(sig[i] for i in chosen)
                assert lo or hi
                if lo >= 0:
                    add(m, v)
                elif hi > 0:
                    unresolved += m
                    self.bill["mixed"] += 1
                    visit(block, child)  # original full query and threshold
            assert 2*unresolved <= sum(c[1] for c in children)

        for block, _, root in self.roots:
            visit(block, root)
        return count, tuple(sums)

    def query(self, queries):
        return [head(self.n, q, self.ge) for q in queries]
