"""Optional reversible short-cache layout. Retain and pay the original writer too."""
from collections import Counter
from struct import Struct
from types import SimpleNamespace
import zlib

import numpy as np

from short import Pages, ShortRun, query
from calibrate import BASE
from dyadic_index import LINE, align, pack, unpack_codes
from issue import Run

# Byte-coded frequency tables. Each state is normalized in [2^16, 2^32).
# Emit at most one 16-bit digit for each lane and symbol.
L, M, LANES = 1 << 16, 1 << 12, 512
HEADER = Struct("<IIII")
DIRECTORY = Struct("<III")


def models(sizes, x=None, data=None):
    result = {}
    encoded = bytearray()
    for width in sorted(set(map(int, sizes))-{0}):
        k = 1 << width
        if x is not None:
            hist = np.bincount(x[:, sizes == width].ravel(), minlength=k)
            f = 1+(M-k)*hist//int(hist.sum())
            f[int(hist.argmax())] += M-int(f.sum())
            encoded.extend(f.astype("<u2").tobytes())
        else:
            f = np.frombuffer(data, dtype="<u2", count=k).astype("i8")
            data = data[2*k:]
        assert len(f) == k and np.min(f) > 0 and f.sum() == M
        result[width] = (f, f.cumsum()-f, np.repeat(np.arange(k), f))
    return result, bytes(encoded) if x is not None else data


def encode(first, sizes):
    x = unpack_codes(first, sizes)
    codebook, table = models(sizes, x=x)
    state = np.full(LANES, L, dtype="i8")
    emitted = []
    for slab in x.reshape(-1, LANES, 128)[::-1]:
        for j in range(127, -1, -1):
            if sizes[j] == 0:
                continue
            freq, start, _ = codebook[sizes[j]]
            symbol = slab[:, j]
            f, c = freq[symbol], start[symbol]
            mask = state >= f*((L//M)*L)
            emitted.append(state[mask].astype("<u2").tobytes())
            state[mask] //= L
            state = (state//f)*M+state % f+c
    assert np.all((L <= state) & (state < L*L))
    return table+state.astype("<u4").tobytes()+b"".join(reversed(emitted))


def decode_first(data, n, sizes):
    codebook, tail = models(sizes, data=data)
    state = np.frombuffer(tail, dtype="<u4", count=LANES).astype("i8")
    words = np.frombuffer(tail, dtype="<u2", offset=4*LANES)
    pos = 0
    x = np.zeros((n, 128), dtype="u1")
    for slab in x.reshape(-1, LANES, 128):
        for j in range(128):
            if sizes[j] == 0:
                continue
            freq, start, alphabet = codebook[sizes[j]]
            slot = state % M
            symbol = alphabet[slot]
            slab[:, j] = symbol
            state = freq[symbol]*(state//M)+slot-start[symbol]
            mask = state < L
            end = pos+int(mask.sum())
            state[mask] = state[mask]*L+words[pos:end]
            pos = end
    assert pos == len(words) and (state == L).all()
    return pack(x, sizes)


def segment(w, a, b):
    # Byte intervals refer to complete pages. No prior alias is read.
    g = w.base.tobytes() if a == 0 else b""
    g += w.rails[a:b].tobytes()+w.balls[a:b].tobytes()
    g = zlib.compress(g, 9)
    first = w.stages[0][128*a:128*b]
    raw = first.tobytes()
    coded = encode(first, w.base["bits"][0].astype(int)) if len(first) % LANES == 0 else raw
    use = len(coded) < len(raw)
    payload = coded if use else raw
    wire = HEADER.pack(b-a, len(g), len(payload), int(use))+g+payload
    return wire+bytes(-len(wire) % LINE)


def restore(directory, parts):
    pages, count, price = DIRECTORY.unpack_from(directory)
    assert count == len(parts) and price == sum(map(len, parts))
    base = None
    rails, balls, codes = [], [], []
    for wire in parts:
        k, h, p, mode = HEADER.unpack_from(wire)
        assert len(wire) == align(HEADER.size+h+p)
        a = HEADER.size+h
        g = zlib.decompress(wire[HEADER.size:a])
        if base is None:
            base = np.frombuffer(g, dtype=BASE, count=1)[0]
            g = g[BASE.itemsize:]
        assert len(g) == k*(512+4)
        rails.append(np.frombuffer(g, "<i2", 256*k).reshape(k, 2, 128))
        balls.append(np.frombuffer(g, "<f2", 2*k, offset=512*k).reshape(k, 2))
        raw = wire[a:a+p]
        if mode:
            codes.append(decode_first(raw, 128*k, base["bits"][0].astype(int)))
        else:
            codes.append(np.frombuffer(raw, "u1").reshape(128*k, 32))
    assert sum(map(len, rails)) == pages
    return base, np.concatenate(rails), np.concatenate(balls), np.concatenate(codes)


class Alias:
    """Short-prefix companion extent, read sequentially via in-band headers."""
    def __init__(self):
        self.owner = None
        self.directory = b""
        self.parts = []
        self.bill = Counter()
        self.extents = []

    def publish(self, w):
        if self.owner is None:
            self.owner = w
        if self.owner is not w:
            raise ValueError("companion belongs to a different writer")
        if w.n >= 16384 or not w.m or w.disabled:
            return
        assert w.page == 128 and w.width == 4
        old = DIRECTORY.unpack_from(self.directory)[0] if self.directory else 0
        end = w.m//128
        if old == end:
            return
        assert old < end
        # The caller invokes publish only on a changed, completed short seal.
        # Pay even a standalone read of the already published source fields.
        self.bill["source_descriptor_B"] += LINE
        self.bill["alias_directory_read_B"] += LINE*int(bool(old))
        self.bill["base_read_B"] += BASE.itemsize
        self.bill["first_read_B"] += (end-old)*4096
        self.bill["rail_read_B"] += (end-old)*512
        self.bill["ball_read_B"] += align(end*4)-(old*4//LINE)*LINE
        wire = segment(w, old, end)
        self.parts.append(wire)
        self.bill["segment_write_B"] += len(wire)
        self.bill["alias_directory_write_B"] += LINE
        price = sum(map(len, self.parts))
        self.directory = DIRECTORY.pack(end, len(self.parts), price).ljust(LINE, b"\0")
        self.extents.append(dict(pool=w.m, visible=w.n, segment_B=len(wire), read_B=price+LINE,
                                 coded=HEADER.unpack_from(wire)[3]))

    def view(self, w):
        """Expose only the packed extent, descriptor, raw K/V and second stage."""
        if self.owner is not w:
            raise ValueError("companion belongs to a different writer")
        assert 0 < w.m <= w.n < 16384 and not w.disabled
        assert DIRECTORY.unpack_from(self.directory)[0]*128 == w.m
        return SimpleNamespace(n=w.n, m=w.m, width=w.width, page=w.page, k=w.k, v=w.v,
                               max_k=w.max_k, max_v=w.max_v, disabled=w.disabled,
                               stages=[None, w.stages[1]], extent=(self.directory, tuple(self.parts)))


class PackedAccess(Pages):
    def metadata(self, phase):
        w = self.store
        directory, parts = w.extent
        w.base, w.rails, w.balls, w.stages[0] = restore(directory, parts)
        result = super().metadata(phase)
        for field in ("shared_bank", "rails", "balls"):
            self.terms.pop(field)
        self.terms.update(alias_directory=LINE, packets=sum(map(len, parts)))
        return result

    def receipt(self, hashes=False):
        rec = super().receipt(hashes)
        # The first-string IDs are logical addresses in the staged decode.
        # Their physical bytes were bought inside the line-padded packets.
        n = rec["K_terms_B"]["prefix_1"]
        if n:
            assert "packets" in self.terms
            rec["K_terms_B"]["prefix_1"] = 0
            rec["K_B"] -= n
            rec["joint_B"] -= n
        return rec


class PackedRun(ShortRun):
    def sparse(self, phase):
        self.access = PackedAccess(self.access.store)
        Run.sparse(self, phase)


def packed_query(w, alias, q, phase, *, seed=None, bit_source=None):
    if w.n >= 16384 or w.disabled or not w.m:
        return query(w, q, phase, seed=seed, bit_source=bit_source)
    return PackedRun(alias.view(w), q, phase, seed=seed, bit_source=bit_source)
