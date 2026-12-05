#!/usr/bin/env python3
"""Replay a streaming omitted-mass certificate on the 32K greedy continuation manifest."""
import argparse
import hashlib
import json
from pathlib import Path
import struct

import numpy as np

MANIFEST = Path("artifacts/kv_decoder_fresh_continuation_manifest.json")
DICTFILE = Path("artifacts/kv_decoder_exact_exponents_16k.json")
BOOK = bytes(json.loads(DICTFILE.read_text())["exponent_dictionaries"]["4"])
INV = np.full(256, 255, dtype="u1")
INV[list(BOOK)] = np.arange(16)
SCALE = 1.0 / np.sqrt(128.0)
PAGE = 128
LINE = 128
EXP_BYTES = 8192
PREFIX_BYTES = 16384
PAYLOAD_BYTES = 24576
REGIONS = np.arange(64)
POW = np.arange(8, dtype="u1")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def decode(word):
    return (word.astype("u4") << 16).view("f4").astype("f8")


def align(n):
    return (n + LINE - 1) // LINE * LINE


def pad(blob):
    return blob.ljust(align(len(blob)), b"\x00")


def widths(exponent, adaptive=True):
    """Select exactly 512 low mantissa bits per row, with ties broken by channel."""
    if not adaptive:
        return np.full(128, 4, dtype="u2")
    cost = 2 * exponent.max(0).astype("i4")[:, None] + np.arange(7)
    low = cost.reshape(-1).argsort(kind="stable")[:512]
    return np.bincount(low // 7, minlength=128).astype("u2")


def low_bits(w):
    return (POW < w[:, None]).reshape(-1)


def seal(word, adaptive=True, inverse=INV):
    assert word.shape == (128, 128) and word.dtype == np.uint16
    exponent = ((word >> 7) & 255).astype("u1")
    assert exponent.max() < 255
    codes = inverse[exponent].ravel()
    escape = np.flatnonzero(codes == 255)
    if PAYLOAD_BYTES + 3 * len(escape) >= word.nbytes:
        return pad(word.astype("<u2").tobytes() + b"\x00"), 65535
    codes[escape] = 0
    sm = ((word & 127) | ((word >> 8) & 128)).astype("u1")
    bits = np.unpackbits(sm, axis=1, bitorder="little")
    low = low_bits(widths(exponent, adaptive))
    def take(mask):
        return np.packbits(bits[:, mask], axis=1, bitorder="little").tobytes()
    blob = ((codes[::2] | (codes[1::2] << 4)).tobytes() + take(~low) + take(low)
            + b"\x01" + escape.astype("<u2").tobytes() + exponent.ravel()[escape].tobytes())
    return pad(blob), len(escape)


class Cache:
    """Directory and aligned page stream. Only the incomplete tail is raw BF16."""

    def __init__(self, adaptive=True, first_dictionary=False):
        self.adaptive = adaptive
        self.first_dictionary = first_dictionary
        self.book = BOOK
        self.inverse = INV
        self.stream = bytearray()
        self.entries = []
        self.tail = np.empty((0,128), dtype="<u2")
        self.n = 0

    def append(self, rows):
        self.n += len(rows)
        rows = np.concatenate((self.tail, rows))
        end = len(rows) // PAGE * PAGE
        for word in rows[:end].reshape(-1, PAGE, 128):
            if self.first_dictionary and not self.entries:
                counts = np.bincount(((word>>7)&255).ravel(),minlength=256)
                self.book = (-counts).argsort(kind="stable")[:16].astype("u1").tobytes()
                self.inverse = np.full(256,255,dtype="u1")
                self.inverse[list(self.book)] = np.arange(16)
            block, size = seal(word, self.adaptive, self.inverse)
            self.entries.append((len(self.stream) << 16) | size)
            self.stream.extend(block)
        self.tail = rows[end:].copy()

    def metadata(self):
        header = struct.pack("<QQ", self.n, int(self.adaptive))
        directory = np.array(self.entries + [len(self.stream) << 16], dtype="<u8")
        return pad(header + self.book + directory.tobytes())


class Reader:
    """Cold line costs for the byte ranges accessed by the streaming algorithm."""

    def __init__(self, cache):
        meta = cache.metadata()
        self.n, self.adaptive = struct.unpack_from("<QQ", meta)
        self.book = np.frombuffer(meta[16:32], dtype="u1")
        self.entries = np.frombuffer(meta, dtype="<u8", offset=32, count=self.n//128+1)
        self.stream = memoryview(cache.stream)
        self.tail = cache.tail
        self.fixed = len(meta) + self.tail.nbytes
        self.prefix = self.suffix = self.raw = 0
        self.raw_records = 0
        self.exact_bytes = self.fixed + len(self.stream)

    def peek(self, index):
        """Read only the exponent and high-bit prefix plus the aligned escape trailer."""
        start, size = divmod(int(self.entries[index]), 65536)
        end = int(self.entries[index+1]) >> 16
        if size == 65535:
            assert self.stream[start+32768] == 0 and end-start == 32896
            self.raw_records += 1
            self.raw += end-start
            return np.frombuffer(self.stream[start:start+32768], dtype="<u2").reshape(128,128), None
        trailer = self.stream[start+PAYLOAD_BYTES:end]
        assert trailer[0] == 1 and len(trailer) == align(1+3*size)
        packed = np.frombuffer(self.stream[start:start+EXP_BYTES], dtype="u1")
        codes = np.stack((packed & 15, packed >> 4), axis=1).ravel()
        exponent = self.book[codes]
        location = np.frombuffer(trailer, dtype="<u2", count=size, offset=1)
        exponent[location] = np.frombuffer(trailer, dtype="u1", count=size, offset=1+2*size)
        exponent = exponent.reshape(128,128)
        w = widths(exponent, self.adaptive)
        top = self.stream[start+EXP_BYTES:start+PREFIX_BYTES]
        sm = expand(np.frombuffer(top, dtype="u1").reshape(-1,64), ~low_bits(w))
        word = (exponent.astype("u2")<<7) | (sm & 127) | ((sm & 128)<<8)
        self.prefix += PREFIX_BYTES + len(trailer)
        return word, w

    def reveal(self, index, word, w, pairs):
        """Each pair admits one 128-byte read, at most once."""
        if w is None:
            assert len(pairs) == 64
            return word
        start = (int(self.entries[index]) >> 16) + PREFIX_BYTES
        suffix = np.frombuffer(self.stream, dtype="u1", count=8192, offset=start)
        raw = suffix.reshape(64,128)[pairs].reshape(-1,64)
        self.suffix += raw.nbytes
        return word.reshape(64,2,128)[pairs].reshape(-1,128) | expand(raw, low_bits(w))


def serialized_pages(cache):
    """Return the actual padded byte sizes and raw flags for sealed records."""
    reader = Reader(cache)
    offsets = (reader.entries >> 16).astype(np.int64)
    raw = (reader.entries[:-1] & 65535) == 65535
    return np.diff(offsets), raw, reader.fixed


def expand(raw, mask):
    bits = np.zeros((len(raw), 1024), dtype="u1")
    bits[:,mask] = np.unpackbits(raw, axis=1, bitorder="little")
    return np.packbits(bits, axis=1, bitorder="little").astype("u2")


def interval(word, w, q):
    """q is [128,6], unscaled. Endpoints enclose real BF16 logit / sqrt(128)."""
    low = decode(word)
    high = low if w is None else decode(word | ((np.uint16(1) << w)-1))
    middle = (low + high) * .5
    nominal = (middle @ q) * SCALE
    guard = 2.0**-38 * (1.0 + (np.abs(high) @ np.abs(q)) * SCALE)
    delta = guard if w is None else guard + ((np.abs(high-low)*.5) @ np.abs(q)) * SCALE
    return nominal, nominal-delta, nominal+delta


def mass(score, pivot, upper):
    """Clip to [-128,128], Taylor at x/4096, square 12 times, bound both tails."""
    x = np.nextafter(score-pivot, np.inf if upper else -np.inf)
    y = np.clip(x, -128., 128.) * 2.0**-12
    v = np.ones_like(y)
    for k in range(8, 0, -1):
        v = 1.0 + (v*y)/k
    for _ in range(12):
        v = v*v
    if upper:
        return np.where(x > 128, np.inf, v * (1.0 + 2.0**-28))
    return np.where(x < -128, 0., v * (1.0 - 2.0**-28))


def online(cache, local, q, one_in=40, *, visible=None, force_exact=False):
    """Exact opened pages fund certified omissions in later pages of this visit order."""
    assert 2 <= one_in <= 2**20
    r = Reader(cache)
    pages = r.n // 128
    force_exact = force_exact or r.n > 2**20
    first = r.reveal(0, *r.peek(0), REGIONS) if pages else r.tail[:0]
    start = np.concatenate((first, r.tail, local[None]))
    exact_scores = interval(start, None, q)
    pivot = exact_scores[1].max(0)
    opened = mass(exact_scores[1],pivot,False).sum(0)
    if visible is not None:
        ids = np.r_[np.arange(len(first)),np.arange(pages*128,r.n+1)]
        visible(ids, start, exact_scores)
    missed = np.zeros(6)
    omitted = np.zeros((pages,64), dtype=bool)  # offline audit only
    for i in range(pages-1,0,-1):
        prefix, w = r.peek(i)
        if w is None or force_exact:
            pairs = REGIONS
        else:
            upper = mass(interval(prefix,w,q)[2],pivot,True).reshape(64,2,6).sum(1)
            order = np.max(upper/opened, axis=1).argsort(kind="stable")
            cum = missed + upper[order].cumsum(0)
            cap = ((1.-2.**-20)/(one_in-1)) * opened * ((pages-i)/pages)
            skip = int(np.all(cum<=cap, axis=1).sum())
            if skip:
                missed = cum[skip-1]
                omitted[i,order[:skip]] = True
            pairs = order[skip:]
        if len(pairs):
            exact = r.reveal(i, prefix, w, pairs)
            exact_scores = interval(exact,None,q)
            opened += mass(exact_scores[1],pivot,False).sum(0)
            if visible is not None:
                ids = i*128 + (pairs[:,None]*2 + np.arange(2)).ravel()
                visible(ids, exact, exact_scores)
    cert = missed/(opened+missed) * (1.+2.**-29)
    assert np.all(cert <= 1./one_in)
    read = r.fixed+r.prefix+r.raw+r.suffix
    assert read == r.exact_bytes-128*int(omitted.sum())
    return omitted, cert, dict(exact_bytes=r.exact_bytes,read_bytes=read,
        fixed=r.fixed,prefix=r.prefix,raw=r.raw,suffix=r.suffix,raw_records=r.raw_records,
        omitted_rows=2*int(omitted.sum()),max_bound=float(cert.max()))


def audit(scan, q, omitted, cert, one_in=40, raw_pages=()):
    """Separate offline score, true omitted mass and feasible exact-mass pair order."""
    scores = (decode(scan) @ q) * SCALE
    prob = np.exp(scores-scores.max(0))
    prob /= prob.sum(0)
    pairs = prob[:omitted.size*2].reshape(-1,2,6).sum(1)
    truth = pairs[omitted.ravel()].sum(0)
    assert np.all(truth <= cert + 1.e-14)
    allowed = np.arange(len(pairs)) >= 64
    for page in raw_pages:
        allowed[64*page:64*(page+1)] = False
    candidates = pairs[allowed]
    order = candidates.max(1).argsort(kind="stable")
    skip = int(np.all(np.cumsum(candidates[order],0)<=1./one_in,axis=1).sum())
    return dict(max_observed=float(truth.max()),oracle_omitted_rows=2*skip)


def unpack(cache):
    r = Reader(cache)
    pages = [r.reveal(i,*r.peek(i),REGIONS) for i in range(r.n//128)]
    assert r.fixed + r.prefix + r.suffix + r.raw == r.exact_bytes
    return np.concatenate(pages + [r.tail])


def test():
    rng = np.random.default_rng(31)
    word = rng.integers(0, 0x7f80, (385,128),dtype="u2")
    word |= rng.integers(0, 2, word.shape,dtype="u2")<<15
    word[128:256] = (word[128:256] & 0x807f) | (127 << 7)
    word[128,:4] = [0,0x8000,1,0x7f7f]
    cache = Cache()
    n = 0
    for end in [1,127,128,129,255,257,385]:
        old = bytes(cache.stream)
        directory = cache.entries[:]
        cache.append(word[n:end])
        assert bytes(cache.stream).startswith(old) and cache.entries[:len(directory)] == directory
        assert np.array_equal(unpack(cache),word[:end])
        n = end
    assert sum((e & 65535) == 65535 for e in cache.entries) == 2
    q = np.zeros((128,6))
    for force in [False,True]:
        seen = np.zeros(len(word)+1,dtype=int)
        expected = np.concatenate((word,word[-1:]))
        def visible(ids,opened,score):
            np.add.at(seen,ids,1)
            assert np.array_equal(expected[ids],opened)
            assert np.all(score[0]==0) and np.all(score[1]<0) and np.all(score[2]>0)
        mask,cert,row = online(cache,word[-1],q,visible=visible,force_exact=force)
        assert row["raw_records"]==2 and bool(mask.any())==(not force)
        assert np.array_equal(seen,np.r_[~mask.ravel().repeat(2),True,True])
        assert (row["read_bytes"]==row["exact_bytes"])==force
        assert np.all(cert >= row["omitted_rows"]/len(seen))
    # Independent integer dyadic dot products scaled by an irrational root.
    from decimal import Decimal as D, localcontext
    with localcontext() as ctx:
        ctx.prec = 250
        prefix, w = Reader(cache).peek(1)
        query = decode(word[:6]).T
        for x,width in [(prefix,w),(word[128:256],None)]:
            _,lower,upper = interval(x,width,query)
            for i in (0,12,51,127):
                key = [int(y*2.**133) for y in decode(word[128+i])]
                for j in range(6):
                    numerator = sum(a * int(b*2.**133) for a,b in zip(key,query[:,j]))
                    truth = D(numerator) / D(2**266) / D(128).sqrt()
                    assert D(float(lower[i,j])) <= truth <= D(float(upper[i,j]))
        # Exponential guard including both clamp boundaries.
        ctx.prec = 90
        scores = np.arange(-130.,130.5,.5)
        for s,lo,hi in zip(scores,mass(scores,0.,False),mass(scores,0.,True)):
            assert D(float(lo)) <= D(float(s)).exp() <= D(float(hi))


def replay(root, adaptive, first_dictionary, one_in):
    test()
    rows = []
    for p in json.loads(MANIFEST.read_text())["prompts"]:
        for name, expected in p["layer_file_sha256"].items():
            file = root / p["id"] / name
            assert sha(file) == expected
            with np.load(file) as f:
                assert f["query_positions"].tolist() == p["query_positions"]
                kk, qq = f["k"], f["q"]
            for g in range(2):
                cache = Cache(adaptive, first_dictionary)
                for j,n in enumerate(p["query_positions"]):
                    before = cache.n
                    cache.append(kk[before:n,g])
                    if before//128 != n//128:
                        packed = unpack(cache)
                        assert np.array_equal(packed,kk[:n,g])
                    else:
                        assert np.array_equal(cache.tail,kk[n//128*128:n,g])
                    local = kk[n,g]
                    q = np.ascontiguousarray(decode(qq[j,6*g:6*g+6]).T)
                    assert np.all(np.isfinite(q)) and np.all(np.isfinite(decode(cache.tail)))
                    omitted, cert, row = online(cache,local,q,one_in)
                    raw = [i for i,e in enumerate(cache.entries) if (e & 65535)==65535]
                    row.update(audit(kk[:n+1,g],q,omitted,cert,one_in,raw))
                    row.update(prompt=p["id"],workload=p["workload"],group=g,
                               layer=int(Path(name).stem.split("_")[-1]),history=n,
                               offset=n-p["query_positions"][0])
                    rows.append(row)
    return rows


def summarize(rows):
    result = {}
    for name in sorted({x["workload"] for x in rows}):
        sub = [x for x in rows if x["workload"] == name]
        col = lambda key: np.array([x[key] for x in sub])
        def stats(v):
            v = np.sort(v)
            return dict(min=float(v[0]),p50=float(v[(len(v)-1)//2]),
                        p95=float(v[(95*len(v)-1)//100]),max=float(v[-1]))
        raw = 256*col("history")
        result[name] = dict(groups=len(sub), raw_fallback_groups=int((col("raw")>0).sum()),
            exact_scan_groups=int((col("omitted_rows")==0).sum()),
            exact_over_raw=stats(col("exact_bytes")/raw),
            read_over_raw=stats(col("read_bytes")/raw),
            fixed_and_prefix_over_raw=stats((col("prefix")+col("fixed")+col("raw"))/raw),
            read_over_exact=stats(col("read_bytes")/col("exact_bytes")),
            omitted_fraction=stats(col("omitted_rows")/col("history")),
            oracle_over_raw=stats((col("exact_bytes")-64*col("oracle_omitted_rows"))/raw),
            observed_fraction=stats(col("max_observed")),bound=stats(col("max_bound")))
    return result

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--uniform",action="store_true")
    parser.add_argument("--first-dictionary",action="store_true")
    parser.add_argument("--one-in", type=int, default=40)
    args = parser.parse_args()
    rows = replay(args.root,not args.uniform,args.first_dictionary,args.one_in)
    print(json.dumps(dict(manifest_sha256=sha(MANIFEST),dictionary_file_sha256=sha(DICTFILE),
                          adaptive=not args.uniform,first_dictionary=args.first_dictionary,one_in=args.one_in,
                          summary=summarize(rows),rows=rows),indent=2))
