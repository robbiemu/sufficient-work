#!/usr/bin/env python3
"""Independent BF16 corner and byte-stream decoder checks for the staged-K replay."""
import gzip
import hashlib
import importlib.util
import json
import math
import struct
import sys
import zlib

import numpy as np
from settings import ROOT, PACKET, DEV_STORES

sys.dont_write_bytecode = True
spec = importlib.util.spec_from_file_location("candidate_reader", PACKET / "key_planes.py")
candidate = importlib.util.module_from_spec(spec)
spec.loader.exec_module(candidate)
candidate.load_modules(ROOT)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def align(n):
    return (n + 127) // 128 * 128


def rounded_bf16(x):
    word = int.from_bytes(struct.pack("<f", x), "little")
    top, lost = word >> 16, word & 65535
    return top + int(lost > 32768 or (lost == 32768 and top & 1))


def value(word):
    return struct.unpack("<f", struct.pack("<I", int(word) << 16))[0]


def scalar_pair(x, y, c, s):
    # struct.pack rounds the product or sum to a binary32 before the BF16 tie check.
    r = lambda a: value(rounded_bf16(a))
    return r(r(x*c) + r(-y*s)), r(r(y*c) + r(x*s))


def exact_fixture():
    # Exercise negative words, tiny signed values and ordinary four-quadrant rotations.
    positions = (0, 1, 3, 5, 8, 17, 63, 101, 128)
    pairs = ((0x3f90, 0xbfc0), (0x8000, 0x0000), (0xbfa0, 0xc330), (0x4000, 0x3b70))
    ids = np.zeros(129, dtype="<u2")
    pos = candidate.Positions(ids)
    coarse = np.full((1,128), 0x3f80, dtype="<u2")
    mask = np.zeros(128, dtype="<u2")
    for j,(first,last) in enumerate(pairs):
        coarse[0,j], coarse[0,64+j] = first, last
        mask[j] = mask[64+j] = 15
    low, high = pos.bounds(coarse, mask)
    covered = 0
    for i in positions:
        for j,(first,last) in enumerate(pairs):
            c,s = float(pos.cos[i,j]),float(pos.sin[i,j])
            out = np.array([scalar_pair(value(first+u), value(last+v), c, s)
                            for u in range(16) for v in range(16)])
            assert np.array_equal(low[i,[j,64+j]],out.min(axis=0))
            assert np.array_equal(high[i,[j,64+j]],out.max(axis=0))
            covered += len(out)
    return covered


def packed_rows(buffer, rows, columns, size):
    """Decode using only externally known geometry and bytes returned from storage."""
    chunks = (rows + 511) // 512
    directory_bytes = align((chunks+1)*8)
    offsets = struct.unpack_from(f"<{chunks+1}Q", buffer)
    assert offsets[0] == 0 and all(a<b for a,b in zip(offsets,offsets[1:]))
    assert buffer[(chunks+1)*8:directory_bytes] == bytes(directory_bytes-(chunks+1)*8)
    dtype = "<u2" if size == 2 else "u1"
    output = []
    for i,(a,b) in enumerate(zip(offsets,offsets[1:])):
        chunk = buffer[directory_bytes+a*128:directory_bytes+b*128]
        n = min(512,rows-512*i)
        code = chunk[0]
        if code:
            decoder = zlib.decompressobj()
            raw = decoder.decompress(chunk[1:]) + decoder.flush()
            assert decoder.eof and not any(decoder.unused_data)
        else:
            raw = chunk[1:1+n*columns*size]
            assert not any(chunk[1+n*columns*size:])
        assert len(raw) == n*columns*(2 if code == 3 else size)
        if code in (0,1):
            part = np.frombuffer(raw,dtype=dtype).reshape(n,columns)
        elif code == 2:
            part = np.frombuffer(raw,dtype=dtype).reshape(columns,n).T
        elif size == 2:
            assert code == 3
            low,high = np.frombuffer(raw,dtype="u1").reshape(2,columns,n)
            part = (low.astype("<u2") + 256*high.astype("<u2")).T
        else:
            assert code == 3
            hi,lo = np.frombuffer(raw,dtype="u1").reshape(2,columns,n)
            assert hi.max() <= 15 and lo.max() <= 15
            part = ((hi << 4) + lo).T
        output.append(part)
    return np.concatenate(output), directory_bytes + offsets[-1]*128


def unpack_bits(buffer, n, columns, width):
    assert columns * width % 8 == 0
    raw = memoryview(buffer)
    arr = np.empty((n,columns), dtype="<u2")
    byte_count = columns*width//8
    mask = (1 << width) - 1
    for row in range(n):
        x = int.from_bytes(raw[row*byte_count:(row+1)*byte_count], "little")
        arr[row,:] = [(x >> (i*width)) & mask for i in range(columns)]
    return arr


def independent_decode(layout):
    spec = struct.Struct("<BBHIIIIQ")
    header = layout.stage_header
    mode, drop, record_width, classes, coarse_bytes, tail_bytes, page_bytes, pairs = spec.unpack(header)
    raw = b"".join(stream if isinstance(stream,bytes) else stream.directory + stream.payload
                   for stream in layout.streams)
    assert len(raw) == coarse_bytes and len(layout.residual) == tail_bytes
    assert digest(header+raw) == layout.coarse_digest
    kept = np.array([bool(pairs & (1 << (k%64))) for k in range(128)])
    unseen = np.flatnonzero(~kept)
    assert record_width == len(unseen)*drop//8
    if mode == 0:
        coarse, stop = packed_rows(raw, classes, 128, 2)
        assert stop == len(raw)
    else:
        high, offset = packed_rows(raw, classes, 128, 1)
        if mode == 1:
            kbytes = len(unseen)*(8-drop)//8
            row_bytes = kbytes+int(kept.sum())
            payload = raw[offset:]
            assert len(payload) == align(classes*row_bytes)
            assert not any(payload[classes*row_bytes:])
            rows = np.frombuffer(payload[:classes*row_bytes],dtype="u1").reshape(classes,row_bytes)
            low = np.empty((classes,128),dtype="<u2")
            low[:,unseen] = unpack_bits(rows[:,:kbytes].tobytes(),classes,len(unseen),8-drop)
            low[:,kept] = rows[:,kbytes:]
        else:
            assert mode == 2
            low, size = packed_rows(raw[offset:], classes,128,1)
            assert offset+size == len(raw)
            low = low.astype("<u2")
        low[:,unseen] <<= drop
        coarse = (high.astype("<u2") << 8) | low
    assert np.all((coarse[:,unseen] & ((1<<drop)-1)) == 0)
    full = coarse.copy()
    pclass = page_bytes//record_width
    slices = []
    for i,start in enumerate(range(0,classes,pclass)):
        count = min(classes-start,pclass)
        data_size = record_width*count
        bundle = layout.residual[i*page_bytes:i*page_bytes+align(data_size)]
        assert len(bundle) == align(data_size) and not any(bundle[data_size:])
        full[start:start+count,unseen] |= unpack_bits(bundle, count,len(unseen),drop)
        slices.append((i*page_bytes, len(bundle)))
    assert sum(n for _,n in slices) == len(layout.residual)
    return kept, coarse, full, slices


def real_wire():
    report = json.loads(gzip.decompress((PACKET/"development.json.gz").read_bytes()))
    ident = "ruler-niah_multikey_1-seed-40-16384"
    history = next(h for h in report["histories"] if h["id"] == ident)
    facts = history["keys_by_group"][1]
    bankpath = DEV_STORES/ident/"prototypes.bin"
    assert digest(bankpath.read_bytes()) == history["store_sha256"]["prototypes.bin"]
    bank = np.fromfile(bankpath,"<u2").reshape(-1,2,2,128)
    exact = bank[:,0,1]
    pre = (exact.astype("<u4")<<16).view("<f4").astype("f8")
    rank = np.argsort(-np.hypot(pre[:,:64],pre[:,64:]).max(axis=0),kind="stable")
    results = {}
    for d,p in ((4,24),(1,0),(2,0),(3,0),(4,0)):
        layout = candidate.SplitKeys(exact,d,rank,p)
        kept, coarse, restored, lines = independent_decode(layout)
        assert np.array_equal(restored,exact)
        cost = layout.coarse_bytes + sum(n for _,n in lines)
        name = f"drop{d}-keep{p}"
        assert cost == facts["control_layout_keys"][name]
        if p:
            published = facts["staged"][name]
            assert published["protected_planes"] == np.flatnonzero(kept[:64]).tolist()
            assert published["coarse_sha256"] == layout.coarse_digest
            assert published["residual_sha256"] == digest(layout.residual)
            assert published["coarse_bytes"] == layout.coarse_bytes
            assert published["complete_residual_bytes"] == len(layout.residual)
            assert len(lines) == 900 and all(n==128 for _,n in lines)
        results[name] = (layout.mode,cost)
    return results


if __name__ == "__main__":
    print("exhaustive paired-lane completions",exact_fixture())
    print("reconstructed wire modes, bytes",real_wire())
