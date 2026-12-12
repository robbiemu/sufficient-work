"""Audit rANS using scalar state updates and one contiguous, aligned byte stream."""
import argparse
from bisect import bisect_right
from functools import lru_cache
import gzip
from hashlib import sha256
from itertools import accumulate
import json
from pathlib import Path
import random
from struct import unpack_from
import sys
from contextlib import contextmanager
import zlib

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from packed import Alias, decode_first, encode, packed_query
from short import query
from calibrate import BANK, PHASES
from dyadic_index import Writer
from lifecycle import grow, trajectory


@lru_cache(maxsize=2)
def scalar(payload, rows, widths):
    """Independent reader for the first-stage wire. No array unpacker or bit packer."""
    assert len(widths) == 128 and max(widths) <= 7 and sum(widths) == 256
    assert rows % 512 == 0
    pos = 0
    tables = {}
    for width in sorted(set(widths) - {0}):
        k = 2**width
        f = unpack_from(f"<{k}H", payload, pos)
        pos += k*2
        assert min(f) > 0 and sum(f) == 4096
        tables[width] = list(accumulate(f, initial=0))
    states = list(unpack_from("<512I", payload, pos))
    pos += 2048
    digits = iter(unpack_from(f"<{(len(payload)-pos)//2}H", payload, pos))
    assert (len(payload)-pos) % 2 == 0
    assert all(65536 <= s < 2**32 for s in states)
    result = bytearray()
    for _ in range(rows//512):
        words = [0]*512
        bit = 0
        for width in widths:
            if width == 0:
                continue
            edges = tables[width]
            for lane, state in enumerate(states):
                q, slot = divmod(state, 4096)
                symbol = bisect_right(edges, slot)-1
                a, b = edges[symbol:symbol+2]
                words[lane] |= symbol << bit
                short = q*(b-a) + slot-a
                if short < 65536:
                    short = short*65536 + next(digits)
                assert 65536 <= short < 2**32
                states[lane] = short
            bit += width
        result.extend(b"".join(word.to_bytes(32, "little") for word in words))
    assert next(digits, None) is None and states == [65536]*512
    return bytes(result)


def walk(wire):
    """Parse a flat directory + packets with no segment offsets or Python list."""
    pages, count, byte_count = unpack_from("<3I", wire)
    assert len(wire) == 128+byte_count and wire[12:128] == bytes(116)
    cursor, seen = 128, 0
    strings, modes = [], []
    for i in range(count):
        size, h, p, mode = unpack_from("<4I", wire, cursor)
        assert size > 0 and mode in (0, 1)
        modes.append(mode)
        a, b, end = cursor+16, cursor+16+h, cursor+16+h+p
        decoder = zlib.decompressobj()
        section = decoder.decompress(wire[a:b])
        assert decoder.eof and not decoder.unused_data and not decoder.unconsumed_tail
        if not i:
            base = section[:33024]
            section = section[33024:]
            widths = tuple(base[32768:32896])
        assert len(section) == 516*size
        first = scalar(wire[b:end], 128*size, widths) if mode else wire[b:end]
        assert len(first) == 4096*size
        strings.append((section[:512*size], section[512*size:], first))
        cursor = ((end+127)//128)*128
        assert wire[end:cursor] == bytes(cursor-end)
        seen += size
    assert seen == pages and cursor == len(wire)
    fields = [base] + [b"".join(column) for column in zip(*strings, strict=True)]
    return fields, modes


def geometry(w, alias):
    wire = alias.directory + b"".join(alias.parts)
    fields, modes = walk(wire)
    p = w.m//128
    assert fields == [w.base.tobytes(), w.rails[:p].tobytes(), w.balls[:p].tobytes(),
                      w.stages[0][:w.m].tobytes()]
    return dict(sha256=sha256(wire).hexdigest(), read_B=len(wire), coded=modes[-1],
                decoded=sha256(b"".join(fields)).hexdigest(), segment_B=len(alias.parts[-1]))


def stress():
    # Every width, including 0 and 7. Both mixed and concentrated symbols.
    sizes = np.array([0, 1, 2, 3, 4, 5, 6, 7] + [2]*114 + [0]*6)
    assert sizes.sum() == 256
    for payload in (bytes(32768), bytes([255])*32768, random.Random(3741).randbytes(32768)):
        x = np.frombuffer(payload, np.uint8).reshape(1024, 32)
        data = encode(x, sizes)
        assert scalar(data, 1024, tuple(sizes.tolist())) == payload
        assert decode_first(data, 1024, sizes).tobytes() == payload
        print("coded vs raw", len(data), len(payload))


@contextmanager
def restricted(w):
    # Remove all alternate streams while keeping the original writer identity.
    saved = vars(w).copy()
    try:
        for name in ("base", "bank", "rails", "balls", "nodes", "phases"):
            delattr(w, name)
        w.stages = [None, w.stages[1]]
        yield w
    finally:
        vars(w).update(saved)


def boundary():
    # A first publication and one query cannot amortize the alias.
    w = Writer(576, BANK.read_bytes(), (PHASES[0],))
    w.append(np.zeros((576, 128), "<u2"), np.full((576, 128), 0x3f80, "<u2"))
    assert not w.disabled
    alias = Alias()
    alias.publish(w)
    g = geometry(w, alias)
    assert g["coded"] == 1
    q = np.zeros((4, 128))
    a = query(w, q, PHASES[0], seed=7123)
    with restricted(w):
        b = packed_query(w, alias, q, PHASES[0], seed=7123)
    assert b.output.tobytes() == a.output.tobytes() == np.ones((4, 128), "<f4").tobytes()
    assert a.stops == b.stops and a.log["random"] == b.log["random"]
    assert a.log["traffic"]["address_sha256"] == b.log["traffic"]["address_sha256"]
    saving = a.log["joint_plus_source_B"] - b.log["joint_plus_source_B"]
    source = 128 + 33024 + 4*512 + 128 + 32*512
    assert sum(alias.bill.values()) == source+g["read_B"]
    assert saving == source-128-g["read_B"] > 0
    assert saving < sum(alias.bill.values())
    # One 64-bit delivery, then an outage. Charge native K/V, sunk packed fields,
    # descriptor, source and any second strings already addressed.
    bits = iter([0])
    with restricted(w):
        f = packed_query(w, alias, q, PHASES[0], bit_source=lambda n: next(bits))
    assert not f.log["issued"] and f.log["random"]["requires_dense"]
    assert f.log["random"]["random_bits"] == 64 and f.output.tobytes() == a.output.tobytes()
    second = 128*len({i//4 for i in f.access.prefix_rows[1]})
    assert f.log["joint_plus_source_B"] == 512*w.n + g["read_B"] + 128 + 128 + second
    assert f.log["traffic"]["norm_B"] == 128
    assert f.log["sunk"]["K_terms_B"]["prefix_1"] == 0
    print("one-call saving, added writer, packed outage B", saving, sum(alias.bill.values()),
          f.log["joint_plus_source_B"])
    # A wire-only stress input, independent of whether projected rows could
    # produce these code strings. Expanded entropy payloads must go out raw.
    junk = random.Random(391).randbytes(512*32)
    w.stages[0][:512] = np.frombuffer(junk, "u1").reshape(512, 32)
    alias = Alias()
    alias.publish(w)
    assert geometry(w, alias)["coded"] == 0


def native(folder, case, evidence):
    k, v, windows, source = trajectory(folder, case)
    pos = windows[0][-1]
    targets = tuple(int(ps[i]) for _, _, ps in windows for i in (0, 127, 255, 383))
    w = Writer(len(k), BANK.read_bytes(), targets)
    alias = Alias()
    for t in (0, 127, 255, 383):
        grow(w, k, v, int(pos[t])+1)
        alias.publish(w)
        assert not w.disabled
        rec = geometry(w, alias)
        assert rec["coded"] == int(t == 0)
        if evidence:
            receipt = json.loads(gzip.decompress((evidence/"packed"/(case+".json.gz")).read_bytes()))
            assert receipt["source_sha256"] == source
            row = receipt["extents"][len(alias.parts)-1]
            assert row["offset"] == t and all(row[key] == val for key, val in rec.items())
            if t == 383:
                assert receipt["writer"] == dict(alias.bill)
        print(case, t, rec["read_B"], rec["sha256"])


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--raw", type=Path)
    ap.add_argument("--nested", type=Path)
    ap.add_argument("--evidence", type=Path)
    args = ap.parse_args()
    stress()
    boundary()
    for case in ("pg19-16384", "ruler-16384", "nested"):
        directory = args.nested if case == "nested" else args.raw
        if directory is not None:
            native(directory, case, args.evidence)
