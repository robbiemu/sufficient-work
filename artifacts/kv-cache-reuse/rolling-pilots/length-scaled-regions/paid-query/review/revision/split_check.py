"""Independent wire, accounting, and dispatch probes for the equal-packing review."""
from pathlib import Path
from struct import unpack_from
import json
import sys
import zlib

import numpy as np

PAID = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PAID))
from split_pack_walk import (Alias, BANK, Compiler, Encode, Forward, Record, SplitControl,
                             Writer, comparison, matched, packed_query, publish, query)
from calibrate import PHASES
from deferred import DeferredRun
from packed import PackedRun
from review.short.witness import example


def rans(data, rows):
    freq = np.frombuffer(data, '<u2', 4).astype(int)
    ends = freq.cumsum()
    assert (freq > 0).all() and ends[-1] == 4096
    states = list(unpack_from('<512I', data, 8))
    pos = 2056
    raw = bytearray(32 * rows)
    for block in range(0, rows, 512):
        for column in range(128):
            for lane, state in enumerate(states):
                slot = state % 4096
                symbol = sum(slot >= edge for edge in ends[:3])
                low = ends[symbol] - freq[symbol]
                state = int(freq[symbol] * (state // 4096) + slot - low)
                if state < 65536:
                    state = state * 65536 + unpack_from('<H', data, pos)[0]
                    pos += 2
                states[lane] = state
                raw[32 * (block + lane) + column // 4] |= int(symbol) << (2 * (column % 4))
    assert pos == len(data) and states == [65536] * 512
    return raw


def operands(n):
    x = np.random.default_rng(6081).integers(-4, 5, size=(n, 128)).astype('<f4') / 16
    x[::128], x[1::128] = -4, 4
    return (x.view('<u4') >> 16).astype('<u2')


def wire_and_dense():
    keys = operands(704)
    c = SplitControl()
    for seal in (512, 640):
        c.publish(keys, seal)
    stream = c.companion.packets
    assert unpack_from('<III', c.companion.directory) == (5, 2, len(stream))
    assert c.companion.directory[12:] == bytes(116)
    pos = 0
    recovered = bytearray()
    for count, mode in ((4, 1), (1, 0)):
        k, h, p, flag = unpack_from('<IIII', stream, pos)
        assert (k, flag) == (count, mode)
        meta = zlib.decompress(stream[pos+16:pos+16+h])
        end = pos + 16 + h + p
        body = stream[pos+16+h:end]
        raw = rans(body, 128*k) if mode else body
        assert len(meta) == 512*k and len(raw) == 4096*k
        for page in range(k):
            recovered.extend(meta[512*page:512*(page+1)])
            recovered.extend(raw[4096*page:4096*(page+1)])
        pos = (end + 127) // 128 * 128
        assert stream[end:pos] == bytes(pos-end)
    assert pos == len(stream) and recovered == c.state.writer.base
    c.state.writer.base = None
    marks = np.full(640, .75)
    marks[1::31] = .2
    result, view = c.query(np.zeros((4, 128)), keys, marks, [0]*4, [2.]*4,
                           reached_tau=[[4., 2.]]*4, fallback=True, cold_visible=576)
    assert view.base == recovered and result.ledger['fallback']['taken']
    assert (result.hits == (marks < .5)).all() and not result.heavy.any()
    assert np.array_equal(result.value_rows, np.arange(704))
    sparse, full = result.ledger['sparse'], result.ledger['fallback']
    assert full['K_terms']['fine_B'] == sparse['K_terms']['fine_B'] > 0
    for receipt in (result.ledger, sparse, full):
        assert receipt['K_terms']['packed_directory_B'] == 128
        assert receipt['K_terms']['packets_B'] == len(stream)
    print('Decoded', len(recovered), 'split base bytes and reused', full['K_terms']['fine_B'], 'fourth-plane bytes')


def receipts():
    report = json.loads((PAID / 'evidence/split-packing-fixture.json').read_bytes())
    for name, history in report['histories'].items():
        pub = history['split_publications']
        sizes = [128*((16+s['headers_zlib_B']+s['strings_payload_B']+127)//128) for s in pub]
        assert sizes == [s['packet_B'] for s in pub]
        added_writer = sum(4608*s['pages'] for s in pub) + sum(sizes) + 128*(3*len(pub)-1)
        saving = 0
        for row in history['calls']:
            physical = 128 + sum(size for s, size in zip(pub, sizes) if s['pool'] <= row['pool'])
            delta = 4608*(row['pool']//128) - physical
            prices = row['joint_plus_source_B']
            assert prices['split_original'] - prices['split_packed'] == delta
            assert sum(row['split_terms_B'].values()) + row['V_B'] == prices['split_packed']
            saving += delta
        life = history['lifecycle']
        for mode in ('fused_B', 'unfused_B'):
            assert life[mode]['split_original'] - life[mode]['split_packed'] == saving - added_writer
        assert life['resident_B']['split_packed'] - life['resident_B']['split_original'] == sum(sizes)+128
        print(name, 'split query bytes saved', saving, 'additional writer bytes', added_writer)


def compare_forward(w, c, alias, q, seed, cold):
    phase = PHASES[0]
    ref = Record(w, q, phase, seed)
    marks = ref.tape.complete(w.m)
    encoder = Compiler(w, q, phase, marks).enc if w.n < 16384 else Encode(ref, w, phase).pack
    wire = encoder.finish()
    source_a, source_b = Forward(wire), Forward(wire)
    a = query(w, q, phase, bit_source=source_a)
    b = packed_query(w, alias, q, phase, bit_source=source_b)
    matched(ref, b)
    row, _ = comparison(w, c, a, b, np.asarray(marks), cold)
    assert source_a.pos == source_b.pos == len(wire)
    assert row['source_bits'] == 8*len(wire)
    return row, type(b)


def mixed_stops():
    w, q, _ = example(1)
    c, alias = SplitControl(), Alias()
    c.publish(w.k, w.m)
    alias.publish(w)
    row, _ = compare_forward(w, c, alias, q, 33173, 192)
    assert row['stops'] == [2, 3, 3, 3] and row['reached'] == 15
    print('One-coordinate witness', row['stops'], row['reached'], 'reached head trials')


def crossover():
    keys = operands(16832)
    values = np.full_like(keys, 0x3f80)
    q = np.zeros((4, 128))
    phase = PHASES[0]
    w = Writer(len(keys), BANK.read_bytes(), (phase,))
    c, alias = SplitControl(), Alias()
    for n in (16383, 16384, 16832):
        publish(w, alias, c, keys, values, n)
        row, arm = compare_forward(w, c, alias, q, 719, 16383)
        assert arm is (PackedRun if n < 16384 else DeferredRun)
        assert len(alias.parts) == 1
        assert row['split_terms_B']['packets_B'] + 128 == c.companion.resident()
        print(n, arm.__name__, len(c.companion.seals), 'split packets')
    assert [s['pool'] for s in c.companion.seals] == [16256, 16384, 16512, 16640, 16768]


if __name__ == '__main__':
    wire_and_dense()
    receipts()
    mixed_stops()
    crossover()
