"""Reproducible synthetic layout/control factorial, including append and dense recovery."""
from argparse import ArgumentParser
from pathlib import Path
import zlib

import numpy as np

from split_packed import DIRECTORY, EXTREMA, HEADER, LINE, PAGE_BYTES, restore, segment
from split_pack_walk import (ARMS, Alias, SplitControl, Writer, comparison, digest, lifecycle,
                             packed_query, publish, query, read, save, summary)
from calibrate import BASE, PHASE, PHASES
from inputs import decode

FIXTURE = Path(__file__).with_name('evidence')/'split-packing-fixture.json'
SEED = 20261212


def bf16(x):
    return (np.asarray(x, dtype='<f4').view('<u4') >> 16).astype('<u2')


def formats():
    rng = np.random.default_rng(SEED)
    cases = []
    for pages, kind, mode in ((1, 'zero', 0), (4, 'skewed', 1), (8, 'uniform', 0)):
        raw = rng.integers(0, 256, (pages, PAGE_BYTES), dtype='u1')
        if kind != 'uniform':
            raw[:, EXTREMA:] = 0
            raw[-1, -1] = 3
        packet = segment(raw.tobytes())
        k, _, _, actual = HEADER.unpack_from(packet)
        directory = DIRECTORY.pack(k, 1, len(packet)).ljust(LINE, b'\0')
        assert actual == mode and restore(directory, packet) == raw.tobytes()
        # Segment length, framing, zero padding and exact zlib ingestion are checked.
        wrong = DIRECTORY.pack(k, 1, len(packet)+LINE).ljust(LINE, b'\0')
        for invalid, data in ((wrong, packet), (directory, packet[:-1]), (directory, packet+bytes(LINE))):
            try:
                restore(invalid, data)
            except AssertionError:
                pass
            else:
                raise AssertionError('invalid wire accepted')
        cases.append(dict(pages=pages, kind=kind, mode=actual, packet_B=len(packet), raw_B=raw.nbytes))
    return cases


def fixture(name):
    rng = np.random.default_rng(SEED)
    base = np.zeros(1, dtype=BASE)
    base['basis'] = np.eye(128)*4096
    base['bits'][:, 0] = 2
    base['bits'][:, 1] = 4
    phases = np.zeros(len(PHASES), dtype=PHASE)
    phases['g'] = 1.
    phase = PHASES[0]
    if name == 'concentrated-keys':
        # Nonseparable row bounds with occasional large BF16 extrema and
        # many repeated symbols. Vary the queries between consecutive appends.
        stops = (1088, 1119, 1216, 1279, 1344)
        n = stops[-1]
        k = rng.choice(np.array([-2., -.125, 0., .125, 2.]), (n, 128), p=(.01, .12, .74, .12, .01))
        v = rng.integers(-8, 9, (n, 128)) / 16.
        qs = rng.integers(-12, 13, (len(stops), 4, 128)) / 16.
    elif name == 'uniform-keys':
        stops = (1088, 1119, 1216, 1279, 1344)
        n = stops[-1]
        k = rng.integers(-32, 32, (n, 128)) / 16.
        v = rng.integers(-8, 9, (n, 128)) / 16.
        qs = rng.integers(-12, 13, (len(stops), 4, 128)) / 16.
    elif name == 'cold-16k':
        # Match the four cold/append seal sizes of a 16K native panel. The
        # near-zero coordinates and bounding rows are generated BF16 inputs.
        stops = (15937, 16064, 16192, 16320)
        n = stops[-1]
        k = rng.integers(-4, 5, (n, 128)) / 16.
        k[::128] = -4.
        k[1::128] = 4.
        v = 2.+rng.integers(-2, 3, (n, 128))/16.
        qs = rng.integers(-5, 6, (len(stops), 4, 128))/16.
    else:
        # The published two-coordinate grid-exhaustion witness, directly
        # driven with the same seed on both lossless candidate layouts.
        stops = (192,)
        k, v = np.zeros((2, 192, 128))
        k[1:128:2, 0] = k[2:128:2, 1] = -24
        v[1:128, 0] = 1
        phases['a'][:, :, :2] = 1.
        qs = np.zeros((1, 4, 128))
        qs[:, :, :2] = 16.
    keys, values, qs = map(bf16, (k, v, qs))
    w = Writer(len(keys), base.tobytes()+phases.tobytes(), (phase,))
    alias, c = Alias(), SplitControl()
    rows, publications = [], []
    for t, n in enumerate(stops):
        old = len(c.companion.seals)
        publish(w, alias, c, keys, values, n)
        if old < len(c.companion.seals):
            publications.append(c.companion.seals[-1].copy())
            old_bill = dict(c.companion.bill)
            c.companion.publish(c.state.writer)
            assert old_bill == dict(c.companion.bill)
        q = decode(qs[t])
        a = query(w, q, phase, seed=SEED+t)
        b = packed_query(w, alias, q, phase, seed=SEED+t)
        row, raw = comparison(w, c, a, b, np.asarray(a.tape.complete(w.m)), stops[0])
        rows.append(row)
    totals = summary(rows)
    costs = lifecycle(w, alias, c, raw, totals)
    assert costs['writer_unfused_B']['split_packed']-costs['writer_fused_B']['split_packed'] == w.m*512
    assert costs['writer_unfused_B']['candidate_packed']-costs['writer_fused_B']['candidate_packed'] == w.m*512
    assert costs['resident_B']['split_packed']-costs['resident_B']['split_original'] == c.companion.resident()
    assert len(publications) == len(w.seals)
    assert sum(x['packet_B'] for x in publications)+LINE == c.companion.resident()
    assert c.companion.bill['source_base_read_B'] == w.m//128*PAGE_BYTES
    assert c.companion.bill['source_directory_read_B'] == c.companion.bill['directory_write_B'] == len(publications)*LINE
    assert c.companion.bill['prior_directory_read_B'] == (len(publications)-1)*LINE
    if name == 'exhaustion':
        assert totals['dense'] == 1 and a.log['dense_reason'] == 'grid exhaustion'
        assert row['split_fallback_increment_B'] > 0
    elif name == 'cold-16k':
        assert [p['pages'] for p in publications] == [124, 1, 1, 1]
        assert [p['mode'] for p in publications] == [1, 0, 0, 0]
    else:
        assert len(publications) == 3 and len(rows) == 5
        assert [x['mode'] for x in publications[1:]] == [0, 0]
    try:
        c.companion.stage(SplitControl().state)
    except ValueError:
        pass
    else:
        raise AssertionError('a different split writer was accepted')
    return dict(inputs_sha256={k: digest(x) for k, x in (('keys', keys), ('values', values), ('queries', qs))},
                totals=totals, lifecycle=costs, split_publications=publications, calls=rows)


def run():
    control = SplitControl()
    keys = np.zeros((1, 128), dtype='<u2')
    empty, _ = control.query(np.zeros((4, 128)), keys, [], [0]*4, np.full(4, 2.))
    assert empty.ledger['K_B'] == empty.ledger['V_B'] == 256
    assert empty.ledger['norm_B'] == control.companion.resident() == sum(control.companion.bill.values()) == 0
    return dict(scope='generated finite BF16 fixture only', seed=SEED,
                zlib=zlib.ZLIB_RUNTIME_VERSION, codec=formats(),
                histories={name: fixture(name) for name in ('concentrated-keys', 'uniform-keys', 'cold-16k', 'exhaustion')})


if __name__ == '__main__':
    p = ArgumentParser(description=__doc__)
    p.add_argument('--write', type=Path)
    args = p.parse_args()
    result = run()
    if args.write:
        save(args.write, result)
    else:
        saved = read(FIXTURE)
        print('zlib stored / replay', saved['zlib'], result['zlib'])
        assert {**saved, 'zlib': result['zlib']} == result
    for name, report in result['histories'].items():
        print(name, 'dense', report['totals']['dense'], 'fused B', *(report['lifecycle']['fused_B'][k] for k in ARMS))
