"""Independently build split packets and rank extents from authenticated keys.

Repricing here uses archived per-call decisions. For a live rerun supply
--receipts to compare its actual packet hashes, rank lengths and totals.
"""
from argparse import ArgumentParser
from collections import deque
from hashlib import file_digest, sha256
import json
from pathlib import Path
from struct import pack
import zlib

import numpy as np

from native_ledger import (ARMS, CASES, D, E, LENGTHS, P, aggregate, align, archive,
                           combined, packets, print_totals, read, split)


def decode(words):
    return (words.astype('<u4') << 16).view('<f4').astype(float)


# Both signed zeros are legal rank words in a closed bin containing zero.
alphabet = np.sort(decode(np.r_[0:0x7f80, 0x8000:0xff80]))
bits = np.array([x.bit_length() for x in range(65536)])


def page(words):
    x = decode(words)
    col = np.arange(128)
    header = words[[x.argmin(0), x.argmax(0)], col]
    a, b = decode(header)
    i = np.arange(9)[:, None]
    cuts = ((8-i)*a + i*b) / 8
    # The two-bit prefix compares against only the three even inner cuts.
    prefix = sum((x >= cuts[j]).astype('u1') for j in (2, 4, 6))
    index = 2*prefix
    index += x >= cuts[index+1, col]
    lo = np.nextafter(cuts[:-1], -np.inf)
    hi = np.nextafter(cuts[1:], np.inf)
    lo[0], hi[-1] = a, b
    assert (lo[index, col] <= x).all() and (x <= hi[index, col]).all()
    choices = np.searchsorted(alphabet, hi, 'right') - np.searchsorted(alphabet, lo, 'left')
    rank_bits = bits[choices[index, col]-1].sum(axis=1)
    rank_bytes = int(((rank_bits+7)//8).sum())
    return header.tobytes(), prefix, align(rank_bytes)


def rans(x):
    hist = np.bincount(x.ravel(), minlength=4)
    weights = hist*4092//x.size + 1
    weights[hist.argmax()] += 4096 - weights.sum()
    offsets = np.r_[0, weights.cumsum()[:-1]]
    state = np.full(512, 65536, dtype='i8')
    chunks = deque()
    order = x.reshape(-1, 512, 128).swapaxes(1, 2).reshape(-1, 512)
    for symbols in order[::-1]:
        frequencies = weights[symbols]
        emit = state >= (frequencies << 20)
        chunks.appendleft(state[emit].astype('<u2').tobytes())
        state[emit] >>= 16
        # x + (M-f) floor(x/f) + c is M floor(x/f) + (x mod f) + c.
        state += (4096-frequencies)*(state//frequencies) + offsets[symbols]
    assert ((state >= 65536) & (state < 2**32)).all()
    return weights.astype('<u2').tobytes() + state.astype('<u4').tobytes() + b''.join(chunks)


def seal(keys, sizes):
    previous, total, rank = 0, 128, 0
    records, ranks = [], {}
    for m in sizes:
        pieces = [page(keys[i:i+128]) for i in range(previous, m, 128)]
        headers, codes, counts = zip(*pieces)
        rank += sum(counts)
        ranks[m] = rank
        meta = zlib.compress(b''.join(headers), level=9)
        x = np.concatenate(codes)
        raw = (x[:, ::4] + 4*x[:, 1::4] + 16*x[:, 2::4] + 64*x[:, 3::4]).tobytes()
        body = rans(x) if len(x) % 512 == 0 else raw
        mode = int(len(body) < len(raw))
        if not mode:
            body = raw
        packet = pack('<4I', len(pieces), len(meta), len(body), mode) + meta + body
        packet += bytes(-len(packet) % 128)
        total += len(packet)
        records.append(dict(pool=m, pages=len(pieces), headers_zlib_B=len(meta), mode=mode,
                            strings_payload_B=len(body), packet_B=len(packet), read_B=total,
                            packet_sha256=sha256(packet).hexdigest()))
        previous = m
    return records, ranks


def fixture():
    history = read(E/'split-packing-fixture.json')['histories']['cold-16k']
    x = np.random.default_rng(20261212).integers(-4, 5, (16320, 128)).astype('<f4') / 16
    x[::128], x[1::128] = -4, 4
    words = (x.view('<u4') >> 16).astype('<u2')
    assert sha256(words.tobytes()).hexdigest() == history['inputs_sha256']['keys']
    records, ranks = seal(words, range(15872, 16384, 128))
    assert records == history['split_publications']
    sizes = packets(records)
    for row in history['calls']:
        split(row, sizes[row['pool']], ranks)
    print('Generated 16K split packet hashes and rank extents verified')


def inputs(case, folder):
    if case == 'nested':
        path = folder / 'nested.npz'
        reference = D / 'nested.json'
        expected = read(reference)
        archive_hash, key_hash = expected['archive_sha256'], expected['array_sha256']['k']
    else:
        path = folder / case / 'layer_17.npz'
        reference = P.parents[2] / 'rolling-generalization/capture-manifests/raw/smollm3' / case / 'manifest.json'
        expected = read(reference)
        archive_hash = expected['layer_file_sha256'][path.name]
        key_hash = expected['operand_sha256_le_u16']['17']['k']
    assert (path.parent / reference.name).read_bytes() == reference.read_bytes()
    with path.open('rb') as stream:
        assert file_digest(stream, 'sha256').hexdigest() == archive_hash
    with np.load(path, allow_pickle=False) as data:
        keys = data['k']
    assert keys.dtype == np.dtype('<u2') and sha256(keys.tobytes()).hexdigest() == key_hash
    return (keys if case == 'nested' else keys[:, 0]), archive_hash


def projected(case, folder, receipts):
    words, digest = inputs(case, folder)
    lengths = LENGTHS if case == 'nested' else (int(case.split('-')[1]),)
    records, ranks = seal(words, range(lengths[0]-512, lengths[-1], 128))
    sizes = packets(records)
    print(case, len(records), 'seals, split bytes saved per query', sorted({36*m-size for m, size in sizes.items()}))
    draws = (0, 1, 2) if lengths[0] == 16384 else (0,)
    result = dict(source_sha256=digest, split_packets=records, schedules={})
    for draw in draws:
        rows, source, rank, bill = archive(case, draw, sizes)
        assert digest == source and rank == ranks[max(ranks)]
        windows = {}
        for nominal in sorted({r['nominal'] for r in rows}):
            stats = aggregate([r for r in rows if r['nominal'] == nominal])
            print_totals(f'{case} {nominal} draw {draw}', stats)
            windows[str(nominal)] = stats
        result['schedules'][str(draw)] = windows
        if draw == 0:
            result['primary'] = dict(aggregate(rows), lifecycle=bill)
            print('Fused B', *(bill['fused_B'][k] for k in ARMS))
    if receipts is not None:
        run = read(receipts/(case+'.json'))
        assert run['source_sha256'] == digest
        assert run['split_packets'] == records, (case, zlib.ZLIB_RUNTIME_VERSION, run['zlib'])
        for draw, schedule in run['schedules'].items():
            for row in schedule['rows']:
                split(row, sizes[row['pool']], ranks)
            if 'primary' in run:
                assert schedule['windows'] == result['schedules'][draw]
        if 'primary' in run:
            assert run['primary'] == result['primary']
        print('Verified split packet hashes and reported rank extents against replay', case)
    return result


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('enable Python assertions')
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('raw', type=Path, nargs='?', help='verified/raw/smollm3')
    parser.add_argument('--nested', type=Path)
    parser.add_argument('--receipts', type=Path)
    parser.add_argument('--case', choices=CASES, action='append')
    parser.add_argument('--write', type=Path)
    args = parser.parse_args()
    fixture()
    if args.raw or args.nested:
        print('Repricing archived calls using independently rebuilt split packets')
        cases = args.case or (CASES if args.nested else CASES[:-1])
        result = dict(scope='Archived decisions with independently recomputed split packets',
                      zlib=zlib.ZLIB_RUNTIME_VERSION, cases={})
        for c in cases:
            result['cases'][c] = projected(c, args.nested if c == 'nested' else args.raw, args.receipts)
        if set(CASES[:-1]) <= set(cases):
            six = combined([result['cases'][c]['primary'] for c in CASES[:-1]])
            result['six_separate'] = six
            print('Fused B, six separate', *(six['fused_B'][k] for k in ARMS))
            if args.receipts is not None:
                assert six == read(args.receipts/'six-separate.json')
        if args.write:
            args.write.write_text(json.dumps(result, sort_keys=True, indent=2, allow_nan=False)+'\n')
