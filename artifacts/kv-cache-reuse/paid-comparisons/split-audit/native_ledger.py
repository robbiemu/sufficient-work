"""Reprice split_pack_walk receipts from packet lengths and archived query receipts.

Run with assertions from the repository root. This checker uses no replay imports.
It audits bytes, series membership and stored decision digests. Reproducing the
packet contents and FP32 decisions themselves requires the original operands.
"""
from argparse import ArgumentParser
import gzip
import json
from pathlib import Path
import re


P = Path('artifacts/kv-cache-reuse/rolling-pilots/length-scaled-regions/paid-query')
E, D = P / 'evidence', P.parent / 'dyadic/evidence'
LENGTHS = (16384, 32768, 65536)
CASES = [f'{c}-{n}' for c in ('pg19', 'ruler') for n in LENGTHS] + ['nested']
ARMS = ('candidate_original', 'candidate_packed', 'split_original', 'split_packed')


def read(path):
    if not path.exists():
        path = path.with_name(path.name + '.gz')
    raw = path.read_bytes()
    if path.suffix == '.gz':
        raw = gzip.decompress(raw)
    return [json.loads(line) for line in raw.splitlines()] if '.jsonl' in path.name else json.loads(raw)


def align(count):
    return (count + 127) // 128 * 128


def arms(*prices):
    assert len(prices) == 4
    return dict(zip(ARMS, prices))


def packets(seals):
    previous, total = 0, 128
    sizes = {}
    for s in seals:
        m, pages, payload = s['pool'], s['pages'], s['strings_payload_B']
        assert pages > 0 and m - previous == 128 * pages and s['headers_zlib_B'] > 0
        if s['mode'] == 1:
            assert pages % 4 == 0 and 2056 <= payload < pages * 4096 and payload % 2 == 0
        else:
            assert s['mode'] == 0 and payload == pages * 4096
        size = align(16 + s['headers_zlib_B'] + payload)
        assert size == s['packet_B'] and re.fullmatch('[a-f0-9]{64}', s['packet_sha256'])
        total += size
        assert total == s['read_B']
        sizes[m] = total
        previous = m
    return sizes


def split(row, size, ranks):
    n, m, prices = row['visible'], row['pool'], row['joint_plus_source_B']
    p = m // 128
    logical = p * 4608
    assert m == (n - 64) // 128 * 128 and row['split_logical_base_B'] == logical
    assert prices['split_packed'] == prices['split_original'] - logical + size
    assert row['norm_B'] == 128 and row['source_bits'] % 64 == 0 and row['guard'] <= .05
    assert row['issued'] == all(j is not None for j in row['stops'])
    fixed = dict(tail_B=(n-m)*256, directory_B=align(8*(p+1)), retained_id_B=0,
                 packed_directory_B=128, packets_B=size-128)
    sparse, paid = row['split_sparse_terms_B'], row['split_terms_B']
    for bill in (sparse, paid):
        assert set(bill) == set(fixed) | {'third_B', 'fine_B', 'rank_B', 'checkpoint_directory_B'}
        assert all(bill[k] == v for k, v in fixed.items())
        assert all(v >= 0 and v % 128 == 0 for v in bill.values())
        assert bill['fine_B'] <= bill['third_B'] <= m*16
        assert bill['checkpoint_directory_B'] <= align(32*p)
    assert sparse['fine_B'] == paid['fine_B'] and all(paid[k] >= v for k, v in sparse.items())
    assert prices['split_packed'] == sum(paid.values()) + row['V_B']
    # On success the fallback increment is hypothetical. On failure it is already paid.
    delta = row['split_fallback_increment_B']
    assert delta >= 0 and delta % 128 == 0
    full = prices['split_packed'] + (delta if row['issued'] else 0)
    rank = full - (sum(fixed.values()) + paid['fine_B'] + m*16 + align(32*p) + n*256)
    assert rank >= paid['rank_B'] and ranks.setdefault(m, rank) == rank
    if row['issued']:
        assert paid == sparse
    else:
        assert paid['third_B'] == m*16 and paid['checkpoint_directory_B'] == align(32*p)
        assert paid['rank_B'] == rank and row['V_B'] == n*256
    sparse_v = full - delta - sum(sparse.values())
    assert sparse_v % 256 == 0 and (n-m+1)*256 <= sparse_v <= row['V_B']


def aggregate(rows):
    def stat(f):
        return {k: f([r['joint_plus_source_B'][k] for r in rows]) for k in ARMS}
    dense = [r for r in rows if not r['issued']]
    margins = [r['joint_plus_source_B']['split_packed'] - r['joint_plus_source_B']['candidate_packed']
               for r in rows]
    return dict(calls=len(rows), dense=len(dense),
                p95_B=stat(lambda xs: sorted(xs)[-1-len(xs)//20]),
                query_including_norm_B=stat(lambda xs: sum(xs) + 128*len(xs)),
                dense_query_including_norm_B={k: sum(r['joint_plus_source_B'][k]+128 for r in dense)
                                              for k in ARMS},
                packed_candidate_wins=sum(x > 0 for x in margins),
                packed_candidate_ties=margins.count(0))


def dirty(lengths):
    # Once for every newly occupied line. Twice more for an old partial line
    # that must be read and overwritten at the following seal.
    return align(lengths[-1]) + 256 * sum(n % 128 != 0 for n in lengths[:-1])


def writers(pools, n, phases, rank, added_split, alias):
    m, count = pools[-1], len(pools)
    pages = [a//128 for a in pools]
    p = pages[-1]
    norm = 128 * (2*count-1)
    split_wire = m*68 + rank
    split_dirs = [8*(u+1) for u in pages], [32*u for u in pages]
    split_write = (2*n-pools[0])*256 + split_wire + sum(map(dirty, split_dirs)) + norm
    split_res = (2*n-m)*256 + split_wire + sum(align(x[-1]) for x in split_dirs) + 128
    # For these lengths the only merge is the transition from width 4 to 8.
    small = [u for u in pools if u < 16384]
    merge = 2*4*small[-1]*phases if small and m >= 16384 else 0
    nodes = (4 if m < 16384 else 2)*m*phases
    bank = 33024 + phases*2688
    ball = [4*u for u in pages]
    candidate_write = 512*n + 68*m + nodes + merge + bank*(count+1) + dirty(ball) + 2*norm
    candidate_res = 512*n + 68*m + nodes + bank + align(ball[-1]) + 256
    a = {}
    if alias:
        a = dict(alias_directory_read_B=128*(len(small)-1), alias_directory_write_B=128*len(small),
                 ball_read_B=(align(4*(small[-1]//128)) + 128*sum((u//128) % 32 != 0 for u in small[:-1])),
                 base_read_B=33024*len(small), first_read_B=32*small[-1], rail_read_B=4*small[-1],
                 segment_write_B=alias-128, source_descriptor_B=128*len(small))
    s = dict(directory_write_B=count*128, prior_directory_read_B=(count-1)*128,
             packet_write_B=added_split-128, source_base_read_B=36*m, source_directory_read_B=count*128)
    fused = arms(candidate_write, candidate_write+sum(a.values()), split_write, split_write+sum(s.values()))
    return dict(candidate_companion=a, split_companion=s, split_seals=count,
                resident_B=arms(candidate_res, candidate_res+alias, split_res, split_res+added_split),
                writer_fused_B=fused, writer_unfused_B={k: x + 512*m for k, x in fused.items()})


def life(bill, stats):
    for mode in ('fused_B', 'unfused_B'):
        bill[mode] = {k: bill['writer_'+mode][k] + stats['query_including_norm_B'][k] for k in ARMS}
    return bill


def generated():
    for name, hist in read(E/'split-packing-fixture.json')['histories'].items():
        sizes, ranks = packets(hist['split_publications']), {}
        rows = hist['calls']
        for r in rows:
            split(r, sizes[r['pool']], ranks)
        stats = aggregate(rows)
        last = rows[-1]
        m = last['pool']
        alias = 33024 + 36*m + align(m//128*4) - (last['joint_plus_source_B']['candidate_original']
                - last['joint_plus_source_B']['candidate_packed'])
        bill = writers(list(sizes), last['visible'], 1, ranks[m], sizes[m], alias)
        assert stats == hist['totals'] and life(bill, stats) == hist['lifecycle'], name
        print(name, len(rows), 'calls verified')


def archive(case, draw, sizes):
    # Rebuild each placed price before taking any order statistic.
    lengths = LENGTHS if case == 'nested' else (int(case.split('-')[1]),)
    stem = D / 'walk' / f'{case}-0-{384*len(lengths)}'
    original = read(stem.with_suffix('.jsonl.gz'))
    hist = read(stem.with_suffix('.json'))
    extents, rows = {}, []
    for j, length in enumerate(lengths):
        if draw and length != 16384:
            continue
        if length == 16384:
            packets_in = read(E/f'packed/{case}.json.gz')
            for x in packets_in['extents']:
                extents[x['pool']] = x['read_B']
            paid = read(E/f'redraw/{case}-{draw}.jsonl.gz' if draw else E/f'short/{case}.jsonl.gz')
            packed = read(E/f'redraw-packed/{case}-{draw}.jsonl.gz') if draw else packets_in['live']
        else:
            paid = read(D/f'source/{case}-source-{384*j}-{384*(j+1)}.jsonl.gz')
        assert len(paid) == 384
        for i, s in enumerate(paid):
            n = length-447+i
            m = (n-64)//128*128
            b = original[384*j+i]
            assert b['visible'] == n and b['pool'] == m and b['offset'] == s['offset'] == i
            if length == 16384:
                bits, joint, baseline = s['bits'], s['joint'], s['split']
                change = 33024 + 36*m + align(4*(m//128)) - extents[m]
                assert packed[i]['joint'] == joint-change
                assert packed[i]['priced'] == s['priced']-change
                assert packed[i]['tape'] == s['tape'] and packed[i]['output'] == s['output']
            else:
                bits, joint, baseline = s['deferred_bits'], b['joint_B'], b['split_joint_B']
                change = 0
            price = joint + align(bits//8)
            assert price == s.get('priced', s.get('deferred_joint_B'))
            if draw:
                detail = dict(tape_sha256=s['tape'], output_sha256=s['output'], guard=s['guard'],
                              stops=s['stops'], reached=s['checks'])
            else:
                assert baseline == b['split_joint_B'] and b['V_B'] == b['split_V_B']
                assert s['issued'] == b['issued']
                stops = [int(x) if x != '-' else None for x in b['levels'].split('/')]
                detail = dict(tape_sha256=b['mark_sha256'], output_sha256=b['output_sha256'],
                              guard=b['guard'], stops=stops, reached=b['reached'], V_B=b['V_B'])
            prices = arms(price, price-change, baseline, baseline-36*m+sizes[m])
            rows.append(dict(nominal=length, visible=n, offset=i, pool=m, norm_B=128,
                             issued=bool(s['issued']), source_bits=bits, joint_plus_source_B=prices, **detail))
    last = original[-1]
    m = last['pool']
    p = m // 128
    rank = hist['split']['sealed_resident_B'] - 68*m - align(8*(p+1)) - align(32*p)
    bill = writers(list(sizes), last['visible'], 4*len(lengths), rank, sizes[m], max(extents.values(), default=0))
    for model in ('fused_B', 'unfused_B'):
        assert bill['writer_'+model]['candidate_original'] == hist['dyadic'][model]
        assert bill['writer_'+model]['split_original'] == hist['split'][model]
    if not draw:
        old = read(E/'layout.json')['lifecycle'][case]
        check = life(bill, aggregate(rows))
        for k in ('fused_B', 'unfused_B', 'resident_B'):
            assert check[k]['candidate_packed'] == old[k] and check[k]['split_original'] == old['split_'+k]
    return rows, hist['source'], rank, bill


def print_totals(name, total):
    prices = total['p95_B']
    margin = prices['split_packed']-prices['candidate_packed']
    print(name, 'p95', *(prices[k] for k in ARMS), 'packed margin', margin,
          'wins', total['packed_candidate_wins'], 'ties', total['packed_candidate_ties'], 'dense', total['dense'])


def native(folder, case, offsets, redraws):
    result = read(folder/(case+'.json'))
    lengths = LENGTHS if case == 'nested' else (int(case.split('-')[1]),)
    assert result['case'] == case
    sizes, ranks = packets(result['split_packets']), {}
    assert list(sizes) == list(range(lengths[0]-512, lengths[-1], 128))
    draws = (0, 1, 2) if redraws and lengths[0] == 16384 else (0,)
    assert set(result['schedules']) == {str(i) for i in draws}
    primary = None
    for draw in draws:
        schedule = result['schedules'][str(draw)]
        rows, source, rank, bill = archive(case, draw, sizes)
        assert source == result['source_sha256']
        if offsets is not None:
            rows = [r for r in rows if r['offset'] in offsets]
        assert len(schedule['rows']) == len(rows)
        for expected, row in zip(rows, schedule['rows']):
            for k, v in expected.items():
                assert row[k] == v, (case, draw, row['nominal'], row['offset'], k, row[k], v)
            split(row, sizes[row['pool']], ranks)
        windows = {str(i): aggregate([r for r in rows if r['nominal'] == i]) for i in sorted({r['nominal'] for r in rows})}
        assert windows == schedule['windows']
        for length, window in windows.items():
            print_totals(f'{case} {length} draw {draw}', window)
        if draw == 0 and offsets is None:
            assert ranks[max(sizes)] == rank
            stats = aggregate(rows)
            primary = dict(stats, lifecycle=bill)
            assert primary == result['primary']
            print(case, 'fused', *(bill['fused_B'][k] for k in ARMS))
        elif offsets is not None:
            assert 'primary' not in result
    return primary


def combined(histories):
    bills = [x['lifecycle'] for x in histories]
    out = dict(calls=sum(x['calls'] for x in histories))
    for field in ('writer_fused_B', 'writer_unfused_B', 'fused_B', 'unfused_B', 'query_including_norm_B'):
        parts = histories if field == 'query_including_norm_B' else bills
        out[field] = {k: sum(x[field][k] for x in parts) for k in ARMS}
    return out


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('enable Python assertions')
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('folder', nargs='?', type=Path, help='split_pack_walk JSON or JSON.gz directory')
    parser.add_argument('--redraws', action='store_true')
    parser.add_argument('--case', choices=CASES, action='append')
    parser.add_argument('--offsets', type=int, nargs='+', choices=range(384), metavar='OFFSET')
    args = parser.parse_args()
    generated()
    if args.folder:
        if args.offsets is not None:
            print('Partial replay. All percentiles below use the supplied subset only.')
        reports = {case: native(args.folder, case, args.offsets, args.redraws) for case in args.case or CASES}
        if args.offsets is None and set(CASES[:-1]) <= set(reports):
            six = combined([reports[c] for c in CASES[:-1]])
            assert six == read(args.folder/'six-separate.json')
            print('six separate fused', *(six['fused_B'][k] for k in ARMS))
