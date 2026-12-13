"""Replay both layouts of both designs on the same native words, marks and reached grid."""
from argparse import ArgumentParser
from hashlib import sha256
import gzip
import json
from pathlib import Path
import zlib

import numpy as np

from split_packed import DIRECTORY, LINE, PAGE, PAGE_BYTES, SplitControl, align, restore, sc
from packed import Alias, packed_query
from short import query
from short_walk import Compiler, matched
from calibrate import BANK, OFFSETS
from deferred_replay import Encode, Forward, Record
from dyadic_index import Writer
from inputs import checksum, decode, digest, gate, iv, prior, save
from issue import K, rounded_up
from lifecycle import split_publication, trajectory
from replay_paid import phase_for, seed_for
from report import CASES, E, OLD, lines, p95, read
from terminal import DENSE_RMS_UPPER, TERMINAL_RMS_UPPER, dense, terminal

ARMS = ('candidate_original', 'candidate_packed', 'split_original', 'split_packed')


def split_output(control, view, match, r, keys, values, marks, norm):
    """Reconstruct every reached estimate and rerun the gate using just the paid rows.

    This observer reaccesses rows already staged or covered by the paid line
    union. The original split comparator grants the candidate grid and tape.
    """
    reader = control.frozen.SplitReader(view, r.q)
    ids = match.value_rows.astype(int)
    sealed = ids[ids < r.m]
    assert np.all(match.exact_rows[sealed])
    words = np.concatenate((reader.keys(sealed), keys[r.m:]))
    assert np.array_equal(ids[len(sealed):], np.arange(r.m, r.n))
    assert np.array_equal(words, keys[ids])  # audit only
    for name, actual in (('rank_B', reader.rank_lines), ('third_B', reader.third_lines),
                         ('checkpoint_directory_B', reader.locator_lines)):
        assert set(actual) <= set(match.lines[name])
    value_words = values[ids].copy()
    dots = prior.exact_dots(r.q, decode(words))
    core = (ids == 0) | (ids >= r.m)
    origins = dots[:, core].max(axis=1)
    np.testing.assert_array_equal(origins, r.origins)
    lo, hi = prior.enclose_weights(dots, origins)
    nominal = np.exp(np.ldexp((dots-origins[:, None]).astype(float), -266) / np.sqrt(128))
    vals = decode(value_words)
    output = np.zeros((4, 128), dtype='<f4')
    anchors, stops = [None]*4, [None]*4
    for (j, h, expected_ids, expected_hot, expected_first, expected_x, expected_pass) in r.events:
        assert stops[h] is None
        chosen = np.flatnonzero(match.first_entry[h] <= j)
        hot = match.first_heavy_entry[h, chosen] <= j
        first = match.first_entry[h, chosen]
        for actual, expected in ((chosen, expected_ids), (hot, expected_hot), (first, expected_first)):
            np.testing.assert_array_equal(actual, expected)
        ix = np.searchsorted(ids, chosen)
        np.testing.assert_array_equal(ids[ix], chosen)
        known = np.r_[np.flatnonzero(core), ix[hot]]
        light = vals[ix[~hot]]
        note = next(c for c in r.log['attempts'][j]['checks'] if c['head'] == h)
        if r.divisors[j] == K:
            assert not hot.any()
            x = terminal(lo[h, core], hi[h, core], vals[core], r.grid[h][j], light)
            passed, guard = True, rounded_up(TERMINAL_RMS_UPPER)
        else:
            w, tau = nominal[h, known], r.nom[h, j]
            x = ((w @ vals[known] + tau*light.sum(axis=0)) / (w.sum()+tau*len(light))).astype('<f4')
            gate.logs = prior.allocated_logs(r.levels, True)
            try:
                cert, anchors[h] = gate.check(j, (r.tlo[h], r.thi[h]), norm,
                                               (lo[h, known], hi[h, known]), vals[known], light,
                                               first[~hot], marks[chosen[~hot]], x, anchors[h])
            except (ArithmeticError, AssertionError, ValueError) as exc:
                assert note.get('unavailable') == type(exc).__name__
                passed, guard = False, None
            else:
                passed = bool(cert['passed'])
                guard = float(max(e['ratio_upper'] for e in cert['endpoints']))
        assert guard == note.get('rms_upper') and passed == expected_pass
        assert x.tobytes() == expected_x.tobytes()
        if passed:
            stops[h], output[h] = j, x
    assert stops == r.stops and all(s is not None for s in stops) == r.log['issued']
    if match.ledger['fallback']['taken']:
        assert np.array_equal(ids, np.arange(r.n)) and max(r.log['rms_upper']) == rounded_up(DENSE_RMS_UPPER)
        output = dense(r.q, words, value_words)
    assert output.tobytes() == r.output.tobytes()
    return digest(output)


def comparison(w, control, a, b, marks, cold):
    matched(a, b)
    assert a.log['traffic']['address_sha256'] == b.log['traffic']['address_sha256']
    assert a.log['random'] == b.log['random']
    q, n, m = a.q, w.n, w.m
    keys = w.k[:n]
    # Original matched split receives the same complete tape at no source cost.
    reached = [[a.nom[h, stage['level']] for stage in a.log['attempts'] if h in stage['active']]
               for h in range(4)]
    last = np.asarray([head[-1] for head in reached])
    options = dict(cold_visible=cold, threshold_lows=iv.down(last), threshold_highs=iv.up(last),
                   mark_lows=np.maximum(0., iv.down(marks)), mark_highs=np.minimum(1., iv.up(marks)),
                   reached_tau=reached, outward_grid=True, fallback=not a.log['issued'])
    baseline = sc.matched_split(q, keys, m, marks, a.origins, last, state=control.state,
                                publication_pools=[s['pool'] for s in control.state.phases], **options)
    packed, view = control.query(q, keys, marks, a.origins, last, **options)
    original, paid = baseline.ledger, packed.ledger
    assert original['V_B'] == paid['V_B'] == a.log['traffic']['V_B'] == b.log['traffic']['V_B']
    for field in ('hits', 'heavy', 'exact_rows', 'value_rows', 'first_entry', 'first_heavy_entry'):
        np.testing.assert_array_equal(getattr(baseline, field), getattr(packed, field))
    for name in baseline.lines.keys()-{'base_B'}:
        np.testing.assert_array_equal(baseline.lines[name], packed.lines[name])
    assert all(paid['sparse']['line_ids_sha256'][k] == v
               for k, v in original['sparse']['line_ids_sha256'].items() if k != 'base_B')
    assert paid['fallback']['incremental_K_B'] == original['fallback']['incremental_K_B']
    assert paid['fallback']['incremental_V_B'] == original['fallback']['incremental_V_B']
    assert paid['publication'] == original['publication'] and paid['append'] == original['append']
    output = split_output(control, view, packed, a, keys, w.v[:n], marks, w.max_v)
    assert a.log['traffic']['norm_B'] == b.log['traffic']['norm_B'] == original['norm_B'] == paid['norm_B']
    return dict(visible=n, pool=m, tape_sha256=digest(marks), output_sha256=output,
                issued=a.log['issued'], guard=max(a.log['rms_upper']), reached=len(a.events),
                stops=a.stops, norm_B=paid['norm_B'], V_B=paid['V_B'], source_bits=a.log['random']['random_bits'],
                joint_plus_source_B=dict(zip(ARMS, (a.log['joint_plus_source_B'], b.log['joint_plus_source_B'],
                                                   original['joint_B'], paid['joint_B']), strict=True)),
                split_terms_B=paid['K_terms'], split_sparse_terms_B=paid['sparse']['K_terms'],
                split_fallback_increment_B=paid['fallback']['incremental_K_B']+paid['fallback']['incremental_V_B'],
                split_logical_base_B=paid['staged_base_B'], first_entry_sha256=paid['first_entry_sha256'],
                first_heavy_entry_sha256=paid['first_heavy_entry_sha256']), original


def summary(rows):
    price = {k: [r['joint_plus_source_B'][k] for r in rows] for k in ARMS}
    return dict(calls=len(rows), dense=sum(not r['issued'] for r in rows),
                p95_B={k: p95(v) for k, v in price.items()},
                query_including_norm_B={k: sum(v)+sum(r['norm_B'] for r in rows) for k, v in price.items()},
                dense_query_including_norm_B={k: sum(x+r['norm_B'] for x, r in zip(v, rows) if not r['issued'])
                                              for k, v in price.items()},
                packed_candidate_wins=sum(a < b for a, b in zip(price['candidate_packed'], price['split_packed'])),
                packed_candidate_ties=sum(a == b for a, b in zip(price['candidate_packed'], price['split_packed'])))


def lifecycle(w, alias, c, original, totals):
    ow = w.lifecycle()
    sw = split_publication(original)
    add_c, add_s = sum(alias.bill.values()), sum(c.companion.bill.values())
    candidate_index = (33024+2688*len(w.phases)+LINE+w.m*64+512*(w.m//w.page)
                       +align(4*(w.m//w.page))+len(w.phases)*align(16*(w.m//w.width)))
    candidate = 512*w.n+candidate_index+LINE
    split = sw['sealed_resident_B']+(w.n-w.m)*256+w.n*256+LINE
    resident = [candidate, candidate+sum(map(len, alias.parts))+len(alias.directory), split,
                split+c.companion.resident()]
    result = dict(resident_B=dict(zip(ARMS, resident)), candidate_companion=dict(alias.bill),
                  split_companion=dict(c.companion.bill), split_seals=sw['seals'])
    for style in ('fused', 'unfused'):
        aw, bw = ow[style+'_B'], sw[style+'_B']
        writer = dict(zip(ARMS, [aw, aw+add_c, bw, bw+add_s]))
        result['writer_'+style+'_B'] = writer
        result[style+'_B'] = {k: writer[k]+totals['query_including_norm_B'][k] for k in ARMS}
    return result


def publish(w, alias, control, keys, values, n):
    # Same initial batch, then every seal of lifecycle.grow, with both
    # publication callbacks before the next append (also across window gaps).
    while w.n < n:
        stop = min(n, ((w.n-64)//PAGE+1)*PAGE+64) if w.n else n
        old = w.m
        w.append(keys[w.n:stop], values[w.n:stop])
        if old == w.m:
            continue
        control.publish(w.k[:w.n], w.m)
        if w.n < 16384:
            alias.publish(w)
        # Isolated audit of the new immutable packet. Queries subsequently
        # stage all packets from the actual published multi-packet directory.
        last = control.companion.seals[-1]
        size, pages = last['packet_B'], last['pages']
        directory = DIRECTORY.pack(pages, 1, size).ljust(LINE, b'\0')
        new = memoryview(control.companion.packets)[-size:]
        assert restore(directory, new) == control.state.writer.base[-pages*PAGE_BYTES:]
        del new


def native(raw, case, draws=(0,), offsets=None):
    if case == 'nested' and checksum(raw/'nested.json') != checksum(OLD/'nested.json'):
        raise ValueError('nested manifest differs from the deposited CUDA capture')
    keys, values, windows, source = trajectory(raw, case)
    assert checksum(BANK) == json.loads(BANK.with_name('calibration.json').read_bytes())['bank_sha256']
    old = lines(OLD/f'walk/{case}-0-{384*len(windows)}.jsonl.gz')
    assert source == read(OLD/f'walk/{case}-0-{384*len(windows)}.json')['source']
    targets = tuple(int(p[i]) for _, _, p in windows for i in OFFSETS)
    w = Writer(len(keys), BANK.read_bytes(), targets)
    alias, c = Alias(), SplitControl()
    cold = int(windows[0][2][0])+1
    result = dict(case=case, source_sha256=source, zlib=zlib.ZLIB_RUNTIME_VERSION, schedules={})
    sets = {draw: [] for draw in draws}
    for wi, (nominal, qs, positions) in enumerate(windows):
        short = nominal == 16384
        if short:
            source_rows = lines(E/f'short/{case}.jsonl.gz')
            candidate_archive = json.loads(gzip.decompress((E/f'packed/{case}.json.gz').read_bytes()))
            packed_rows = candidate_archive['live']
            extra = {d: lines(E/f'redraw-packed/{case}-{d}.jsonl.gz') for d in draws if d}
            extra_original = {d: lines(E/f'redraw/{case}-{d}.jsonl.gz') for d in draws if d}
        else:
            source_rows = lines(OLD/f'source/{case}-source-{384*wi}-{384*(wi+1)}.jsonl.gz')
        for off, pos in enumerate(positions):
            n = int(pos)+1
            before = len(alias.parts)
            publish(w, alias, c, keys, values, n)
            if short and len(alias.parts) != before:
                expected = candidate_archive['extents'][before]
                assert (off, w.m) == (expected['offset'], expected['pool'])
                assert sha256(alias.directory+b''.join(alias.parts)).hexdigest() == expected['sha256']
            if offsets is not None and off not in offsets:
                continue
            q, phase = decode(qs[off]), phase_for(n-1, targets)
            for draw in draws:
                if draw and not short:
                    continue
                if draw:
                    saved = extra[draw][off]
                    seed = 4_000_000_000+('pg19-16384', 'ruler-16384', 'nested').index(case)*1_000_000+draw*100_000+n
                    a = query(w, q, phase, seed=seed)
                    b = packed_query(w, alias, q, phase, seed=seed)
                    marks = np.asarray(a.tape.complete(w.m))
                    assert digest(marks) == saved['tape'] and a.log['output_sha256'] == saved['output']
                    assert a.log['joint_plus_source_B'] == extra_original[draw][off]['priced']
                    assert b.log['joint_plus_source_B'] == saved['priced']
                    base_cost = saved['split']
                else:
                    ref = Record(w, q, phase, seed_for(n))
                    completed = ref.tape.complete(w.m)
                    marks = np.asarray(completed)
                    old_row = old[384*wi+off]
                    assert old_row['visible'] == n and digest(marks) == old_row['mark_sha256']
                    assert ref.log['output_sha256'] == old_row['output_sha256']
                    enc = Compiler(w, q, phase, completed).enc if short else Encode(ref, w, phase).pack
                    wire = enc.finish()
                    stream_a, stream_b = Forward(wire), Forward(wire)
                    a = query(w, q, phase, bit_source=stream_a)
                    b = packed_query(w, alias, q, phase, bit_source=stream_b)
                    assert stream_a.pos == stream_b.pos == len(wire) and 8*len(wire) == b.log['random']['random_bits']
                    matched(ref, b)
                    s = source_rows[off]
                    assert sha256(wire).hexdigest() == s['wire' if short else 'wire_sha256']
                    assert a.log['joint_plus_source_B'] == s['priced' if short else 'deferred_joint_B']
                    assert b.log['joint_plus_source_B'] == (packed_rows[off]['priced'] if short else s['deferred_joint_B'])
                    base_cost = old_row['split_joint_B']
                row, original = comparison(w, c, a, b, marks, cold)
                assert row['joint_plus_source_B']['split_original'] == base_cost
                row.update(nominal=nominal, offset=off)
                sets[draw].append(row)
                if not draw:
                    last_original = original
            if off % 32 == 0:
                print(case, nominal, off, flush=True)
    for draw, rows in sets.items():
        if not rows:
            continue
        result['schedules'][str(draw)] = dict(rows=rows, windows={str(n): summary([r for r in rows if r['nominal'] == n])
                                                                   for n in sorted({r['nominal'] for r in rows})})
    result['split_packets'] = c.companion.seals
    if offsets is None:
        totals = summary(sets[0])
        ledger = lifecycle(w, alias, c, last_original, totals)
        saved = read(E/'layout.json')['lifecycle'][case]
        for mode in ('fused', 'unfused'):
            assert ledger[mode+'_B']['candidate_packed'] == saved[mode+'_B']
            assert ledger[mode+'_B']['split_original'] == saved['split_'+mode+'_B']
        assert ledger['resident_B']['candidate_packed'] == saved['resident_B']
        assert ledger['resident_B']['split_original'] == saved['split_resident_B']
        result['primary'] = dict(totals, lifecycle=ledger)
    return result


if __name__ == '__main__':
    p = ArgumentParser(description=__doc__)
    p.add_argument('raw', type=Path, help='directory containing separate case folders and manifests')
    p.add_argument('out', type=Path)
    p.add_argument('--nested', type=Path, help='folder containing the separately authenticated nested.npz and nested.json')
    p.add_argument('--case', choices=CASES, action='append', help='may be repeated; default is all available groups')
    p.add_argument('--redraws', action='store_true', help='add the two archived short schedules, outside primary totals')
    p.add_argument('--offsets', nargs='+', type=int, help='audit selected offsets of each window; omits lifetime totals')
    args = p.parse_args()
    cases = args.case or (CASES if args.nested else CASES[:-1])
    if 'nested' in cases and args.nested is None:
        p.error('--case nested requires --nested')
    if args.offsets is not None and any(i < 0 or i >= 384 for i in args.offsets):
        p.error('offsets must lie in 0..383')
    if args.out.exists() and args.out.is_file():
        p.error('out must be a directory')
    args.out.mkdir(parents=True, exist_ok=True)
    separate = []
    for case in cases:
        result = native(args.nested if case == 'nested' else args.raw, case,
                        (0, 1, 2) if args.redraws else (0,), args.offsets)
        save(args.out/(case+'.json'), result)
        if args.offsets is None and case != 'nested':
            separate.append(result['primary'])
    if args.offsets is None and sorted(c for c in cases if c != 'nested') == sorted(CASES[:-1]):
        fields = ('writer_fused_B', 'writer_unfused_B', 'fused_B', 'unfused_B')
        combined = {f: {k: sum(r['lifecycle'][f][k] for r in separate) for k in ARMS} for f in fields}
        combined['query_including_norm_B'] = {k: sum(r['query_including_norm_B'][k] for r in separate) for k in ARMS}
        combined['calls'] = sum(r['calls'] for r in separate)
        save(args.out/'six-separate.json', combined)
