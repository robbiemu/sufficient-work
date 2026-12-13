"""Rebuild compact certificates from original BF16 words on a pinned native panel."""
from __future__ import annotations

import argparse
from hashlib import sha256
import json
from pathlib import Path
import struct
import sys
import zlib

import numpy as np

from bounds import Block, audit_block
from traffic import common_ledger, compact_ledger

HERE = Path(__file__).resolve().parent
SEARCH = HERE.parents[1]
PRIOR_REVIEW = HERE.parent/'aggregate-mass'
sys.path.insert(0, str(PRIOR_REVIEW))
# An independently reviewed implementation supplies only unchanged primitives and old controls.
from arithmetic import (D, ROW, ExpFloors, block_writer, decode, digest, grid, ids_digest, issued, pad,
                        scalar_norms, sequential, summary_wire, writer_layout)
from reader import KINDS, KeyPort, Observer, Sum, open_stage, pass_test, short_prefix, stats, verify_answer
from panel_check import comparator, opening

ARMS = ('cap', 'chord', 'quadratic')
PANELS = {
    'alice': (SEARCH/'native-screen/capture', SEARCH/'small-scratch', 'alice',
              'a38914dea61295c3566d3a8ab1ba8b0f50c1c34d4e88c43fe05cee9730560686'),
    'cpython': (SEARCH/'aggregate-native/capture', SEARCH/'small-scratch-native/results', 'code',
                '41ed59bfd7f053c6d0ffc51f4ab325721513b55bb18fa70a7c66a42a6ec60bb0'),
}


def load(path):
    return json.loads(path.read_text())


def selected_frame(keys, row):
    # The separate seven-codec audit checks every candidate; here we also rebuild the actual winner.
    original = keys.astype('<u2').tobytes()
    codec = row['codec']
    assert digest(original) == codec['source_sha256']
    winner = min(codec['candidates'], key=lambda r:(r['frame_B'],r['id']))
    assert codec['selected_codec'] == winner['codec']
    if winner['id'] == 2:
        transformed = original[::2]+original[1::2]
    else:
        assert winner['id'] == 4
        transformed = b''.join(original[j::256] for j in range(256))
    compressed = zlib.compress(transformed, level=9)
    descriptor = struct.pack('<4sBBHQQQ', b'KZ01', winner['id'], 9, D, len(keys), len(original), len(compressed))
    stored = pad(descriptor)+pad(compressed)
    unpacked = zlib.decompress(stored[128:128+len(compressed)])
    pieces = 2 if winner['id'] == 2 else 256
    length = len(original)//pieces
    restored = bytearray(len(original))
    for j in range(pieces):
        restored[j::pieces] = unpacked[j*length:(j+1)*length]
    assert restored == original and digest(stored) == winner['frame_sha256']
    assert len(stored) == winner['frame_B'] == codec['selected_frame_B']
    return len(stored)


def load_capture(root, manifest, layer):
    assert digest((root/'manifest.json').read_bytes()) == manifest
    name = f'layer-{layer:02}.npz'
    meta = load(root/'manifest.json')['captures'][name]
    assert digest((root/name).read_bytes()) == meta['file_sha256']
    with np.load(root/name, allow_pickle=False) as archive:
        arrays = {k:archive[k] for k in archive.files}
    for k, vals in arrays.items():
        assert digest(vals.tobytes()) == meta['arrays'][k]['sha256']
    assert arrays['query_positions'].tolist() == [4096,4097,16384,16385]
    return arrays, meta['file_sha256']


def sum_groups(blocks, q, st, exp, obs, norms):
    expanded = ExpFloors(exp-13)
    groups = [[],[]]
    block_bounds = [[],[]]
    for g, block in enumerate(blocks):
        sl = slice(128*g,128*(g+1))
        for h in (0,1):
            active = st.source.seen[sl]
            paid = st.source.dots[sl,h]
            x = Block(block, q[h], st.maximum[h], st.raw_upper[sl,h], st.cap[sl,h],
                      active, paid, norms[sl], exp-13, expanded)
            b = x.evaluate(active, paid)
            audit_block(x, active, paid, obs.dots[sl,h], obs.hi[sl,h], norms[sl], b)
            groups[h].append(x)
            block_bounds[h].append(b)
    return groups, block_bounds


def transcript(hash_state, bounds):
    # Decimal representation handles both ordinary and norm-weighted large integers.
    hash_state.update((','.join(str(int(x)) for x in bounds.flat)+'\n').encode())


def run_call(kw, vw, qw, layer, n, subject, previous, keys_control):
    pool = D*((n-64)//D)
    assert subject['rows'] == previous['rows'] == n and subject['pool'] == previous['pool'] == pool
    assert subject['fixed_query_B'] == qw.nbytes == 512 and subject['fixed_FP32_return_B'] == 1024
    kg, qg = grid(kw), grid(qw)
    assert kg == min(grid(kw[:pool]),grid(kw[pool:]))
    ki, q = decode(kw,kg), decode(qw,qg)
    blocks = [block_writer(kw[i:i+D],ki[i:i+D]) for i in range(0,pool,D)]
    layout = writer_layout(blocks,grid(kw[:pool]))
    wire = summary_wire(blocks,16)
    assert digest(wire) == subject['spectral_wire_sha256'] == previous['summary_wire_sha256']['16']
    codes, norms, unit = scalar_norms(vw)
    assert digest(codes[:pool].tobytes()) == subject['value_norm_wire_sha256']
    native = ExpFloors(kg+qg)
    st = open_stage(blocks,16,KeyPort(kw,kg,q),native,layer,n,False)
    obs = Observer(kw,q,qg,kg,vw,native)
    assert np.array_equal(st.maximum,obs.maximum)
    assert np.all(obs.dots[:pool]<=st.raw_upper)
    groups, block_bounds = sum_groups(blocks,q,st,kg+qg,obs,norms)
    group_checks = [len(blocks)]*2
    residual_counts = {'opening_neg':0, 'opening_pos':0, 'opening_zero':0,
                       'new_neg':0, 'new_pos':0, 'new_zero':0}
    for g in range(len(blocks)):
        s = slice(g*D,(g+1)*D)
        for h in (0,1):
            p = groups[h][g].proxy
            for x in 8192*st.source.dots[s,h][st.source.seen[s]].astype(object)-p[st.source.seen[s]]:
                tag = 'neg' if x<0 else 'pos' if x>0 else 'zero'
                residual_counts['opening_'+tag] += 1
    records = {(r['criterion'],r['arm']):r for r in subject['results']}
    assert len(records) == 6
    for r in records.values():
        assert opening(r['opening'],st,layout,16) == layout['best_B']
        op = r['opening']
        assert op['base_layout'] == layout['best']
        assert op['frozen_firstlevel_source_index_B'] == layout['best_B']+ROW*(int(st.source.seen.sum())+len(st.seed))
    no_norms = np.zeros(n,dtype='i8')
    factors = {KINDS[0]: no_norms, KINDS[1]: norms}
    store = st.source.clone()
    weights = st.floor.copy()
    seed_z = {(k,h):stats(st.seed,weights[:,h],factors[k]) for k in KINDS for h in (0,1)}
    full_z = {(k,h):stats(np.flatnonzero(store.seen),weights[:,h],factors[k]) for k in KINDS for h in (0,1)}
    total = np.array([sum(x) for x in block_bounds],dtype=object)
    opening_totals = total.copy()
    stopped, kept = {}, {}
    progress = [sha256(),sha256()]
    checkpoints = [0,0]
    for step in range(len(st.rank)+1):
        if step:
            r = int(st.rank[step-1])
            assert not store.seen[r]
            store.read(r)
            g, off = divmod(r, D)
            s = slice(g*D,(g+1)*D)
            for h in (0,1):
                lo = native.floor(int(st.maximum[h])-int(store.dots[r,h]))
                weights[r,h] = lo
                for kind in KINDS:
                    full_z[kind,h].add(lo,factors[kind][r])
                if all((k,a,h) in stopped for k in KINDS for a in ARMS):
                    continue
                group = groups[h][g]
                delta = 8192*int(store.dots[r,h])-int(group.proxy[off])
                residual_counts['new_'+('neg' if delta<0 else 'pos' if delta>0 else 'zero')] += 1
                new = group.evaluate(store.seen[s],store.dots[s,h])
                audit_block(group,store.seen[s],store.dots[s,h],obs.dots[s,h],obs.hi[s,h],norms[s],new)
                total[h] += new-block_bounds[h][g]
                block_bounds[h][g] = new
                group_checks[h] += 1
        for h in (0,1):
            if all((k,a,h) in stopped for k in KINDS for a in ARMS):
                continue
            transcript(progress[h],total[h])
            checkpoints[h] += 1
            for j, arm in enumerate(ARMS):
                for kind in KINDS:
                    key = (kind,arm,h)
                    if key in stopped:
                        continue
                    rr = records[kind,arm]
                    u = int(total[h,0,j])
                    us = int(total[h,1,j]) if kind == KINDS[1] else 0
                    if step == 0:
                        assert rr['initial_unopened_bounds_by_head'][h] == [u,us]
                    seed, all_seen = seed_z[kind,h], full_z[kind,h]
                    rest = all_seen.a+all_seen.err-seed.a-seed.err
                    rest_norm = all_seen.s+all_seen.es-seed.s-seed.es
                    if not (pass_test(kind,seed,u+rest,us+rest_norm) or pass_test(kind,all_seen,u,us)):
                        continue
                    answer = short_prefix(kind,st.seed,np.flatnonzero(store.seen),store.dots[:,h],
                                          weights[:,h],factors[kind],u,us,seed,all_seen)
                    assert answer is not None
                    rh = rr['head_results'][h]
                    assert (rh['unknown_mass_bound_at_checkpoint'],rh['unknown_norm_mass_bound_at_checkpoint']) == (u,us)
                    report = verify_answer(rh,kind,h,step,answer,store.seen,store,weights[:,h],factors[kind],obs)
                    ids = answer[0]
                    issued_bytes = issued(vw[ids],weights[ids,h]).tobytes()
                    assert issued_bytes == bytes.fromhex(rh['FP32_words_little_endian_hex'])
                    assert digest(issued_bytes) == report['word_sha256']
                    omitted = np.ones(n,dtype=bool)
                    omitted[ids] = False
                    if kind == KINDS[1]:
                        assert int(obs.hi[omitted,h].astype(object) @ norms[omitted].astype(object)) == rh['dense_omitted_upper_weight_times_norm']
                        assert rh['dense_omitted_upper_weight_times_norm'] <= rh['unopened_upper_weight_times_norm']
                    else:
                        assert all(rh[field] == 0 for field in ('unopened_upper_weight_times_norm',
                            'retained_lower_weight_times_norm','retained_lower_weight_times_squared_norm',
                            'retained_rounding_times_norm'))
                    report.update({'unknown_mass':u, 'unknown_norm_mass':us, 'retained_lower':answer[1].a,
                                   'omitted_upper':answer[2], 'dense_omitted_upper':rh['dense_omitted_upper_ticks']})
                    stopped[key], kept[key] = report,ids
        if len(stopped) == 12:
            break
    assert len(stopped) == 12
    frame_size = selected_frame(kw,keys_control)
    old_pack = len(sequential(kw.astype('<u2').tobytes()))
    output = []
    for kind in KINDS:
        raw = comparator('full',kind,st,obs,norms,layout['best_B'],kw.nbytes,old_pack)
        raw.update(comparator('eager',kind,st,obs,norms,layout['best_B'],kw.nbytes,old_pack))
        assert raw == previous['controls'][kind]
        stronger = frame_size+raw['raw_allK_select_V_B']-kw.nbytes
        assert stronger == keys_control['comparisons'][kind]['new_full_K_plus_selected_V_B']
        for arm in ARMS:
            r = records[kind,arm]
            hs = [stopped[kind,arm,h] for h in (0,1)]
            stops = [x['probe'] for x in hs]
            kid = np.union1d(np.flatnonzero(st.source.seen),st.rank[:max(stops)])
            vid = np.union1d(kept[kind,arm,0],kept[kind,arm,1])
            assert np.all(store.seen[kid])
            assert (ids_digest(kid), ids_digest(vid)) == (r['bought_K_ID_sha256'],r['retained_ID_union_sha256'])
            assert digest(kw[kid].tobytes()) == r['postdecision_original_K_words_in_ID_order_sha256']
            assert digest(vw[vid].tobytes()) == r['postdecision_original_V_words_in_ID_order_sha256']
            assert (len(kid),len(vid)) == (r['bought_original_K_rows'],r['bought_original_V_rows'])
            assert r['norm_common_divisor'] == (unit if kind == KINDS[1] else None)
            bill = dict(globally_packed_fine_index_B=layout['best_B'], spectral_summary_B=0 if arm=='cap' else len(wire),
                        value_norm_metadata_B=2*pool if kind==KINDS[1] else 0,
                        original_K_B=ROW*len(kid),original_V_B=ROW*len(vid),external_tape_B=0)
            total_B = sum(bill.values())
            assert r['charged_sources'] == bill and r['cold_source_index_B'] == total_B
            old_kind = previous['sensitivity'][kind]
            compared = {'frozen_eager_fine_B':raw['frozen_eager_4bit_B'],
                        'raw_full_K_selected_V_B':raw['raw_allK_select_V_B'],
                        'compressed_full_K_selected_V_B':raw['compressed_allK_select_V_B'],
                        'matched_no_mark_per_key_caps_B':old_kind['unmarked_cap']['cold_B']}
            if 'prior_32_bin_no_mark_per_key_B' in r['controls']:
                compared['prior_32_bin_no_mark_per_key_B'] = old_kind['unmarked_moment']['cold_B']
                assert r['prior_32_bin_table_capacity_B'] == 2*pool*34*8
                assert r['prior_32_bin_table_active_reads_B'] == sum(x['active_typed_array_reads_B'] for x in old_kind['unmarked_moment']['heads'])
            assert r['controls'] == compared
            assert r['source_savings_vs_control_B'] == {c:v-total_B for c,v in compared.items()}
            compared['prior_32_bin_no_mark_per_key_B'] = old_kind['unmarked_moment']['cold_B']
            compared['strong_whole_K_selected_V_B'] = stronger
            comp_norm = norms if kind==KINDS[1] else None
            common = common_ledger(r,st,store,kid,comp_norm)
            if arm == 'cap':
                assert r['compact_private_scratch'] is None
                assert total_B == old_kind['unmarked_cap']['cold_B']
                private = None
            else:
                private = compact_ledger(r,pool,comp_norm,st.source.seen,groups,stops)
            output.append({'criterion':kind,'arm':arm,'heads':hs,'K_rows':len(kid),'V_rows':len(vid),
                           'K_IDs':ids_digest(kid),'V_IDs':ids_digest(vid),'cold_B':total_B,
                           'controls_B':compared,'common':common,'private':private})
    return {'rows':n,'pool':pool,'strict_requested_frame_B':frame_size, 'summary_wire':digest(wire),
            'initial_unknown_bounds_mass_and_norm_by_arm':opening_totals.tolist(),
            'block_head_active_set_and_dense_checks':group_checks, 'head_checkpoints':checkpoints,
            'head_checkpoint_transcript_sha256':[a.hexdigest() for a in progress],
            'paid_residual_signs_through_last_active_head':residual_counts,'results':output}


def run(panel, layer, call=None):
    cap, subj, prior_name, manifest = PANELS[panel]
    arrays, layer_sha = load_capture(cap,manifest,layer)
    data = load(subj/f'receipt-{layer:02}.json')
    previous = load(PRIOR_REVIEW/f'{prior_name}-{layer:02}.json')
    assert data['capture_layer_sha256'] == previous['layer_sha256'] == layer_sha
    assert data['capture_manifest_sha256'] == previous['manifest_sha256'] == manifest
    assert data['source_digests'] == {k:digest((SEARCH/'small-scratch'/k).read_bytes()) for k in data['source_digests']}
    path = HERE.parent/'root-aggregate-controls'/('alice-only-codecs.json' if panel=='alice' else 'full-key-codecs.json')
    frames = {(r['panel'],r['layer'],r['rows']):r for r in load(path)['calls']}
    output = []
    for j,pos in enumerate(arrays['query_positions']):
        n = int(pos)+1
        if call is not None and n != call:
            continue
        result = run_call(arrays['key_words'][:n],arrays['value_words'][:n],arrays['query_words'][j],layer,n,
                          data['calls'][j],previous['calls'][j],frames[panel,layer,n])
        output.append(result)
        print(f'{panel} layer {layer}, {n} rows, all six cold decisions and bills verified',flush=True)
    return {'panel':panel,'layer':layer,'capture_sha256':layer_sha, 'manifest_sha256':manifest,
            'receipt_sha256':digest((subj/f'receipt-{layer:02}.json').read_bytes()),'calls':output}


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--panel',choices=PANELS,required=True)
    ap.add_argument('--layer',type=int,choices=(0,13,27),required=True)
    ap.add_argument('--call',type=int)
    ap.add_argument('--output',type=Path,required=True)
    args = ap.parse_args()
    out = run(args.panel,args.layer,args.call)
    args.output.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
