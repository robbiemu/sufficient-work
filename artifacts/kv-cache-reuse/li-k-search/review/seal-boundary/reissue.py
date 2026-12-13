"""Recompute the 4-bit checkpoint path and three full-K policies from native integers with review arithmetic."""
import argparse
from fractions import Fraction
import gc
from pathlib import Path
import sys

import numpy as np

from boundary_common import CAP_SHA, HERE, KINDS, LAYERS, METHODS, NEW, POSITIONS, SUBJECT, arrays, digest, read, write

# This is a different stopping/checkpoint implementation from the author's screen.cold and full_issuer.issue_full.
sys.path.insert(0, str(HERE.parent/'decode-workload'))
import decisions as previous
from arithmetic import ExpFloors, ids_digest
from address import open_lists
from traffic import compact_ledger, common_ledger


def subset(got,target,omit=()):
    for k,v in got.items():
        if k not in omit:
            assert target[k] == v, (k,v,target.get(k))


def run(layer, selected=NEW):
    data = arrays(layer)
    folder = SUBJECT/'results'/f'layer-{layer:02}'
    fine,full = [read(folder/m/'receipt.json')['calls'] for m in ('fine','full')]
    wires = [(folder/m/'addresses.zstreams').read_bytes() for m in ('fine','full')]
    blocks,results = {},[]
    for pos in selected:
        i = NEW.index(pos)
        n,pool = pos+1,128*((pos+1-64)//128)
        q = data['query_words'][POSITIONS.index(pos)]
        key,val = [data[k][:n] for k in ('key_words','value_words')]
        opened, geometry = [], []
        original = previous.open_stage
        original_groups = previous.sum_groups
        def record(*args):
            port = args[2]
            buy = port.read
            initial = []
            def read_rows(indices):
                ids = np.atleast_1d(indices)
                initial.extend(map(int,ids[~port.seen[ids]]))
                return buy(indices)
            port.read = read_rows
            stage = original(*args)
            opened.append((initial,stage.rank.copy()))
            return stage
        def record_groups(blocks,query,stage,exponent,observer,norms):
            groups,bounds=original_groups(blocks,query,stage,exponent,observer,norms)
            geometry.append((stage,norms,groups))
            return groups,bounds
        try:
            previous.open_stage = record
            previous.sum_groups = record_groups
            res = previous.one(key,val,q,layer,blocks)
        finally:
            previous.open_stage = original
            previous.sum_groups = original_groups
        assert len(opened) == len(geometry) == 1 and res['pool'] == pool
        initial,rank = opened[0]
        stage,native_norm,groups=geometry[0]
        cap_rows = 2*pool
        cases=[]
        for kind in KINDS:
            field = next(r for r in fine[i]['decisions'] if (r['method'],r['criterion']) == ('quadratic',kind))
            assert field['status'] == 'issued' and field['postdecision_gate_and_word_checks']
            direct = next(r for r in res['compact'] if (r['arm'],r['criterion']) == ('quadratic',kind))
            assert res['maxima'] == field['opening']['actual_max_dot']
            assert res['initial_K_rows'] == field['opening']['initial_K'] == len(initial)
            assert res['initial_K_IDs'] == field['opening']['initial_K_ID_sha256']
            assert res['initial_V_rows'] == field['opening']['initial_V'] == n-pool
            assert field['key_grid'] == res['grid'] and field['query_grid'] == res['query_grid']
            for k in ('bought_K_ID_sha256','bought_original_K_rows','bought_original_V_rows',
                      'postdecision_original_K_words_in_ID_order_sha256','postdecision_original_V_words_in_ID_order_sha256',
                      'norm_common_divisor','initial_unopened_bounds_by_head'):
                assert direct[k] == field[k], k
            assert direct['retained_ID_union_sha256'] == field['bought_V_ID_sha256']
            for k in ('spectral_summary_B','value_norm_metadata_B','original_K_B','original_V_B','external_tape_B'):
                assert direct['charged_sources'][k] == field['sources'][k]
            assert field['sources']['spectral_summary_B'] == 128+2*pool+128*((pool//128+63)//64)
            assert field['sources']['value_norm_metadata_B'] == (2*pool if kind == KINDS[1] else 0)
            addresses = open_lists(field,wires[0],n)
            stop = max(h['additional_K_probes'] for h in direct['head_results'])
            assert addresses['K_first_paid_order'] == initial + list(rank[:stop])
            final_port=stage.source.clone()
            acquired=np.array(addresses['K_first_paid_order'])
            final_port.read(acquired)
            norm=native_norm if kind==KINDS[1] else None
            common=common_ledger(field,stage,final_port,acquired,norm)
            private=compact_ledger({**field,'arm':'quadratic'},pool,norm,stage.source.seen,groups,
                                   [h['additional_K_probes'] for h in direct['head_results']])
            tail = list(range(pool,n))
            selected_values = list(dict.fromkeys(tail+addresses['head0_retained_order']+addresses['head1_retained_order']))
            assert addresses['V_first_paid_order'] == selected_values
            for h,(expected,actual) in enumerate(zip(direct['head_results'],field['heads'],strict=True)):
                subset(expected,actual)
                assert direct['independent_dense_RMS_upper_x1e8'][h] <= actual['dense_original_RMS_error_upper_times_1e8']
                assert ids_digest(addresses[f'head{h}_retained_order']) == expected['retained_ID_order_sha256']
                assert expected['FP32_sha256'] == digest(bytes.fromhex(actual['FP32_words_little_endian_hex']))
            cases.append(dict(method='quadratic',criterion=kind,cold_B=field['cold_B'],
                K_rows=direct['bought_original_K_rows'],V_rows=direct['bought_original_V_rows'],
                private_scratch=private,common_scratch=common,
                checkpoints=[h['additional_K_probes']+1 for h in direct['head_results']],
                order_sha256=[h['retained_ID_order_sha256'] for h in direct['head_results']],
                FP32_sha256=[h['FP32_sha256'] for h in direct['head_results']],
                original_RMS_upper_x1e8=direct['independent_dense_RMS_upper_x1e8'],
                ordinary_fraction=[str(Fraction(h['dense_omitted_upper_ticks'],h['retained_lower_ticks']+h['dense_omitted_upper_ticks'])) for h in direct['head_results']]))
            baseline = res['controls'][kind]['full']
            for method in METHODS[2:]:
                r = next(x for x in full[i]['decisions'] if (x['method'],x['criterion']) == (method,kind))
                assert r['status'] == 'issued' and r['postdecision_gate_and_word_checks']
                assert r['decoded_full_K_rows'] == n and r['decoded_full_K_sha256'] == digest(key.tobytes())
                assert r['true_maximum'] == res['maxima'] and r['bought_V_ID_union_sha256'] == baseline['V_IDs']
                assert r['sources']['selected_original_V_B'] == baseline['V_B']
                assert r['sources']['norm_B'] == baseline['norm_B']
                addr = open_lists(r,wires[1],n)
                order = list(dict.fromkeys(tail+addr['head0_retained_order']+addr['head1_retained_order']))
                assert addr['V_first_paid_order'] == order and ids_digest(sorted(order)) == baseline['V_IDs']
                for h,(a,b) in enumerate(zip(baseline['heads'],r['heads'],strict=True)):
                    subset(a,b,('dense_omitted','dense_RMS_upper_x1e8'))
                    assert b['dense_omitted_upper_ticks'] == a['dense_omitted'] and a['dense_RMS_upper_x1e8'] <= b['dense_original_RMS_error_upper_times_1e8']
                    assert ids_digest(addr[f'head{h}_retained_order']) == a['order']
                    assert a['FP32_sha256'] == digest(bytes.fromhex(b['FP32_words_little_endian_hex']))
                cases.append(dict(method=method,criterion=kind,cold_B=r['cold_B'],K_rows=n,V_rows=baseline['V_rows'],
                    order_sha256=[h['order'] for h in baseline['heads']],FP32_sha256=[h['FP32_sha256'] for h in baseline['heads']],
                    original_RMS_upper_x1e8=[h['dense_RMS_upper_x1e8'] for h in baseline['heads']],
                    ordinary_fraction=[str(Fraction(h['dense_omitted'],h['retained_floor']+h['dense_omitted'])) for h in baseline['heads']]))
        results.append(dict(position=pos,exact_maxima=res['maxima'],checked_4bit_supports=cap_rows,
                            block_head_checkpoint_audits=res['block_head_evaluations_including_initial'],cases=cases))
        ExpFloors.factor.cache_clear()
        gc.collect()
        print(f'Checked quadratic and all three full-K methods at layer {layer} position {pos}',flush=True)
    return dict(capture_sha256=CAP_SHA,layer=layer,calls=results)


if __name__ == '__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('layer',type=int,choices=LAYERS)
    p.add_argument('--position',type=int,choices=NEW)
    p.add_argument('--output',type=Path,required=True)
    a=p.parse_args()
    write(a.output,run(a.layer,NEW if a.position is None else (a.position,)))
