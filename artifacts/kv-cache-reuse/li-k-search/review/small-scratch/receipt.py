"""Summarize independently checked artifacts, quantitative scope and subject identities."""
from hashlib import sha256
import json
from pathlib import Path


HERE=Path(__file__).resolve().parent
SEARCH=HERE.parents[1]


def read(path):
    return json.loads(path.read_text())


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def assemble():
    comparisons=read(HERE/'comparisons.json')
    panels={}
    for name,out in comparisons.items():
        calls=[c for layer in (0,13,27) for c in read(HERE/f'{name}-{layer:02}.json')['calls']]
        streams=[r for layer in (0,13,27) for r in read(HERE/f'states-{name}-{layer:02}.json')['streams']]
        results=[r for c in calls for r in c['results']]
        all_heads=[h for result in results for h in result['heads']]
        assert len(calls)==12 and len(results)==72 and len(all_heads)==144 and len(streams)==96
        tables={}
        for kind in ('mass_1_over_40','RMS_value'):
            q=out['cold_totals']['quadratic/'+kind]
            cap=out['cold_totals']['cap/'+kind]['sum_B']
            chord=out['cold_totals']['chord/'+kind]['sum_B']
            compared=q['savings_by_control_B']
            long=[r for c in calls if c['pool']==16256 for r in c['results'] if (r['criterion'],r['arm'])==(kind,'quadratic')]
            assert len(long)==6
            tables[kind]={
                'cold_sums_B':{'matched_caps':cap,'previous_32_bins':q['sum_B']+compared['prior_32_bin_no_mark_per_key_B'],
                               'chord':chord,'quadratic':q['sum_B'],'seven_format_full_K':q['sum_B']+compared['strong_whole_K_selected_V_B']},
                'quadratic_strict_wins':q['strict_wins_over_all'],'quadratic_initial_single_heads':q['issued_initial_heads'],
                'quadratic_joint_initial_calls':q['joint_initial_calls'],'quadratic_max_original_RMS_x1e8':q['maximum_original_RMS_x1e8'],
                'quadratic_ordinary_gate_heads':q['ordinary_gate_heads'],'quadratic_full_spill_wins':q['wins_after_full_named_private_spill'],
                'quadratic_long_peak_named_B':[min(r['private']['peak_named_B'] for r in long),max(r['private']['peak_named_B'] for r in long)],
                'quadratic_long_logical_named_B':[min(r['private']['logical_named_traffic_B'] for r in long),max(r['private']['logical_named_traffic_B'] for r in long)]}
        panels[name]={
            'cold_calls':len(results),'head_vectors':len(all_heads),'original_FP32_words_verified':128*len(all_heads),
            'direct_checks':out['checks'],'compact_policy_head_streams':len(streams),
            'packed_row_initializations_including_paid_zero_slots':sum(r['row_count'] for r in streams),
            'packed_block_field_vectors':sum(r['block_records'] for r in streams),
            'exact_global_checkpoint_bounds':sum(r['checkpoints'] for r in streams),'criteria':tables}
    memory=[read(HERE/f'allocation-{l:02}.json') for l in (0,13,27)]
    vals=[r for piece in memory for r in piece['numpy_allocation_rows']]
    assert len(vals)==72 and all(m['all_traced_and_untraced_decisions_byte_identical'] for m in memory)
    delta=max(abs(r['subject_peak_B']-r['observed_peak_B']) for r in vals)
    return {
        'input_files_sha256':digest(HERE/'inputs.sha256'),
        'frozen_author_manifest_sha256':digest(SEARCH/'small-scratch/SHA256SUMS'),
        'frozen_policy_sha256':digest(SEARCH/'small-scratch/policy.sha256'),
        'frozen_transfer_result_manifest_sha256':digest(SEARCH/'small-scratch-native/RESULTS-SHA256SUMS'),
        'frozen_transfer_complete_manifest_sha256':digest(SEARCH/'small-scratch-native/SHA256SUMS'),
        'prior_writer_review_manifest_sha256':digest(HERE.parent/'aggregate-mass/SHA256SUMS'),
        'strong_key_review_manifest_sha256':digest(HERE.parent/'key-codecs/SHA256SUMS'),
        'panels':panels, 'alice_allocation_repeat':{'traced_separate_cold_calls':len(vals),'largest_absolute_peak_difference_B':delta,
            'fresh_full_process_RSS_KiB':[m['observed_fresh_process_peak_RSS_KiB'] for m in memory],
            'quadratic_peak_minmax_B':{k:[min(r['observed_peak_B'] for r in vals if (r['arm'],r['criterion'])==('quadratic',k)),
                                       max(r['observed_peak_B'] for r in vals if (r['arm'],r['criterion'])==('quadratic',k))]
                                    for k in ('mass_1_over_40','RMS_value')}},
        'isolated_backing_port_calls':sum(len(p['calls']) for p in read(HERE/'ports.json')),
        'arithmetic_and_boundary_receipt_sha256':digest(HERE/'boundaries.json')}


if __name__=='__main__':
    print(json.dumps(assemble(),indent=2,sort_keys=True))
