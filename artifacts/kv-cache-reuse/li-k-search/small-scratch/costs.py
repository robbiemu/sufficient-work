"""Join frozen decisions with Alice-only control, publication and full-call profiling receipts."""
import argparse
import json
from pathlib import Path
from hashlib import sha256
import platform

ROOT=Path(__file__).resolve().parent
PARENT=ROOT.parent
CODECS=PARENT/'review'/'root-aggregate-controls'/'alice-only-codecs.json'
CODEC_SHA='bc4732d4a1cad7530cfc4b49d1856446d191b485f9f5c0e558cb169a7777afb7'
KINDS=('mass_1_over_40','RMS_value')
ARMS=('cap','chord','quadratic')
SCHEDULES=('two_requested_pool_prefixes','every_seal')


def load(path):
    return json.loads(path.read_text())


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def save(path,obj):
    path.write_text(json.dumps(obj,sort_keys=True,indent=2,allow_nan=False)+'\n')


def collect_profiles(profile_dir,output):
    rows=[]
    for layer in (0,13,27):
        main=load(ROOT/f'receipt-{layer:02}.json')
        prof=load(profile_dir/f'profile-{layer:02}.json')
        for ca,cb in zip(main['calls'],prof['calls'],strict=True):
            assert ca['rows']==cb['rows']
            for ra,rb in zip(ca['results'],cb['results'],strict=True):
                field='whole_cold_query_tracemalloc_live_peak_B'
                assert ra[field] is None
                live,peak=rb[field]
                rows.append({'layer':layer,'rows':ca['rows'],'arm':ra['arm'],'criterion':ra['criterion'],
                             'live_at_issue_B':live,'peak_through_issue_B':peak,
                             'named_common_buffers_B':ra['common_scratch']['sum_named_common_buffers_B']})
                rb[field]=None
        assert main==prof
    save(output,{'python':platform.python_version(),'numpy_profile_includes_allocations_tracked_by_tracemalloc':True,
                 'profiled_after_inputs_writers_and_before_dense_audit':True,'all_decisions_source_bytes_and_outputs_identical':True,
                 'cold_calls':rows})


def scratch(record,prior):
    if not record:
        return {'private_materialized_logical_B':0}
    traffic=record['private_accesses'];reads=traffic['reads_B'];writes=traffic['writes_B']
    packed=('packed_row_proxy_baseline','packed_block_state','expanded_exp_table')
    encoded=sum(reads.get(key,0)+writes.get(key,0) for key in packed)
    # The packed field input/output payloads are counted once in the materialized model.
    # Explicit bytes()/slice marshalling, if spilled too, adds one temp fill and read per payload.
    marshalled=2*encoded
    # Operation-level all-spill sensitivity for C's working sums and four-coordinate tile.
    # Each (row,coordinate,head) MAC has one 64-bit v read, one sums read and one sums write.
    # Every eight-row tile initializes all sums, loads v into local words once per column and
    # finally reads all sums for the output. These are additional to already-counted outer arrays.
    pool=record['packed_rows_B']//(2*17)
    c_local=pool*128*2*3*8 + (pool//8)*128*2*8 + 2*pool*2*8
    logical=traffic['logical_total_B']
    return {'private_materialized_logical_B':logical,'packed_state_and_exp_access_B':encoded,
            'explicit_field_marshalling_fill_plus_read_if_spilled_B':marshalled,
            'C_tile_local_all_scalar_accesses_if_spilled_B':c_local,
            'private_logical_plus_field_marshalling_and_C_local_spill_B':logical+marshalled+c_local,
            'private_packed_payload_peak_upper_B':record['private_buffer_peak_including_fused_tile_upper_B'],
            'private_incremental_loop_and_state_B':record['persistent_private_payload_B'],
            'prior_32_bin_row_table_capacity_B':prior}


def compute(profile):
    assert digest(CODECS)==CODEC_SHA
    better={(r['layer'],r['rows']):r for r in load(CODECS)['calls']}
    mem={(r['layer'],r['rows'],r['criterion'],r['arm']):r for r in profile['cold_calls']}
    rows=[];publication=[];writer=[]
    for layer in (0,13,27):
        receipt=load(ROOT/f'receipt-{layer:02}.json')
        old=load(PARENT/'aggregate-mass'/f'writer-{layer:02}.json')
        prior=load(PARENT/'aggregate-mass'/f'receipt-{layer:02}.json')
        assert old['source_sha256']==receipt['capture_layer_sha256']==prior['capture_sha256']
        for c,oldcall in zip(receipt['calls'],prior['calls'],strict=True):
            n=c['rows'];strong=better[layer,n]
            art=next(a for a in oldcall['arms'] if a['cells']==16)
            assert c['spectral_wire_sha256']==art['moment_wire']['sha256'] and c['value_norm_wire_sha256']==art['value_norm_wire_sha256']
            for kind in KINDS:
                for r in (r for r in c['results'] if r['criterion']==kind):
                    comp=dict(r['controls']);separate=strong['comparisons'][kind]
                    assert comp['compressed_full_K_selected_V_B']==separate['old_full_K_plus_selected_V_B']
                    comp['seven_transform_full_K_selected_V_B']=separate['new_full_K_plus_selected_V_B']
                    costs=scratch(r['compact_private_scratch'],r['prior_32_bin_table_capacity_B'])
                    cold=r['cold_source_index_B']
                    relevant=[v for k,v in comp.items() if k!='matched_no_mark_per_key_caps_B' or r['arm']!='cap']
                    strongest=min(relevant)
                    rows.append({'layer':layer,'rows':n,'pool':c['pool'],'criterion':kind,'arm':r['arm'],
                                 'cold_B':cold,'controls_B':comp,'cold_difference_vs_each_B':{k:v-cold for k,v in comp.items()},
                                 'strictly_beats_all_controls':cold<strongest,'minimum_control_margin_B':strongest-cold,
                                 'bought_K_rows':r['bought_original_K_rows'],'bought_V_rows':r['bought_original_V_rows'],
                                 'dense_original_RMS_error_upper_times_1e8':[h['dense_original_RMS_error_upper_times_1e8'] for h in r['head_results']],
                                 'private_scratch':costs,'old_32_bin_active_row_reads_B':r['prior_32_bin_table_active_reads_B'],
                                 'source_plus_private_materialized_accesses_B':cold+costs['private_materialized_logical_B'],
                                 'full_query_Python_traced_peak_B':mem[layer,n,kind,r['arm']]['peak_through_issue_B'],
                                 'named_common_buffers_B':r['common_scratch']['sum_named_common_buffers_B']})
        fixed={k:old[k] for k in ('original_BF16_K_and_V_append_B_common_all_methods','raw_fine_writer',
                  'spectral_extra_cumulative_publication_reads_writes_B','optional_value_norm_source_plus_publish_B',
                  'spectral_two_dense_integer_matmuls_MAcc_per_seal','spectral_dense_integer_matmuls_MAcc_through_last_prefix',
                  'block_summary_max_traced_temporary_B_excluding_prepaid_source_and_input_packet','global_fine_publication_extra_by_schedule_B')}
        fixed['layer']=layer;fixed['frozen_writer_receipt_sha256']=digest(PARENT/'aggregate-mass'/f'writer-{layer:02}.json')
        writer.append(fixed)
        for kind in KINDS:
            original=old['query_and_publication'][kind]
            for schedule in SCHEDULES:
                candidates={}
                for arm in ARMS:
                    analogous='no_mark_per_key_caps' if arm=='cap' else 'no_mark_per_key_spectrum'
                    pub=original[analogous]['schedules'][schedule]['index_build_reads_writes_B']
                    cold=sum(t['cold_B'] for t in rows if (t['layer'],t['criterion'],t['arm'])==(layer,kind,arm))
                    candidates[arm]={'build_B':pub,'four_cold_B':cold,'build_plus_four_queries_B':pub+cold}
                for label in ('frozen_fine_closure','raw_allK_selectV','compressed_allK_selectV','no_mark_per_key_spectrum'):
                    v=original[label]
                    candidates[label]={'build_B':v['schedules'][schedule]['index_build_reads_writes_B'],
                                       'four_cold_B':v['four_cold_queries_B'],'build_plus_four_queries_B':v['schedules'][schedule]['four_queries_plus_index_build_B']}
                frames=[v for (l,_),v in better.items() if l==layer]
                # Selected whole-K frames are rebuilt at each of the four distinct requested lengths.
                # Candidate-transform read/write work used to choose the smallest is outside this optimistic build charge.
                pub=sum(c['codec']['publication_original_K_read_B']+c['codec']['publication_selected_frame_write_B'] for c in frames)
                pub+=fixed['optional_value_norm_source_plus_publish_B'] if kind=='RMS_value' else 0
                cold=sum(c['comparisons'][kind]['new_full_K_plus_selected_V_B'] for c in frames)
                candidates['seven_transform_full_K_selected_V']={'build_B':pub,'four_cold_B':cold,'build_plus_four_queries_B':pub+cold}
                publication.append({'layer':layer,'criterion':kind,'fine_snapshot_schedule':schedule,'methods':candidates})
    totals={}
    for kind in KINDS:
        totals[kind]={}
        for arm in ARMS:
            take=[t for t in rows if (t['criterion'],t['arm'])==(kind,arm)]
            totals[kind][arm]={'calls':len(take),'cold_bytes_sum':sum(t['cold_B'] for t in take),
                                'wins_all_count':sum(t['strictly_beats_all_controls'] for t in take),
                                'wins_all_layer_rows':[[t['layer'],t['rows']] for t in take if t['strictly_beats_all_controls']],
                                'strict_pairwise_wins':{k:sum(t['cold_difference_vs_each_B'][k]>0 for t in take) for k in take[0]['controls_B']},
                                'sum_pairwise_source_savings_B':{k:sum(t['cold_difference_vs_each_B'][k] for t in take) for k in take[0]['controls_B']}}
    return {'method_policy_sha256':digest(ROOT/'policy.sha256'),'primary_evidence_sha256':digest(ROOT/'primary-evidence.sha256'),
            'alice_only_seven_codec_comparator_sha256':CODEC_SHA,'cost_source_sha256':digest(Path(__file__)),
            'all_cold_comparisons':rows,'writer_by_layer':writer,'publication_and_four_requests':publication,'totals':totals}


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('--profile-dir',type=Path,help='validate and extract profiles from the three complete --trace replays')
    a.add_argument('--output-dir',type=Path,default=ROOT)
    args=a.parse_args();args.output_dir.mkdir(exist_ok=True,parents=True)
    if args.profile_dir:
        collect_profiles(args.profile_dir,args.output_dir/'memory-profiles.json')
    profiles=args.output_dir/'memory-profiles.json'
    if not profiles.exists():
        profiles=ROOT/'memory-profiles.json'
    save(args.output_dir/'costs.json',compute(load(profiles)))
