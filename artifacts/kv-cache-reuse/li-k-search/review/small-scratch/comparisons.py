"""Check cold, spill and four-query ledgers against independent decisions and shared writer receipts."""
from collections import Counter
from fractions import Fraction
import json

from panel import ARMS, D, HERE, KINDS, PANELS, PRIOR_REVIEW, SEARCH, digest, load


def prior_cap_min(old, kind):
    earlier = [old['cells'][b]['results'][kind]['cap']['cold_B'] for b in ('4','16')]
    earlier += [old['sensitivity'][kind][p]['cold_B'] for p in ('marked_cap','unmarked_cap')]
    return min(earlier)


def spill(node, pool):
    c = node['compact_private_scratch']
    if c is None:
        return {'private_materialized_logical_B':0}
    b = c['private_accesses']
    copy_names = ('packed_row_proxy_baseline','packed_block_state','expanded_exp_table')
    moved = sum(b[direction].get(channel,0) for direction in ('reads_B','writes_B') for channel in copy_names)
    # Three local word accesses per MAC, one 4-coordinate-tile fill per eight rows, and accumulator init/final read.
    all_local = 2*D*pool*24 + (pool//8)*(D*2)*8 + 2*pool*2*8
    return {'private_materialized_logical_B':b['logical_total_B'], 'packed_state_and_exp_access_B':moved,
            'explicit_field_marshalling_fill_plus_read_if_spilled_B':2*moved,
            'C_tile_local_all_scalar_accesses_if_spilled_B':all_local,
            'private_logical_plus_field_marshalling_and_C_local_spill_B':b['logical_total_B']+2*moved+all_local,
            'private_packed_payload_peak_upper_B':c['private_buffer_peak_including_fused_tile_upper_B'],
            'private_incremental_loop_and_state_B':c['persistent_private_payload_B'],
            'prior_32_bin_row_table_capacity_B':2*pool*34*8}


def schedules(calls, layer, writer):
    g=127
    raw_ingress=2*16386*256
    raw_refetch=g*D*256
    raw_packet=g*8704+(2*g+1)*128
    spectral=g*256 + (2*g*128-256) + (2*g+1)*128
    norms=g*D*(256+2)
    assert (writer['common_raw_KV_ingress_B'],writer['fine_raw_source_B'],writer['fine_raw_packet_descriptor_publication_B'],
            writer['extra_spectral_line_reads_writes_B'],writer['optional_value_source_and_publication_B']) == (
                raw_ingress,raw_refetch,raw_packet,spectral,norms)
    assert writer['extra_spectral_two_products_MAC'] == g*2*D**3
    two = sum(z['raw_input_B']+z['published_B'] for z in writer['requested_actual_wires'])
    assert two == writer['global_snapshots_two_requested_B']
    by_schedule = {'two_requested_pool_prefixes':two,'every_seal':writer['global_snapshots_every_seal_B']}
    out = []
    for kind in KINDS:
        ns = norms if kind==KINDS[1] else 0
        caps = [next(r for r in c['results'] if (r['arm'],r['criterion'])==('cap',kind)) for c in calls]
        raw_four = sum(r['controls_B']['raw_full_K_selected_V_B'] for r in caps)
        selected_frames = sum(c['strict_requested_frame_B'] for c in calls)
        raw_K = sum(c['rows']*256 for c in calls)
        simple_frames = sum(r['controls_B']['compressed_full_K_selected_V_B'] for r in caps)-raw_four+raw_K
        for schedule, snapshots in by_schedule.items():
            base = raw_refetch+raw_packet+snapshots
            methods = {}
            for arm in ARMS:
                bills = [next(r['cold_B'] for r in c['results'] if (r['criterion'],r['arm'])==(kind,arm)) for c in calls]
                methods[arm]=(sum(bills),base+ns+(spectral if arm!='cap' else 0))
            methods.update({
                'frozen_fine_closure':(sum(r['controls_B']['frozen_eager_fine_B'] for r in caps),base+ns),
                'no_mark_per_key_spectrum':(sum(r['controls_B']['prior_32_bin_no_mark_per_key_B'] for r in caps),base+ns+spectral),
                'raw_allK_selectV':(raw_four,ns),
                'compressed_allK_selectV':(raw_four-raw_K+simple_frames,ns+raw_K+simple_frames),
                'seven_transform_full_K_selected_V':(raw_four-raw_K+selected_frames,ns+raw_K+selected_frames)})
            d={'layer':layer,'criterion':kind,'fine_snapshot_schedule':schedule,'methods':{}}
            for name,(cold,build) in methods.items():
                d['methods'][name]={'build_B':build,'four_cold_B':cold,'build_plus_four_queries_B':cold+build}
            assert d['methods']['seven_transform_full_K_selected_V']['build_plus_four_queries_B']-(
                d['methods']['raw_allK_selectV']['build_plus_four_queries_B'])==2*selected_frames
            out.append(d)
    return out


def panel(name):
    _,subj,prefix,_ = PANELS[name]
    all_writer=load(PRIOR_REVIEW/f'{prefix}-writer.json')['layers']
    if name=='alice':
        formal=load(SEARCH/'small-scratch/costs.json')
        reference = formal['all_cold_comparisons']
        mem={(r['layer'],r['rows'],r['criterion'],r['arm']):r for r in load(SEARCH/'small-scratch/memory-profiles.json')['cold_calls']}
    else:
        formal=load(SEARCH/'small-scratch-native/summary.json')
        reference = formal['calls']
    index={(r['layer'],r['rows'],r['criterion'],r['arm']):r for r in reference}
    rows=[]
    lifecycle=[]
    checks=Counter()
    for lnum,layer in enumerate((0,13,27)):
        checked=load(HERE/f'{name}-{layer:02}.json')['calls']
        prior=load(PRIOR_REVIEW/f'{prefix}-{layer:02}.json')['calls']
        receipts=load(subj/f'receipt-{layer:02}.json')['calls']
        audited=all_writer[lnum]
        assert audited['layer']==layer
        lifecycle.extend(schedules(checked,layer,audited))
        if name=='alice':
            metadata=formal['writer_by_layer'][lnum]
            assert metadata['layer']==layer and metadata['frozen_writer_receipt_sha256']==digest((SEARCH/'aggregate-mass'/f'writer-{layer:02}.json').read_bytes())
            assert metadata['raw_fine_writer']=={'descriptor_prior_reads_B':127*128,
                'descriptor_writes_B':128*128,'immutable_raw_fourbit_writes_B':127*8704,'original_K_refetch_B':127*128*256}
            assert metadata['spectral_two_dense_integer_matmuls_MAcc_per_seal']==2*128**3
            assert metadata['spectral_dense_integer_matmuls_MAcc_through_last_prefix']==audited['extra_spectral_two_products_MAC']
            assert metadata['spectral_extra_cumulative_publication_reads_writes_B']==audited['extra_spectral_line_reads_writes_B']
            assert metadata['optional_value_norm_source_plus_publish_B']==audited['optional_value_source_and_publication_B']
            assert metadata['original_BF16_K_and_V_append_B_common_all_methods']==audited['common_raw_KV_ingress_B']
            assert metadata['global_fine_publication_extra_by_schedule_B']=={
                'every_seal':audited['global_snapshots_every_seal_B'],'two_requested_pool_prefixes':audited['global_snapshots_two_requested_B']}
        for obs,old,receipt in zip(checked,prior,receipts,strict=True):
            n=obs['rows']; pool=obs['pool']
            checks.update({'direct_block_head_checks':sum(obs['block_head_active_set_and_dense_checks']),
                           'head_checkpoints':sum(obs['head_checkpoints'])})
            checks.update(obs['paid_residual_signs_through_last_active_head'])
            raw={(r['criterion'],r['arm']):r for r in receipt['results']}
            for r in obs['results']:
                kind,arm=r['criterion'],r['arm']
                key=(layer,n,kind,arm)
                ref=index[key]; original=raw[kind,arm]
                comp=dict(r['controls_B'])
                comp['best_all_prior_four_cap_policies_B']=prior_cap_min(old,kind)
                amount=r['cold_B']
                private=r['private']['logical_named_traffic_B'] if r['private'] else 0
                ax=spill(original,pool)
                assert private==ax['private_materialized_logical_B']
                dense=[h['rms_upper_x1e8'] for h in r['heads']]
                directed=[h['dense_original_RMS_error_upper_times_1e8'] for h in original['head_results']]
                assert all(x<=y for x,y in zip(dense,directed))
                assert ref['cold_B']==amount
                if name=='alice':
                    published=dict(ref['controls_B'])
                    published['strong_whole_K_selected_V_B']=published.pop('seven_transform_full_K_selected_V_B')
                    assert published==r['controls_B']
                    assert ref['private_scratch']==ax
                    assert ref['source_plus_private_materialized_accesses_B']==amount+private
                    assert ref['named_common_buffers_B']==r['common']['named_common_B']
                    assert ref['full_query_Python_traced_peak_B']==mem[key]['peak_through_issue_B']
                    assert ref['dense_original_RMS_error_upper_times_1e8']==directed
                    assert ref['old_32_bin_active_row_reads_B']==sum(h['active_typed_array_reads_B'] for h in old['sensitivity'][kind]['unmarked_moment']['heads'])
                    assert ref['bought_K_rows']==r['K_rows'] and ref['bought_V_rows']==r['V_rows']
                    assert ref['cold_difference_vs_each_B']=={k:v-amount for k,v in ref['controls_B'].items()}
                    subset=[v for k,v in published.items() if not (arm=='cap' and k=='matched_no_mark_per_key_caps_B')]
                    assert ref['minimum_control_margin_B']==min(subset)-amount
                    assert ref['strictly_beats_all_controls']==(amount<min(subset))
                else:
                    external=dict(ref['controls_B'])
                    for oldname,newname in [('best_prior_four_cap_policies_B','best_all_prior_four_cap_policies_B'),
                                            ('strong_full_K_selected_V_B','strong_whole_K_selected_V_B'),
                                            ('previous_32_bin_no_mark_B','prior_32_bin_no_mark_per_key_B')]:
                        external[newname]=external.pop(oldname)
                    assert external==comp
                    assert ref['K_rows']==r['K_rows'] and ref['V_rows']==r['V_rows']
                    assert ref['private_logical_accesses_B']==private and ref['wins']['all_listed_controls']==(amount<min(comp.values()))
                    assert ref['additional_private_capacity_upper_B']==(r['private']['peak_named_B'] if r['private'] else 0)
                    assert ref['maximum_observed_original_RMS_error_upper_times_1e8']==max(directed)
                matched=comp['matched_no_mark_per_key_caps_B']
                phi=Fraction(matched-amount,private) if private else Fraction(0)
                rows.append({'layer':layer,'rows':n,'arm':arm,'criterion':kind,'cold_B':amount,
                             'controls_B':comp,'materialized_private_B':private,
                             'beats_matched_with_all_private_backing':amount+private<matched,
                             'fraction_of_named_private_accesses_at_break_even_vs_matched':[phi.numerator,phi.denominator],
                             'passes_ordinary_gate_heads':sum(39*h['omitted_upper']<=h['retained_lower'] for h in r['heads']),
                             'initial_certificate_heads':[h for h,x in enumerate(r['heads']) if x['probe']==0],
                             'maximum_original_RMS_x1e8':max(dense)})
    if name=='alice':
        assert lifecycle==formal['publication_and_four_requests']
    else:
        table={(x['layer'],x['arm'],x['criterion'],x['schedule']):x for x in formal['four_call_publication']}
        for d in lifecycle:
            for arm in ARMS:
                m=d['methods'][arm]
                v=table[d['layer'],arm,d['criterion'],d['fine_snapshot_schedule']]
                assert v['four_query_B']==m['four_cold_B'] and v['index_publication_B']==m['build_B']
                assert v['total_B']==m['build_plus_four_queries_B']
                assert v['raw_full_K_total_B']==d['methods']['raw_allK_selectV']['build_plus_four_queries_B']
                assert v['wins_raw_full_K']==(v['total_B']<v['raw_full_K_total_B'])
    totals={}
    for kind in KINDS:
        for arm in ARMS:
            current=[r for r in rows if (r['criterion'],r['arm'])==(kind,arm)]
            wins=[(r['layer'],r['rows']) for r in current if r['cold_B']<min(r['controls_B'].values())]
            comparisons={k:sum(r['cold_B']<r['controls_B'][k] for r in current) for k in current[0]['controls_B']}
            savings={k:sum(r['controls_B'][k]-r['cold_B'] for r in current) for k in current[0]['controls_B']}
            initial=[(r['layer'],r['rows'],h) for r in current for h in r['initial_certificate_heads']]
            spill_wins=sum(r['beats_matched_with_all_private_backing'] for r in current)
            total=sum(r['cold_B'] for r in current)
            if name=='alice':
                tr=formal['totals'][kind][arm]
                assert total==tr['cold_bytes_sum'] and len(wins)==tr['wins_all_count'] and [list(x) for x in wins]==tr['wins_all_layer_rows']
                for k in tr['strict_pairwise_wins']:
                    equivalent='strong_whole_K_selected_V_B' if k=='seven_transform_full_K_selected_V_B' else k
                    assert tr['strict_pairwise_wins'][k]==comparisons[equivalent]
                    assert tr['sum_pairwise_source_savings_B'][k]==savings[equivalent]
            else:
                tr=formal['totals'][arm+'/'+kind]
                assert total==tr['sum_cold_B'] and len(wins)==tr['strict_wins_out_of_12']['all_listed_controls']
                assert tr['wins_vs_matched_if_private_arrays_spill']==spill_wins
                assert tr['ordinary_heads_out_of_24']==sum(r['passes_ordinary_gate_heads'] for r in current)
            fees=[Fraction(*r['fraction_of_named_private_accesses_at_break_even_vs_matched']) for r in current]
            totals[arm+'/'+kind]={'sum_B':total,'strict_wins_over_all':wins,'wins_by_control':comparisons,'savings_by_control_B':savings,
                'issued_initial_heads':initial,'joint_initial_calls':sum(len(r['initial_certificate_heads'])==2 for r in current),
                'ordinary_gate_heads':sum(r['passes_ordinary_gate_heads'] for r in current),
                'maximum_original_RMS_x1e8':max(r['maximum_original_RMS_x1e8'] for r in current),
                'wins_after_full_named_private_spill':spill_wins,
                'break_even_named_fraction_minmax':[[f.numerator,f.denominator] for f in (min(fees),max(fees))]}
    return {'panel':name,'checks':dict(checks),'cold_totals':totals,'four_query_schedules':lifecycle,
            'all_cold_comparisons':rows}


if __name__=='__main__':
    print(json.dumps({p:panel(p) for p in PANELS},sort_keys=True,indent=2))
