"""Reprice the exact old/new requests, closed-form writer components, every physical cold source and optional common traffic."""
import argparse
from collections import Counter
import csv
from fractions import Fraction
from pathlib import Path

from boundary_common import CAP_SHA,HERE,KINDS,LAYERS,METHODS,NEW,OLD,OLD_SHA,ROUTE,SEARCH,SUBJECT,read,write
from address import open_lists

MIX='preselected_layer_route'
PHASES={'new_32':NEW,'burst_1':NEW[:16],'burst_2':NEW[16:],
        'burst_1_pre':NEW[:8],'burst_1_post':NEW[8:16],'burst_2_pre':NEW[16:24],'burst_2_post':NEW[24:],
        'old_16_reference':OLD[2:],'combined_48':OLD[2:]+NEW}
METRICS=('build_B','cold_sum_B','build_plus_cold_B','common_original_KV_ingress_B','common_Q_and_FP32_output_B','including_common_B')


def table(path):
    with path.open(newline='') as fp:
        return list(csv.DictReader(fp))


def index(rows,keys):
    result={tuple(r[k] for k in keys):r for r in rows}
    assert len(result)==len(rows)
    return result


def append_cost(count,end,raw_name):
    pages=(count+15)//16
    return {raw_name:32768*count,'frame_write_B':end,'initial_descriptor_B':128,'descriptor_prior_read_B':128*count,
            'descriptor_write_B':128*count,'directory_line_write_B':128*count,'directory_prior_line_read_B':128*(count-pages)}


def build(method,kind,positions,extents,whole):
    n=max(positions)+1
    g,b=(n-64)//128,n//128
    if method in METHODS[:2]:
        components=append_cost(g,extents[method][g-1],'original_sealed_K_B')
        if method=='quadratic':
            components.update(initial_spectral_descriptor_B=128,spectral_descriptor_prior_reads_B=128*g,
                spectral_descriptor_writes_B=128*g,spectral_immutable_mean_writes_B=256*g,
                spectral_prior_radius_line_reads_B=128*(g-(g+63)//64),spectral_radius_line_writes_B=128*g)
    elif method=='append_complete_blocks':
        components=append_cost(b,extents[method][b-1],'original_K_refetch_B')
    elif method=='whole_prefix_seven':
        components=dict(whole_prefix_original_K_reads_B=sum(256*(p+1) for p in positions),
                        whole_prefix_selected_frame_writes_B=sum(whole[p] for p in positions))
    else:
        assert method=='raw_K'
        components={}
    if kind==KINDS[1]:
        components.update(original_V_read_for_sealed_norms_B=32768*g,immutable_norm_writes_B=256*g)
    return components


def old_prices(layer,book):
    tag=f'{layer:02}'
    eight=read(HERE.parent/'finer-cap'/f'native-{tag}.json')
    four=read(HERE.parent/'append-fine'/f'ports-{tag}.json')
    full=read(HERE.parent/'append-fine'/f'full-issuer-{tag}.json')
    frames=read(HERE.parent/'decode-workload'/f'backing-{tag}.json')
    assert full['capture']==four['capture']==frames['capture_manifest_sha256']==OLD_SHA
    cap={(r['position'],r['criterion']):r for r in eight['decisions']}
    quad={(r['position'],r['criterion']):r for r in four['calls'] if r['arm']=='quadratic'}
    other={(r['position'],r['criterion'],r['method']):r for r in full['calls']}
    assert len(cap)==len(quad)==36
    whole={r['position']:r['whole_prefix_seven']['winner']['frame_B'] for r in frames['calls'] if r['position'] in OLD[2:]}
    for pos in OLD[2:]:
        for k in KINDS:
            a,q=cap[pos,k],quad[pos,k]
            assert a['cold_B']==sum(a['sources'].values()) and q['total_B']==sum(q['bill'].values())
            book[layer,pos,k,'cap8']=a['cold_B']
            book[layer,pos,k,'quadratic']=q['total_B']
            for m in METHODS[2:]:
                book[layer,pos,k,m]=sum(other[pos,k,m]['bill'].values())
    return whole


def run(files):
    native=read(files/'native.json')
    assert native['capture']==CAP_SHA and native['old_capture']==OLD_SHA
    assert native['old_token_ids']==16400 and native['old_layer_singletons']==54
    for layer in LAYERS:
        old=native['old_overlap'][str(layer)]
        assert old['key_words']['words']==old['value_words']['words']==16400*128
        assert old['query_words']['words']==18*2*128
    rows=table(SUBJECT/'calls.csv')
    numbers=index(rows,('layer','position','criterion'))
    resources=index(table(SUBJECT/'resources.csv'),('layer','position','criterion','method'))
    assert len(numbers)==192 and len(resources)==960
    book,homes={},{}
    addresses=0
    resource_totals=Counter()
    fixed_deltas={k:Counter() for k in KINDS}
    max_ordinary = Fraction()
    max_rms = 0
    for layer in LAYERS:
        tag=f'{layer:02}'
        prior=old_prices(layer,book)
        arch=read(files/f'archive-{tag}.json')
        whole=read(files/f'whole-{tag}.json')
        extents={m:[e['end'] for e in arch['events'][m]] for m in METHODS[:3]}
        prior.update({r['position']:r['selected_frame_B'] for r in whole['frames']})
        assert len(prior)==48
        homes[layer]=extents,prior
        assert arch['common_original_ingress_B']==16583*512
        a=read(files/f'cap-{tag}.json')['calls']
        q=read(files/f'decisions-{tag}.json')['calls']
        full=read(files/f'full-{tag}.json')['calls']
        ports=index(read(files/f'quadratic-{tag}.json')['calls'],('position','criterion'))
        actual={}
        for category in ('fine','full'):
            f=SUBJECT/'results'/f'layer-{tag}'/category
            blob=(f/'addresses.zstreams').read_bytes()
            spans=[]
            for pos,case in zip(NEW,read(f/'receipt.json')['calls'],strict=True):
                n=pos+1
                g=(n-64)//128
                assert (case['position'],case['rows'],case['fine_blocks'],case['query_B'],case['FP32_output_B'])==(pos,n,g,512,1024)
                if category=='full':
                    assert (case['full_blocks'],case['V_tail_rows'],case['append_K_tail_rows'])==(n//128,n-128*g,n%128)
                else:
                    assert case['tail_rows']==n-128*g
                for r in case['decisions']:
                    assert r['status']=='issued' and r['postdecision_gate_and_word_checks']
                    assert (pos,r['criterion'],r['method']) not in actual
                    ids=open_lists(r,blob,n)
                    for ref in r['diagnostic_address_streams'].values():
                        spans.append((ref['start_B'],ref['payload_B']))
                    actual[pos,r['criterion'],r['method']]=r,ids
            at=0
            for s,size in sorted(spans):
                assert s==at
                at+=size
            assert at==len(blob)
            addresses+=len(spans)
        for pos,cap,quad,full_call in zip(NEW,a,q,full,strict=True):
            n=pos+1
            g=(n-64)//128
            b=n//128
            pool=g*128
            assert pos==cap['position']==quad['position']==full_call['position']
            assert cap['maximum']==quad['exact_maxima']
            for kind in KINDS:
                common_norm=256*g if kind==KINDS[1] else 0
                prices=numbers[str(layer),str(pos),kind]
                assert (int(prices['rows']),int(prices['fine_blocks']),int(prices['full_blocks']))==(n,g,b)
                streams={}
                for m in METHODS:
                    raw,ids=actual[pos,kind,m]
                    r=resources[str(layer),str(pos),kind,m]
                    assert r['status']=='issued'
                    if m in METHODS[:2]:
                        src=dict(fine_descriptor_B=128,fine_directory_B=128*((g+15)//16),fine_frames_B=extents[m][g-1],
                                 original_K_B=256*len(ids['K_first_paid_order']),original_V_B=256*len(ids['V_first_paid_order']),
                                 value_norm_metadata_B=common_norm,external_tape_B=0,
                                 spectral_summary_B=0 if m=='cap8' else 128+256*g+128*((g+63)//64))
                        assert int(r['source_row_cache_payload_B'])==src['original_K_B']+src['original_V_B']
                        assert int(r['largest_original_K_gather_B'])==raw['max_K_gather_payload_B']
                        assert int(r['largest_V_gather_B'])==raw['max_V_gather_payload_B']
                        if m=='cap8':
                            c=next(x for x in cap['cases'] if x['criterion']==kind)
                            assert int(r['named_common_capacity_B'])==c['common_scratch_B']
                            assert int(r['decoded_index_or_full_K_B'])==g*16896
                            assert int(r['support_coordinate_terms'])==2*128*pool
                            assert int(r['compact_private_peak_bound_B'])==int(r['compact_private_logical_accesses_B'])==0
                            resource_totals[kind,m,'terms']+=2*128*pool
                        else:
                            c=next(x for x in quad['cases'] if x['criterion']==kind and x['method']==m)
                            assert src==ports[pos,kind]['source_bill']
                            assert int(r['named_common_capacity_B'])==c['common_scratch']['named_common_B']
                            assert int(r['decoded_index_or_full_K_B'])==128+8704*g
                            private=c['private_scratch']
                            assert int(r['compact_private_peak_bound_B'])==private['peak_named_B']
                            assert int(r['compact_private_logical_accesses_B'])==private['logical_named_traffic_B']
                            resource_totals[kind,m,'private']+=private['logical_named_traffic_B']
                        assert c['cold_B']==sum(src.values()) and c['K_rows']*256==src['original_K_B'] and c['V_rows']*256==src['original_V_B']
                    else:
                        if m=='append_complete_blocks':
                            src=dict(descriptor_B=128,directory_B=128*((b+15)//16),all_immutable_frames_B=extents[m][b-1],unsealed_original_K_B=256*(n%128))
                        elif m=='whole_prefix_seven':
                            src=dict(selected_K_frame_B=prior[pos])
                        else:
                            src=dict(raw_K_B=256*n)
                        src.update(norm_B=common_norm,selected_original_V_B=256*len(ids['V_first_paid_order']))
                        assert src==next(v['sources'] for v in full_call['cases'] if (v['criterion'],v['method'])==(kind,m))
                        assert raw['named_materializations_B']==dict(materialized_decoded_K_B=256*n,int64_decoded_K_B=1024*n,
                            int64_decoded_Q_B=2048,native_two_head_dot_table_B=16*n,two_head_lower_upper_ticks_B=32*n)
                        assert int(r['decoded_index_or_full_K_B'])==256*n and int(r['source_row_cache_payload_B'])==src['selected_original_V_B']
                        assert int(r['full_issuer_integer_K_materialization_B'])==1024*n and int(r['full_issuer_dot_and_tick_tables_B'])==48*n
                        assert int(r['largest_V_gather_B'])==256*max(len(ids[k]) for k in ('head0_retained_order','head1_retained_order'))
                    streams[m]=Counter(src)
                    price=sum(src.values())
                    assert raw['sources']==src and raw['cold_B']==int(prices[m])==int(r['cold_backing_B'])==price
                    book[layer,pos,kind,m]=price
                    fractions=[]
                    rms=[]
                    for h in raw['heads']:
                        u=h['dense_omitted_upper_ticks']
                        retained=h.get('retained_lower_ticks',h.get('retained_floor'))
                        fractions.append(Fraction(u,retained+u))
                        rms.append(h['dense_original_RMS_error_upper_times_1e8'])
                    assert float(max(fractions))==float(r['max_dense_omitted_fraction_upper'])
                    assert max(rms)==int(r['max_dense_RMS_error_upper_x1e8'])
                    if kind==KINDS[0]:
                        assert max(fractions)<=Fraction(1,40)
                        max_ordinary=max(max_ordinary,*fractions)
                    else:
                        assert max(rms)<=5_000_000
                        max_rms=max(max_rms,*rms)
                for field in streams['cap8']:
                    fixed_deltas[kind][field]+=streams['cap8'][field]-streams['quadratic'][field]
    assert len(book)==1440 and addresses==3264
    curve=index(table(SUBJECT/'cumulative.csv'),('phase','layer','criterion','count'))
    life=index(table(SUBJECT/'lifecycle.csv'),('phase','layer','criterion','method'))
    ledgers=index(read(SUBJECT/'build-ledgers.json'),('phase','layer','criterion','method'))
    summary=read(SUBJECT/'summary.json')
    assert summary['capture_manifest_sha256']==CAP_SHA and summary['required_new_two_head_decisions']==960 and summary['failed_new_decisions']==[]
    summarized=index(summary['lifecycle'],('phase','layer','criterion','method'))
    assert summary['routing_by_layer']=={str(l):ROUTE[l] for l in LAYERS}
    assert len(life)==len(summarized)==378 and len(ledgers)==270 and len(curve)==1280
    windows={}
    checkpoints={k:[] for k in KINDS}
    phase_cells=0
    for phase,positions in PHASES.items():
        windows[phase]={}
        for kind in KINDS:
            for length,last in enumerate(positions,1):
                active=positions[:length]
                direct={}
                for layer in LAYERS:
                    for m in METHODS:
                        comp=build(m,kind,active,*homes[layer])
                        construct=sum(comp.values())
                        acquire=sum(book[layer,p,kind,m] for p in active)
                        plus=construct+acquire
                        ingress=512*(last+1)
                        qout=1536*length
                        direct[layer,m]=(construct,acquire,plus,ingress,qout,plus+ingress+qout)
                        if length==len(positions):
                            assert ledgers[phase,layer,kind,m]['build_ledger']==comp
                for layer in (*LAYERS,'all'):
                    line=curve[phase,str(layer),kind,str(length)]
                    assert int(line['last_position'])==last
                    for m in (*METHODS,MIX) if layer=='all' else METHODS:
                        if layer=='all':
                            costs=tuple(map(sum,zip(*(direct[l,ROUTE[l] if m==MIX else m] for l in LAYERS))))
                            direct['all',m]=costs
                        else:
                            costs=direct[layer,m]
                        assert int(line[m])==costs[2]
                        phase_cells+=1
                        if length==len(positions):
                            saved=life[phase,str(layer),kind,m]
                            candidate=summarized[phase,layer,kind,m]
                            assert last==int(saved['last_position'])==candidate['last_position'] and length==int(saved['count'])==candidate['count']
                            assert tuple(int(saved[f]) for f in METRICS)==tuple(candidate[f] for f in METRICS)==costs
                totals={m:direct['all',m][2] for m in (*METHODS,MIX)}
                best=min(METHODS,key=totals.get)
                if phase=='new_32':
                    checkpoints[kind].append(dict(count=length,position=last,best_fixed=best,route_minus_best_fixed_B=totals[MIX]-totals[best]))
                if length==len(positions):
                    windows[phase][kind]=dict(all_methods=totals,best_fixed=best,route_minus_best_fixed_B=totals[MIX]-totals[best],
                        route_minus_cap8_by_layer_B={str(l):direct[l,ROUTE[l]][2]-direct[l,'cap8'][2] for l in LAYERS},
                        cap8_source_build_cold=dict(zip(METRICS,direct['all','cap8'],strict=True)),
                        routed_source_build_cold=dict(zip(METRICS,direct['all',MIX],strict=True)))
    assert phase_cells==6720
    observed=[x for x in table(SEARCH/'finer-cap'/'heterogeneous.csv') if x['phase']=='long_sixteen' and x['descriptive_choice']=='observed_minimum_by_layer']
    assert len(observed)==2 and {x['criterion'] for x in observed}==set(KINDS)
    assert all(all(x[f'layer_{l}']==ROUTE[l] for l in LAYERS) for x in observed)
    assert all(int(x['build_plus_cold_B'])==windows['old_16_reference'][x['criterion']]['all_methods'][MIX] for x in observed)
    assert [[x['best_fixed'] for x in checkpoints[k]] for k in KINDS]==[
        ['raw_K']*3+['quadratic']*5+['cap8']*24,['raw_K']*3+['cap8']*29]
    assert all([x['route_minus_best_fixed_B']<0 for x in checkpoints[k]]==[False]*3+[True]*29 for k in KINDS)
    return dict(capture_sha256=CAP_SHA,methods=list(METHODS),route=ROUTE,checked_address_streams=addresses,
        new_cold_bills=960,old_reused_decision_receipts=480,independently_checked_cumulative_byte_totals=phase_cells,
        complete_lifecycle_rows=len(life),component_ledgers=len(ledgers),completed_resource_rows=len(resources),
        fixed_cap8_minus_quadratic_cold_source_B={k:dict(v) for k,v in fixed_deltas.items()},
        support_coordinate_head_terms={k:resource_totals[k,'cap8','terms'] for k in KINDS},
        private_logical_B={k:resource_totals[k,'quadratic','private'] for k in KINDS},
        maximum_dense_ordinary_omission_upper=str(max_ordinary),maximum_dense_RMS_upper_x1e8=max_rms,
        primary_cumulative_winners=checkpoints,periods=windows)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--files',type=Path,default=HERE)
    p.add_argument('--output',type=Path,required=True)
    a=p.parse_args()
    write(a.output,run(a.files))
