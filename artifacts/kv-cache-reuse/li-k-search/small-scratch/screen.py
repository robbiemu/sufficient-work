"""Replay the frozen compact policy on an explicitly pinned equal-schema native capture."""
import argparse
import gc
import hashlib
import json
from pathlib import Path
import tracemalloc

import numpy as np

from compact import Compact, Kernel, Unsupported
from upstream import DIM, HERE, LEAF, LINE, PRIOR, T, block_summary, prior_panel, previous as p, replay, wire

ARMS=('cap','chord','quadratic')
KINDS=p.KINDS
ALICE='a38914dea61295c3566d3a8ab1ba8b0f50c1c34d4e88c43fe05cee9730560686'
SOURCES=('plan.md','compact.py','projection.c','screen.py','upstream.py')


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def save(path,contents):
    path=Path(path)
    temp=path.with_suffix('.tmp')
    temp.write_text(json.dumps(contents,sort_keys=True,indent=2,allow_nan=False)+'\n')
    temp.replace(path)


def known_bounds(source,hi,norm,seed):
    others=np.setdiff1d(np.flatnonzero(source.seen),seed)
    return [list(p.gains(others,hi[:,h],norm)) for h in (0,1)]


def common_storage(reader,source,lo,hi,caps,ranks,store,norm,number):
    arrays={'raw_native_dot_table_B':source.dots.nbytes,'original_K_seen_bitmap_B':source.seen.nbytes,
            'retained_lower_upper_tick_tables_B':lo.nbytes+hi.nbytes,'native_support_cap_tickets_B':caps.nbytes,
            'raw_support_bound_current_and_coarse_B':reader.upper.nbytes+reader.initial.nbytes,
            'low_plane_paid_bitmap_B':reader.paid.nbytes,'probe_order_IDs_B':ranks.nbytes,
            'original_V_staging_capacity_B':store.staged.nbytes,'original_V_seen_bitmap_B':store.seen.nbytes,
            'block_support_vectors_B':sum(a.nbytes for block in reader.end for a in block),
            'prepaid_decoded_index_payload_B':LINE+sum(len(b.endpoints)+len(b.high)+len(b.low) for b in reader.blocks),
            'decoded_norms_B':0 if norm is None else norm.nbytes}
    return {'named_common_buffers_B':arrays,'sum_named_common_buffers_B':sum(arrays.values()),
            'native_exp_cache_entries':number.point.cache_info().currsize,
            'native_exp_factor_interval_count':8*256}


def cold(arm,kind,packet,layout,summary,keys,values,query,norm_wire,layer,n,kernel,trace):
    gc.collect()
    if trace:
        tracemalloc.start()
    try:
        try:
            reader,source,maximum,num,seed,ranks,lo,hi,qexp,opening=p.stage(
                packet,layout,16,keys,query,layer,n,use_marks=False)
            caps=p.ticket_bounds(num,reader.upper,maximum)[1]
        except (IndexError,AssertionError,OverflowError) as err:
            raise Unsupported('frozen compact native-grid, dot or exponential guard failed') from err
        pool=reader.pool
        initial_seen=np.flatnonzero(source.seen)
        store=p.Values(values)
        store.buy(seed)
        norm,unit=(p.compact_norms(norm_wire,store.staged[pool:]) if kind=='RMS_value' else (None,None))
        seed_stats=[p.acc(seed,lo[:,h],hi[:,h],norm) for h in (0,1)]
        full_stats=[p.acc(initial_seen,lo[:,h],hi[:,h],norm) for h in (0,1)]
        known=known_bounds(source,hi,norm,seed)
        if arm=='cap':
            initial_unknown=np.flatnonzero(~source.seen[:pool])
            cap_totals=[p.independent_caps(initial_unknown,caps[:,h],norm,False)[:2] for h in (0,1)]
            compact=None
        else:
            compact=Compact(arm,reader,maximum,qexp,summary,caps,source.seen,source.dots,norm,kernel)
        result=[None,None]
        initial_bounds=[]
        def check(h,count):
            if compact is None:
                u,s=cap_totals[h]
            else:
                b=compact.bounds(h)
                u,s=b[0],b[1] if len(b)>1 else 0
            if not count:
                initial_bounds.append([u,s])
            a,extra=known[h]
            if not (p.passes(kind,seed_stats[h],u+a,s+extra) or p.passes(kind,full_stats[h],u,s)):
                return
            answer,_=p.final_prefix(kind,(u,s),seed,source.seen,source.dots[:,h],lo[:,h],hi[:,h],norm,count)
            if answer is None:
                raise ArithmeticError('full and prefix checkpoints disagree')
            ids,info=answer
            info['unknown_mass_bound_at_checkpoint']=u
            info['unknown_norm_mass_bound_at_checkpoint']=s
            result[h]=[ids,info,None]
        for h in (0,1):
            check(h,0)
        for count,selected in enumerate(ranks,1):
            if all(z is not None for z in result):
                break
            i=int(selected)
            source.buy(i)
            try:
                lo[i:i+1],hi[i:i+1]=p.ticket_bounds(num,source.dots[i:i+1],maximum)
            except (IndexError,AssertionError,OverflowError) as err:
                raise Unsupported('frozen purchased native score cannot be enclosed') from err
            factor=int(norm[i]) if norm is not None else 0
            for h in (0,1):
                if result[h] is not None:
                    continue
                low,up=int(lo[i,h]),int(hi[i,h])
                full_stats[h].add(low,up,factor)
                known[h][0]+=up;known[h][1]+=up*factor
                if compact is None:
                    cap=int(caps[i,h]);cap_totals[h][0]-=cap;cap_totals[h][1]-=cap*factor
                else:
                    compact.remove(i,h,int(source.dots[i,h]))
                check(h,count)
        if any(z is None for z in result):
            raise ArithmeticError('complete retention failed')
        for h,(keep,info,_) in enumerate(result):
            store.buy(keep)
            words=p.issue(store.staged,keep,lo[:,h])
            result[h][2]=words
            info['FP32_sha256']=p.digest(words.tobytes())
            info['FP32_words_little_endian_hex']=words.tobytes().hex()
        ids_K,ids_V=np.flatnonzero(source.seen),np.flatnonzero(store.seen)
        ledger={'globally_packed_fine_index_B':opening['base_code_B'],'spectral_summary_B':summary.size if compact else 0,
                'value_norm_metadata_B':len(norm_wire) if norm is not None else 0,
                'original_K_B':len(ids_K)*p.ROW_BYTES,'original_V_B':len(ids_V)*p.ROW_BYTES,'external_tape_B':0}
        trace_result=tracemalloc.get_traced_memory() if trace else None
        info={'arm':arm,'criterion':kind,'opening':opening,'charged_sources':ledger,'cold_source_index_B':sum(ledger.values()),
              'head_results':[z[1] for z in result], 'retained_ID_union_sha256':p.digest_ids(ids_V),
              'bought_K_ID_sha256':p.digest_ids(ids_K),'bought_original_K_rows':len(ids_K),'bought_original_V_rows':len(ids_V),
              'initial_unopened_bounds_by_head':initial_bounds,'norm_common_divisor':unit,
              'common_scratch':common_storage(reader,source,lo,hi,caps,ranks,store,norm,num),
              'compact_private_scratch':None if compact is None else compact.bill(),
              'whole_cold_query_tracemalloc_live_peak_B':trace_result}
        # The following hashes and dense observer are after both outputs have been fixed.
        info['postdecision_original_K_words_in_ID_order_sha256']=p.digest(keys[ids_K].tobytes())
        info['postdecision_original_V_words_in_ID_order_sha256']=p.digest(store.staged[ids_V].tobytes())
        return info,[(z[0],z[2]) for z in result],(reader.grid,qexp,tuple(map(int,maximum)))
    finally:
        if trace:
            tracemalloc.stop()


def observe(keys,values,query,geometry,answers,norm_wire,pool):
    grid,qgrid,maximum=geometry
    q=p.integers(query,qgrid)
    raw=p.integers(keys,grid)
    if int(np.abs(raw).max())*int(np.abs(q).sum(axis=1).max()) >= 1<<63:
        raise Unsupported('dense observer dot overflow')
    dense=raw @ q.T
    assert np.array_equal(dense.max(axis=0),maximum)
    lows,ups=p.ticket_bounds(p.Tickets(grid+qgrid),dense,maximum)
    audits=p.dense_audits(values,lows,ups)
    norms,_=p.compact_norms(norm_wire,values[pool:])
    for item,returned in answers:
        for h,(keep,words) in enumerate(returned):
            omitted=np.ones(len(keys),dtype=bool);omitted[keep]=False
            info=item['head_results'][h]
            u=sum(map(int,ups[omitted,h])); a=sum(map(int,lows[keep,h]))
            assert u<=info['unopened_upper_ticks'] and a==info['retained_lower_ticks']
            assert np.array_equal(words,p.issue(values,keep,lows[:,h]))
            info['dense_omitted_upper_ticks']=u
            if item['criterion']=='RMS_value':
                weighted=sum(int(w)*int(s) for w,s in zip(ups[omitted,h],norms[omitted]))
                assert weighted<=info['unopened_upper_weight_times_norm']
                info['dense_omitted_upper_weight_times_norm']=weighted
            info['dense_original_RMS_error_upper_times_1e8']=p.audit_result(audits[h],words,item['criterion'])


def controls(rows,old,full,legacy):
    for item,_ in rows:
        k=item['criterion']; found=full['criteria'][k]
        comp={'frozen_eager_fine_B':old['criteria'][k]['eager']['best_global_eager_index_and_KV_B'],
              'raw_full_K_selected_V_B':found['cold_raw_score_index_and_KV_B'],
              'compressed_full_K_selected_V_B':found['cold_whole_packed_K_plus_norm_and_V_B']}
        cap=next(r for r,_ in rows if r['criterion']==k and r['arm']=='cap')
        comp['matched_no_mark_per_key_caps_B']=cap['cold_source_index_B']
        if legacy is not None:
            historic=next(v for v in legacy['modes'] if not v['mark_stage'])['results']
            baseline=historic['cap'][k]
            assert cap['cold_source_index_B']==baseline['cold_including_external_tape_B']
            assert cap['bought_K_ID_sha256']==baseline['bought_K_ID_sha256'] and cap['retained_ID_union_sha256']==baseline['bought_V_ID_sha256']
            for a,b in zip(cap['head_results'],baseline['heads']):
                assert (a['FP32_sha256'],a['retained_ID_order_sha256'],a['additional_K_probes'])==(b['FP32_sha256'],b['retained_ID_order_sha256'],b['additional_K_probes'])
            previous=historic['moment'][k]
            comp['prior_32_bin_no_mark_per_key_B']=previous['cold_including_external_tape_B']
            item['prior_32_bin_table_active_reads_B']=sum(h['materialized_knot_table_active_row_reads_B'] for h in previous['heads'])
            item['prior_32_bin_table_capacity_B']=2*(item['opening']['fine_lines']*4)*(2+32)*8
        item['controls']=comp
        item['source_savings_vs_control_B']={name:v-item['cold_source_index_B'] for name,v in comp.items()}


def run(args):
    if not __debug__:
        raise RuntimeError('the frozen comparator requires enabled arithmetic assertions')
    layer=args.layer; capture=args.capture;expected=args.manifest_sha256
    replay.MANIFEST=expected
    source=prior_panel.validate(capture,expected,layer)
    baseline=args.baseline_dir or args.output_dir/'baselines'
    prior_panel.baselines(capture,expected,source,layer,baseline)
    data,_=replay.load(capture,layer)
    old=p.json_input(f'adaptive-{layer:02}.json',baseline)['result']['calls']
    full=p.json_input(f'allkeys-{layer:02}.json',baseline)['result']['calls']
    legacy=None
    if expected==ALICE:
        legacy=p.json_input(f'incremental-{layer:02}.json',PRIOR)
        assert legacy['capture_sha256']==source
    writer=p.Writer();staging=p.SealSource(data['key_words'])
    extras=[];norms=[];calls=[];kernel=Kernel()
    for j,pos in enumerate(data['query_positions']):
        n=int(pos)+1; keys=data['key_words'][:n];values=data['value_words'][:n]
        while writer.n<n:
            count=len(writer.blocks); writer.append(staging)
            if len(writer.blocks)!=count:
                extras.append(block_summary(staging.buffer,writer.blocks[-1],16))
                norms.append(p.low_grid_words(values[count*LEAF:(count+1)*LEAF]))
        if args.only_rows and n!=args.only_rows:
            continue
        packet=p.Packets(writer);layout=packet.layout();summary=wire(16,extras);norm_wire=b''.join(norms)
        answers=[];geometry=None
        for kind in KINDS:
            for arm in ARMS:
                info,returned,this_geometry=cold(arm,kind,packet,layout,summary,keys,values,data['query_words'][j],norm_wire,layer,n,kernel,args.trace)
                assert geometry is None or geometry==this_geometry
                geometry=this_geometry;answers.append((info,returned))
        observe(keys,values,data['query_words'][j],geometry,answers,norm_wire,len(writer.blocks)*LEAF)
        controls(answers,old[j],full[j],legacy['calls'][j] if legacy is not None else None)
        calls.append({'rows':n,'pool':len(writer.blocks)*LEAF,'results':[a for a,_ in answers],
                      'spectral_wire_sha256':p.digest(summary.header+summary.means+summary.radii),
                      'value_norm_wire_sha256':p.digest(norm_wire),'fixed_query_B':data['query_words'][j].nbytes,
                      'fixed_FP32_return_B':2*4*DIM})
        print(f'layer {layer}, {n} rows, both issuers and all three arms verified',flush=True)
    hashes={f:sha(HERE/f) for f in SOURCES}
    return {'capture_manifest_sha256':expected,'capture_layer_sha256':source,'layer':layer,'calls':calls,
            'source_digests':hashes,'baseline_file_sha256':{k:sha(baseline/f'{k}-{layer:02}.json') for k in ('progressive','adaptive','allkeys')},
            'prior_32_bin_file_sha256':sha(PRIOR/f'incremental-{layer:02}.json') if legacy is not None else None}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--capture',required=True,type=Path)
    parser.add_argument('--manifest-sha256',required=True)
    parser.add_argument('--baseline-dir',type=Path)
    parser.add_argument('--layer',required=True,type=int,choices=(0,13,27))
    parser.add_argument('--output-dir',required=True,type=Path)
    parser.add_argument('--only-rows',type=int,choices=(4097,4098,16385,16386))
    parser.add_argument('--trace',action='store_true',help='trace all Python-managed call allocations through issuance')
    args=parser.parse_args()
    args.output_dir.mkdir(parents=True,exist_ok=True)
    suffix=f'-{args.only_rows}' if args.only_rows else ''
    label='profile' if args.trace else 'receipt'
    save(args.output_dir/f'{label}-{args.layer:02}{suffix}.json',run(args))
