"""Separate physical deterministic closures on append-sealed local score cells."""
from __future__ import annotations

import argparse
import hashlib
import heapq
import json
import math
from pathlib import Path

import numpy as np

from closure import DenseAudit,digest_ids,fp_units,issue,low_grid_words
from geometry import DIM,LEAF,LINE,integers,native_grid,unpack_codes
from packing import Packets
from progressive import Reader,SLOTS_PER_LINE,Writer,prepare
from replay import HERE,MANIFEST,ROW_BYTES,TICKETS,TicketGrid,load,sha
from weights import weight_units

KINDS=('mass_1_over_40','RMS_mass','RMS_value')


class Values:
    def __init__(self,source):
        self.source=source;self.seen=np.zeros(len(source),dtype=bool)
        self.staged=np.empty_like(source)

    def buy(self,ids):
        fresh=ids[~self.seen[ids]]
        self.staged[fresh]=self.source[fresh];self.seen[fresh]=True


def coarse_min_fine(reader):
    out=np.empty_like(reader.upper)
    for g,(bottom,weighted,positive) in enumerate(reader.end):
        code=unpack_codes(reader.high[g],2,LEAF)
        numerator=4*(code @ weighted + positive)-3*np.abs(weighted).sum(axis=0)
        out[g*LEAF:(g+1)*LEAF]=bottom-(-numerator//16)
    return out


class FineCaps:
    """Intervals for the eager fine caps. A lower endpoint never certifies attention mass."""
    def __init__(self,reader,numeric,maxima,source,maxseen,h):
        self.reader,self.numeric,self.maxima,self.source,self.maxseen,self.h=reader,numeric,maxima,source,maxseen,h
        low_score=coarse_min_fine(reader)
        paid_slots=np.repeat(reader.paid,SLOTS_PER_LINE)
        low_score[paid_slots]=reader.upper[paid_slots]
        self.low=numeric.bounds(low_score[:,h:h+1],maxima[h:h+1])[1].ravel()
        self.high=numeric.bounds(reader.upper[:,h:h+1],maxima[h:h+1])[1].ravel()
        ids=np.flatnonzero(maxseen[:reader.pool])
        exact=numeric.bounds(source.dots[ids,h:h+1],maxima[h:h+1])[1].ravel()
        self.low[ids]=exact;self.high[ids]=exact
        assert np.all(self.low<=self.high)

    def refine(self,page):
        reader=self.reader;h=self.h
        assert not reader.paid[page]
        reader.refine(page)
        rows=np.arange(4*page,4*page+4)
        upper=self.numeric.bounds(reader.upper[rows,h:h+1],self.maxima[h:h+1])[1].ravel()
        known=self.maxseen[rows]
        upper[known]=self.high[rows[known]]
        assert np.all(self.low[rows]<=upper) and np.all(upper<=self.high[rows])
        return rows,upper


def sufficient(kind,a,opened_e,sa,sa2,opened_es,u,us):
    if a==0:return False
    if kind=='mass_1_over_40':return 39*u<=a
    e=u+opened_e
    if kind=='RMS_mass':return 512*e<=a
    # With no unopened rows, the same mass-only RMS bound applies even if
    # every positive-value row has zero lower weight (including all-zero V).
    if u==0 and 512*e<=a:return True
    b=us+opened_es
    return e<=a and sa2>0 and (500*129*(a*b+e*sa))**2 <= (23*128)**2*a**3*sa2


def one_head(kind,reader,source,values,maxseen,numeric,maxima,norm,h):
    n=len(source.words);pool=reader.pool;tail=np.arange(pool,n)
    table=FineCaps(reader,numeric,maxima,source,maxseen,h)
    low,high=table.low,table.high
    live=np.ones(pool,dtype=bool)
    ranks=[(-int(v),i) for i,v in enumerate(high)];heapq.heapify(ranks)
    gap=(high-low).reshape(-1,4).sum(axis=1)
    pages=iter(np.argsort(-gap,kind='stable'))
    weights=np.zeros(n,dtype='i8')
    tlo,thi=numeric.bounds(source.dots[tail,h:h+1],maxima[h:h+1]);tlo=tlo.ravel();thi=thi.ravel()
    weights[tail]=tlo
    a=sum(map(int,tlo));opened_e=sum(map(int,thi-tlo))
    ulo,uhi=sum(map(int,low)),sum(map(int,high))
    sa=sa2=opened_es=uslo=ushi=0
    if norm is not None:
        sa=sum(int(t)*r for t,r in zip(tlo,norm[tail]));sa2=sum(int(t)*r*r for t,r in zip(tlo,norm[tail]))
        opened_es=sum(int(t)*r for t,r in zip(thi-tlo,norm[tail]))
        uslo=sum(int(t)*r for t,r in zip(low,norm[:pool]));ushi=sum(int(t)*r for t,r in zip(high,norm[:pool]))
    retained=[];uncertain_steps=order_steps=0

    def refine(page):
        nonlocal ulo,uhi,uslo,ushi
        rows,tight=table.refine(page)
        for i,t in zip(rows,tight):
            i=int(i);t=int(t);dl=t-int(low[i]);du=t-int(high[i]);low[i]=high[i]=t
            if not live[i]:continue
            ulo+=dl;uhi+=du
            if norm is not None:uslo+=dl*norm[i];ushi+=du*norm[i]
            heapq.heappush(ranks,(-t,i))

    while not sufficient(kind,a,opened_e,sa,sa2,opened_es,uhi,ushi):
        if sufficient(kind,a,opened_e,sa,sa2,opened_es,ulo,uslo):
            # The eager decision could go either way. Refine only an unresolved page.
            page=next(int(p) for p in pages if not reader.paid[p] and gap[p]>0)
            refine(page);uncertain_steps+=1;continue
        while True:
            neg,i=heapq.heappop(ranks)
            if live[i] and -neg==int(high[i]):break
        if low[i]!=high[i]:
            refine(i//SLOTS_PER_LINE);order_steps+=1;continue
        if not source.seen[i]:source.buy(i)
        values.buy(np.array([i]))
        lower,upper=numeric.bounds(source.dots[i:i+1,h:h+1],maxima[h:h+1])
        t,ex=int(lower[0,0]),int(upper[0,0]-lower[0,0]);c=int(high[i]);assert t+ex<=c
        weights[i]=t;live[i]=False;retained.append(i);ulo-=c;uhi-=c;a+=t;opened_e+=ex
        if norm is not None:
            s=norm[i];uslo-=c*s;ushi-=c*s;sa+=t*s;sa2+=t*s*s;opened_es+=ex*s
    rows=np.concatenate((np.array(retained,dtype='i8'),tail));words=issue(values.staged,rows,weights)
    info={'pool_retained':len(retained),'retained_order_sha256':digest_ids(rows),'FP32_sha256':hashlib.sha256(words.tobytes()).hexdigest(),
          'eager_unopened_cap_lower_ticks':ulo,'sound_unopened_mass_upper_ticks':uhi,
          'retained_weight_floor_ticks':a,'retained_rounding_error_upper_ticks':opened_e,
          'uncertain_stop_line_reads':uncertain_steps,'next_row_order_line_reads':order_steps}
    if norm is not None:info.update({'unopened_cap_norm_product_upper':ushi,'retained_error_norm_product_upper':opened_es,
                            'retained_lower_norm_product':sa,'retained_lower_squared_norm_product':sa2})
    if norm is not None:
        e=uhi+opened_e;b=ushi+opened_es
        norm_gate=e<=a and sa2>0 and (500*129*(a*b+e*sa))**2 <= (23*128)**2*a**3*sa2
        if not norm_gate:
            assert uhi==0 and 512*e<=a
            info['exhausted_mass_only_RMS_fallback']=True
    return rows,words,info


def execute(kind,eager,packets,layout,raw_total,keys,values_raw,q,tail_grid,qgrid,norm_packets):
    reader=Reader(packets,q,tail_grid,eager);pool=reader.pool;n=len(keys)
    source,maximum,steps=prepare(reader,keys);maxseen=source.seen.copy()
    numeric=TicketGrid(qgrid+reader.grid);values=Values(values_raw);tail=np.arange(pool,n);values.buy(tail)
    norm=None;norm_B=0
    if kind=='RMS_value':
        # Two bytes per pool slot in 256-byte append-sealed packets. Tail native
        # values are already in the value store, including at initialization.
        norm_B=sum(map(len,norm_packets));assert norm_B==2*pool
        pc=np.frombuffer(b''.join(norm_packets),'<u2');tc=np.frombuffer(low_grid_words(values.staged[tail]),'<u2',count=len(tail))
        norm=np.array([weight_units(c) for c in np.concatenate((pc,tc))],dtype=object)
    per_head=[one_head(kind,reader,source,values,maxseen,numeric,maximum,norm,h) for h in range(len(q))]
    fields=reader.fields()+layout['occupied_index_B']-raw_total
    k,v=ROW_BYTES*int(source.seen.sum()),ROW_BYTES*int(values.seen.sum())
    keyside=fields+norm_B+k
    result={'initial_max_steps':steps,'original_keys_after_max':int(maxseen.sum()),'original_key_rows':int(source.seen.sum()),
        'original_value_rows':int(values.seen.sum()),'original_K_B':k,'original_V_B':v,'value_norm_metadata_B':norm_B,
        'source_key_ID_sha256':digest_ids(np.flatnonzero(source.seen)),'source_value_ID_sha256':digest_ids(np.flatnonzero(values.seen)),
        'all_low_lines':len(reader.paid),'bought_low_lines':int(reader.paid.sum()),'score_index_B':fields,
        'all_gate_metadata_plus_original_K_B':keyside,'cold_index_and_original_KV_B':keyside+v,
        'fixed_query_input_B':2*DIM*2,'fixed_FP32_output_B':2*DIM*4,'heads':[d for _,_,d in per_head]}
    if eager:
        diff=layout['best_global_full_index_B']-fields
        result.update({'best_global_eager_gate_plus_K_B':keyside+diff,'best_global_eager_index_and_KV_B':keyside+v+diff})
    return per_head,result,reader.grid,maximum


def audit_result(audit,words,kind):
    x=[fp_units(w) for w in words]
    residual2=sum((abs(a-audit.low*y)+audit.spread*(v+abs(y)))**2 for a,y,v in zip(audit.numer,x,audit.vmax))
    den=audit.low*audit.energy
    if den==0:
        # A zero issued vector has ||o||²/M² at most the normalized mass
        # of nonzero values by weighted Cauchy-Schwarz, also covering M=0.
        assert not any(x) and audit.low>0
        residual2,den=audit.nonzero_mass_upper,audit.low
    if kind.startswith('RMS'):assert 400*residual2<=den
    r=math.isqrt((residual2*10**16)//den);r+=(r*r*den<residual2*10**16)
    return r


def dense_audits(values,dlo,dhi):
    active=np.any((values & 0x7fff)!=0,axis=1)
    result=[]
    for h in range(dlo.shape[1]):
        audit=DenseAudit(values,dlo[:,h],dhi[:,h])
        audit.nonzero_mass_upper=sum(map(int,dhi[active,h]));result.append(audit)
    return result


def run(root,layer):
    data,file_hash=load(root,layer);writer=Writer();norm_packets=[];calls=[]
    for j,pos in enumerate(data['query_positions']):
        n=int(pos)+1;keys=data['key_words'][:n];values=data['value_words'][:n]
        while writer.n<n:
            before=len(writer.blocks);writer.append(keys)
            if len(writer.blocks)!=before:
                norm_packets.append(low_grid_words(values[before*LEAF:(before+1)*LEAF]))
        pool=len(writer.blocks)*LEAF;packets=Packets(writer);layout=packets.layout();raw=LINE+len(writer.blocks)*(512+8192)
        qwords=data['query_words'][j];qgrid=native_grid(qwords);q=integers(qwords,qgrid);tg=native_grid(keys[pool:])
        result={'rows':n,'pool':pool,'capture_K_or_V_scan_B':ROW_BYTES*n,'writer':layout,
                'optional_norm_resident_and_publish_B':sum(map(len,norm_packets)),
                'optional_norm_original_value_refetch_B':pool*ROW_BYTES,'criteria':{}}
        audits=None
        for kind in KINDS:
            variants={}
            for name,eager in (('eager',True),('lazy',False)):
                per_head,stats,g,maximum=execute(kind,eager,packets,layout,raw,keys,values,q,tg,qgrid,norm_packets)
                # The dense observer runs outside the paid query, after it returned its FP32 words.
                if audits is None:
                    true_dots=integers(keys,g) @ q.T;max_true=true_dots.max(axis=0)
                    dlo,dhi=TicketGrid(qgrid+g).bounds(true_dots,max_true)
                    audits=dense_audits(values,dlo,dhi)
                assert np.array_equal(maximum,max_true)
                for h,(rows,word,detail) in enumerate(per_head):
                    omitted=np.ones(n,dtype=bool);omitted[rows]=False
                    ulo,uhi=sum(map(int,dlo[omitted,h])),sum(map(int,dhi[omitted,h]))
                    zlo,zhi=sum(map(int,dlo[~omitted,h])),sum(map(int,dhi[~omitted,h]))
                    assert uhi<=detail['sound_unopened_mass_upper_ticks'] and zlo==detail['retained_weight_floor_ticks']
                    detail['dense_true_omitted_mass_tick_sums']=[ulo,uhi];detail['dense_retained_tick_sums']=[zlo,zhi]
                    detail['dense_true_omitted_fraction_bounds']=[ulo/(ulo+zhi),uhi/(uhi+zlo)]
                    detail['dense_original_RMS_error_upper_times_1e8']=audit_result(audits[h],word,kind)
                variants[name]=stats
            a,b=variants['eager'],variants['lazy']
            assert [(d['retained_order_sha256'],d['FP32_sha256']) for d in a['heads']]==[(d['retained_order_sha256'],d['FP32_sha256']) for d in b['heads']]
            for field in ('source_key_ID_sha256','source_value_ID_sha256','original_K_B','original_V_B','value_norm_metadata_B'):
                assert a[field]==b[field]
            result['criteria'][kind]=variants
        calls.append(result)
    return {'layer':layer,'source_sha256':file_hash,'calls':calls}


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--capture',type=Path,default=HERE.parent/'native-screen'/'capture')
    p.add_argument('--layer',type=int,choices=(0,13,27),required=True);p.add_argument('--output',type=Path,required=True)
    a=p.parse_args()
    receipt={'plan_sha256':sha(HERE/'adaptive-closure-plan.md'),'script_sha256':sha(Path(__file__)),
             'progressive_sha256':sha(HERE/'progressive.py'),'packing_sha256':sha(HERE/'packing.py'),
             'closure_sha256':sha(HERE/'closure.py'),'manifest_sha256':MANIFEST,'weight_denominator':TICKETS,
             'result':run(a.capture,a.layer)}
    a.output.write_text(json.dumps(receipt,sort_keys=True,indent=2,allow_nan=False)+'\n')
