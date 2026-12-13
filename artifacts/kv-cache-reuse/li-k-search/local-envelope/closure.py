"""Fixed first-level tapes, coordinate-cell controls and paid native mass closure."""
from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np

from geometry import DIM, LEAF, LINE, Packed, aligned, build, integers, leaf_order, native_grid, square_sums
from replay import HERE, MANIFEST, ROW_BYTES, TICKETS, TicketGrid, load, mark_bill, prepare, sha
from weights import upper_code, weight_units

def digest(data):
    return hashlib.sha256(data).hexdigest()


def digest_ids(ids):
    return digest(np.asarray(ids,dtype='<u4').tobytes())


def low_grid_words(words):
    grid = native_grid(words)
    vi = integers(words,grid)
    energies = square_sums(vi,1)
    codes = np.fromiter((upper_code(int(e) << (2*(grid+133))) for e in energies),'<u2')
    return aligned(codes.tobytes())


def fixed_marks(layer,n,pool):
    def mark(i):
        key = f'local-envelope-v1/{layer}/{n}/{i}'.encode('ascii')
        return (int.from_bytes(hashlib.sha256(key).digest()[:8],'big') >> 11) + 1
    return np.fromiter((mark(i) for i in range(pool)),'i8')


def actual_ticket(i, h, key_words, grid, q, maximum, numeric):
    row = integers(key_words[i],grid)
    gap = int(maximum[h]) - int(row @ q[h])
    assert gap >= 0
    low = TICKETS if gap == 0 else numeric.floor(gap)
    return low,min(TICKETS,low+1)


def run_marks(words,values,q,grid,maximum,numeric,pool,cap_lo,cap_hi,known_dots,seen,marks,tau,fields):
    proposed = np.flatnonzero((marks[:,None] <= cap_lo[:pool]//tau).any(axis=1))
    # The actual row weights are acquired only at proposed addresses. The first
    # search has staged exact dots at all addresses in seen.
    new = proposed[~seen[proposed]]
    exact_lo, exact_hi = cap_lo[proposed].copy(),cap_hi[proposed].copy()
    dots=known_dots[proposed].copy()
    if len(new):
        fresh_dots = integers(words[new],grid) @ q.T
        loc = np.searchsorted(proposed,new)
        dots[loc]=fresh_dots
        exact_lo[loc],exact_hi[loc] = numeric.bounds(fresh_dots,maximum)
    decisions = marks[proposed,None] <= exact_lo//tau
    hit_lists=[proposed[decisions[:,h]] for h in range(len(q))]
    shared_hits=proposed[decisions.any(axis=1)]
    retained=np.concatenate((shared_hits,np.arange(pool,len(words))))
    value_digest=digest(values[retained].astype('<u2').tobytes())
    keys= int(seen.sum()) + len(new)
    updated=cap_hi.copy()
    updated[proposed]=exact_hi
    known_lower=np.zeros_like(cap_lo)
    known_lower[seen]=cap_lo[seen]
    known_lower[proposed]=exact_lo
    omission=[]
    for h in range(len(q)):
        missing=np.ones(len(words),dtype=bool)
        missing[retained]=False
        u=sum(map(int,updated[missing,h]))
        z=sum(map(int,known_lower[retained,h]))
        omission.append({'unopened_upper_ticks':u,'retained_lower_ticks':z,
                         'fraction_upper':u/(z+u),'passes_one_fortieth':39*u<=z})
    return hit_lists,{'threshold':tau,'pool_proposals':len(proposed),'extra_original_keys':len(new),
            'bought_original_keys':keys, 'bought_original_values':len(retained),
            'pool_hits_by_head':[len(x) for x in hit_lists], 'distinct_pool_hits':len(shared_hits),
            'ID_sha256_by_head':[digest_ids(x) for x in hit_lists], 'value_words_sha256':value_digest,
            'exact_original_dot_sha256_by_head':[digest(dots[decisions[:,h],h].astype('<i8').tobytes()) for h in range(len(q))],
            'source_index_B':fields+ROW_BYTES*(keys+len(retained)), 'shared_retained_missing_mass':omission}


def initial_retained(tail,lo,hi,norm):
    a=[int(v) for v in lo[tail]]
    r=[int(v) for v in norm[tail]]
    delta=[int(t)-w for t,w in zip(hi[tail],a)]
    return (sum(a),sum(delta),sum(w*s for w,s in zip(a,r)),
            sum(w*s*s for w,s in zip(a,r)),sum(e*s for e,s in zip(delta,r)))


def truncate_head(words,grid,q,maximum,numeric,seen,caplo,caphi,norm,pool,h):
    n=len(words)
    tail=np.arange(pool,n)
    caps=caphi[:,h]
    order=np.argsort(-caps[:pool],kind='stable')
    a,opened_error,sa,sa2,opened_error_s=initial_retained(tail,caplo[:,h],caps,norm)
    u=sum(map(int,caps[:pool]))
    us=sum(int(v)*int(s) for v,s in zip(caps[:pool],norm[:pool]))
    outputs={}
    observed_lo=caplo[:,h].copy()
    nx=0
    while True:
        e=u+opened_error
        b=us+opened_error_s
        if a>0:
            tests={'mass_1_over_40':39*u<=a,
                   'RMS_mass':512*e<=a,
                   'RMS_value':e<=a and sa2>0 and
                       (500*129*(a*b+e*sa))**2 <= (23*128)**2*a**3*sa2}
            for kind,passes in tests.items():
                if passes and kind not in outputs:
                    outputs[kind]={'new_pool_retained':nx,'a_ticks':a,'unopened_upper_ticks':u,
                        'full_error_upper_ticks':e,'remaining_error_norm_product_units':b,
                        'retained_lower_norm_sum_units':sa,'retained_lower_norm_square_sum_units2':sa2}
        if len(outputs)==3:
            break
        assert nx<pool, 'complete original pool must pass these native tests'
        i=int(order[nx]); nx+=1
        previous=int(caps[i])
        if seen[i]:
            lo,hi=int(caplo[i,h]),previous
        else:
            lo,hi=actual_ticket(i,h,words,grid,q,maximum,numeric)
        assert hi<=previous
        observed_lo[i]=lo
        s=int(norm[i]); err=hi-lo
        u-=previous;us-=previous*s
        a+=lo;opened_error+=err;sa+=lo*s;sa2+=lo*s*s;opened_error_s+=err*s
    return order,observed_lo,outputs


def fp_units(word):
    e,f=divmod(int(word)&0x7fffffff,1<<23)
    val=((1<<23)+f)<<(e-1) if e else f
    return -val if int(word)>>31 else val


def nearest_word(numerator,denominator):
    """Exact nearby-word midpoint test, including subnormal values and even ties."""
    target=abs(numerator)<<149
    lo,hi=0,0x7f7f0000  # Largest finite BF16 value as a positive FP32 word.
    assert target<=denominator*fp_units(hi)
    while lo<hi:
        middle=(lo+hi+1)//2
        if denominator*fp_units(middle)<=target:
            lo=middle
        else:
            hi=middle-1
    if lo<0x7f7f0000:
        midpoint=denominator*(fp_units(lo)+fp_units(lo+1))
        lo+=2*target>midpoint or (2*target==midpoint and (lo&1)==1)
    return lo | (1<<31) if numerator<0 and lo else lo


def issue(values,rows,lower):
    acquired=values[rows]
    grid=native_grid(acquired)
    vi=integers(acquired,grid)
    ticks=lower[rows].astype(object)
    numerator=ticks @ vi
    denominator=int(sum(ticks)) << max(0,-grid)
    return np.fromiter((nearest_word(int(a)<<max(0,grid),denominator) for a in numerator),'<u4')


class DenseAudit:
    """Observer sees original dense words only after the reader has decided its rows."""
    def __init__(self,values,lower,upper):
        grid=native_grid(values)
        vi=integers(values,grid)
        vscale=1<<(grid+149)
        self.low=sum(map(int,lower))
        self.spread=sum(map(int,upper-lower))
        self.numer=[int(t)*vscale for t in lower.astype(object) @ vi]
        self.energy=sum(int(w)*int(e) for w,e in zip(lower,square_sums(vi,1)))*vscale**2
        self.vmax=[int(t)*vscale for t in np.abs(vi).max(axis=0)]

    def check(self,words):
        x=[fp_units(w) for w in words]
        r2=sum((abs(a-self.low*y)+self.spread*(v+abs(y)))**2
               for a,y,v in zip(self.numer,x,self.vmax))
        den=self.low*self.energy
        assert den>0 and 400*r2<=den
        ceil=math.isqrt((r2*10**16)//den)
        ceil+=(ceil*ceil*den<r2*10**16)
        return {'normalized_error_upper_times_1e8':ceil, 'FP32_word_sha256':digest(words.tobytes())}


def score_index_set(pool_words):
    for layout in ('time','cluster'):
        permutation,_=leaf_order(integers(pool_words,native_grid(pool_words)),layout)
        for bits in (0,2,4):
            packed=build(pool_words,permutation,bits,layout)
            yield f'{layout}-{bits}',packed
            if bits:
                subset={k:v for k,v in packed.buffers.items() if k not in ('radius_shifts','radii')}
                yield f'{layout}-{bits}-cell',Packed(subset)


def run(root,layer):
    data,capsha=load(root,layer)
    out={'layer':layer,'capture_sha256':capsha,'calls':[]}
    previous_pool=None
    for j,pos in enumerate(data['query_positions']):
        n=int(pos)+1;pool=(n-64)//LEAF*LEAF
        words,values=data['key_words'][:n],data['value_words'][:n]
        if pool!=previous_pool:
            indices=dict(score_index_set(words[:pool]));previous_pool=pool
        query=data['query_words'][j];qgrid=native_grid(query);q=integers(query,qgrid)
        marks=fixed_marks(layer,n,pool)
        norm_wire=low_grid_words(values)
        norm=np.array([weight_units(c) for c in np.frombuffer(norm_wire,'<u2',count=n)],dtype=object)
        call={'rows':n,'pool':pool,'q_input_B':query.nbytes,'shared_native_heads':len(q),
              'floor_tick_denominator':TICKETS,'external_packed_53bit_tape_B':((pool*53+LINE*8-1)//(LINE*8))*LINE,
              'example_marks_sha256':digest(marks.astype('<u8').tobytes()),
              'value_norm_wire_sha256':digest(norm_wire),'value_norm_B':len(norm_wire),'variants':{}}
        audit=None
        for name,index in indices.items():
            grid,upper,effective,seen,maximum,prep=prepare(words,q,index,pool)
            if audit is None:
                numeric=TicketGrid(qgrid+grid)
            caplo,caphi=numeric.bounds(effective,maximum)
            fields=sum(index.sizes().values())
            executed=[]
            for tau in (1,8):
                hits,details=run_marks(words,values,q,grid,maximum,numeric,pool,caplo,caphi,effective,seen,marks,tau,fields)
                executed.append((hits,details))
            walks=[truncate_head(words,grid,q,maximum,numeric,seen,caplo,caphi,norm,pool,h) for h in range(len(q))]
            # Everything above this line is computed through the allowed summary and original-row accesses.
            dense=integers(words,grid) @ q.T
            assert np.array_equal(maximum,dense.max(axis=0)) and np.all(upper>=dense[:pool])
            if audit is None:
                dense_lo,dense_hi=numeric.bounds(dense,maximum)
                audit=[DenseAudit(values,dense_lo[:,h],dense_hi[:,h]) for h in range(len(q))]
            assert np.all(caphi>=dense_hi) and np.all(caplo>=dense_lo)
            for hs,detail in executed:
                tau=detail['threshold']
                for h,hit in enumerate(hs):
                    direct=np.flatnonzero(marks<=dense_lo[:pool,h]//tau)
                    assert np.array_equal(hit,direct)
                assert detail['exact_original_dot_sha256_by_head']==[digest(dense[hs[h],h].astype('<i8').tobytes()) for h in range(len(q))]
            result={'summary_B':fields,'wire_sha256':index.digest(),'max_prep':prep,'original_keys_after_max':int(seen.sum()),
                    'fixed_tape':[d for _,d in executed], 'closure':{}}
            if name.endswith('-cell'):
                result['expectations']=[mark_bill(pool,seen,fields,dense_lo,caplo,tau) for tau in (1,8)]
            for kind in ('mass_1_over_40','RMS_mass','RMS_value'):
                keep=seen.copy()*False
                heads=[]
                for h,(order,weights,stops) in enumerate(walks):
                    state=stops[kind].copy()
                    ids=np.concatenate((order[:state['new_pool_retained']],np.arange(pool,n)))
                    assert np.array_equal(weights[ids],dense_lo[ids,h])
                    keep[ids]=True
                    state['source_ID_sha256']=digest_ids(ids)
                    if kind.startswith('RMS'):
                        state.update(audit[h].check(issue(values,ids,weights)))
                    heads.append(state)
                k=int((seen|keep).sum());v=int(keep.sum());scalar=len(norm_wire) if kind=='RMS_value' else 0
                result['closure'][kind]={'heads':heads,'raw_keys':k,'raw_values':v,'norm_B':scalar,
                                        'source_index_B':fields+scalar+ROW_BYTES*(k+v)}
            call['variants'][name]=result
        out['calls'].append(call)
    return out


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--capture',type=Path,default=HERE.parent/'native-screen'/'capture')
    p.add_argument('--layer',type=int,choices=(0,13,27),required=True)
    p.add_argument('--output',type=Path,required=True)
    a=p.parse_args()
    receipt={'followup_plan_sha256':sha(HERE/'followup-plan.md'),'script_sha256':sha(Path(__file__)),
             'geometry_sha256':sha(HERE/'geometry.py'),'replay_sha256':sha(HERE/'replay.py'),
             'manifest_sha256':MANIFEST,'result':run(a.capture,a.layer)}
    a.output.write_text(json.dumps(receipt,sort_keys=True,indent=2,allow_nan=False)+'\n')
