"""Exact interpolation, finite completion, packed-width and end-to-end unsupported cases."""
from collections import Counter
from fractions import Fraction
from itertools import product
import json
from math import factorial
from pathlib import Path
import sys
from types import SimpleNamespace

import numpy as np

from bounds import F, PRICES, SCALE, T, peak, root_up, scale_linear, up
from panel import ExpFloors, SEARCH, block_writer, decode, grid

sys.path.insert(0,str(SEARCH/'small-scratch'))
import compact as subject
import screen


def exact():
    root_cases = slope_cases = derivative_cases = stationary_cases = 0
    for d in (1,2,3,19,2**128,2**208-3):
        for k in (0,1,2,7,91,2**64-1,2**137+29):
            for delta in (-2,-1,0,1,2):
                n = k*k*d+delta
                if n<0:
                    continue
                got = subject.positive_root_up(n,d)
                assert got == root_up(n,d) and got*got*d>=n
                assert got==0 or (got-1)**2*d<n
                root_cases+=1
    for c,g in product((0,1,2,3,7,2**32+1,2**64-1),(0,1,19,T-1,T)):
        if c==0 and g:
            continue
        s = subject.chord_code(g,c)
        assert s*c>=SCALE*g and (s==0 or (s-1)*c<SCALE*g)
        slope_cases+=1
        for b,e in product((0,7,T-7),(-256,-67,-13,0,1,133)):
            assert subject.quadratic_linear(b,g,c,e) == scale_linear(b,g,c,e)
            derivative_cases+=1
    cases = Counter()
    for g in range(8):
        for a in range(g+1):
            for c,b,(n,d) in product((0,1,2,13,2**63-1),(0,1,7,2**31+1),
                                      ((0,1),(1,17),(1,2),(1,1),(2,1),(5,3),(2**67+1,13))):
                aa,gg=b*a,b*g
                bend = Fraction(n*c*c,d)-(gg-aa)
                values = [(Fraction(0), 'left'),(Fraction(gg)-Fraction(n*c*c,d),'right')]
                if bend>0:
                    y=Fraction(aa,2)/bend
                    if 0<y<1:
                        values.append((aa*y-bend*y*y,'interior'))
                    if y==1:
                        cases['stationary_at_right']+=1
                value,where=max(values)
                result=up(value.numerator,value.denominator)
                assert subject.intercept(aa,gg,c,n,d)==peak(aa,gg,c,n,d)==result
                cases[where]+=1
                stationary_cases+=1
    exp_cases=0
    for e in (-190,-67,-53,-13,-1,0,3):
        ref, probe = ExpFloors(e), subject.UpperExp(e,subject.Traffic())
        for gap in (0,1,2,255,256,257,2**32+1,2**56-1,2**64-2,2**64-1):
            want = min(T,ref.floor(gap)+1)
            candidate = probe.upper(gap)
            assert want<=candidate<=T
            exp_cases+=1
        for invalid in (-1,2**64,2**64+1):
            try:
                probe.upper(invalid)
            except subject.Unsupported:
                pass
            else:
                raise AssertionError('table admitted an out-of-domain deficit')
    return {'exact_square_roots':root_cases, 'dyadic_slopes':slope_cases,'clipped_derivatives':derivative_cases,
            'quadratic_stationary_cases':stationary_cases,'winning_candidates':dict(cases),
            'exp_directed_checks':exp_cases,'rejected_table_endpoints':21}


def ceiling_witness():
    # Two rows on the native/expanded score lattice. This is an abstract remaining budget,
    # with no claim that a particular 128-row writer attains that budget.
    native = ExpFloors(-40)
    expanded = ExpFloors(-53)
    base_gap = 12*F+1
    c = F+1
    b, u, true = expanded.floor(base_gap)+1, expanded.floor(base_gap-c)+1, native.floor(12)+1
    assert true == expanded.floor(base_gap-1)+1
    s = up((u-b)*SCALE,c)
    without = 2*b+root_up(2*2*s*s,SCALE*SCALE)
    with_slack = min(2*u,without+2)
    assert without==2*true-1 and with_slack==2*true+1
    return {'expanded_exponent':-53,'native_exponent':-40,'width':c,'base_deficit':base_gap,
            'base_ticket':b,'row_cap_ticket':u,'each_original_upper_ticket':true,
            'signed_residuals':[1,1],'Q':2,'true_sum_of_directed_tickets':2*true,
            'without_ceiling_slack':without,'registered_chord_bound':with_slack}


def completions():
    # Rational exponentials allow exact enumeration without Decimal; the derivative uses a proven outward log.
    p=(-1,1,5,7); support=(1,4,9,5); maximum=6; ticket_scale=64
    cert_log=Fraction(13,32)
    assert sum(cert_log**i/factorial(i) for i in range(5))>Fraction(3,2)
    f=lambda t:ticket_scale*Fraction(2,3)**(maximum-t)
    def ticket(t):
        v=f(t)
        return min(ticket_scale,1+v.numerator//v.denominator)
    z=[min(v,maximum) for v in support]
    c=[max(0,zi-pi) for pi,zi in zip(p,z)]
    U=list(map(ticket,z)); B=[ticket(min(a,b)) for a,b in zip(z,p)]
    G=[a-b for a,b in zip(U,B)]
    A=[min(g,up((b*w*cert_log).numerator,(b*w*cert_log).denominator)) for b,g,w in zip(B,G,c)]
    S=[up(g*SCALE,w) if w else 0 for g,w in zip(G,c)]
    Q0=12
    order=(3,0,2,1)
    feasible=[x for x in product(range(-4,5),repeat=4)
              if sum(y*y for y in x)<=Q0 and all(p[i]+x[i]<=z[i] for i in range(4))]
    assert any(x[3]<0 for x in feasible) and any(x[0]>0 for x in feasible)
    result=[]
    for b in ((1,1,1,1),(0,5,2,9),(11,1,4,0)):
        W=sum(bi*gi for bi,gi in zip(b,G))
        initial_price=[Fraction(W,Q0*j) for j in PRICES]
        counts=Counter()
        start={}
        for k in range(5):
            known,remaining=order[:k],order[k:]
            true={}
            for x in feasible:
                purchased=tuple(x[i] for i in known)
                value=sum(b[i]*ticket(p[i]+x[i]) for i in remaining)
                true[purchased]=max(true.get(purchased,0),value)
            for paid,worst in true.items():
                q=Q0-sum(x*x for x in paid)
                cap=sum(b[i]*U[i] for i in remaining)
                base=sum(b[i]*B[i] for i in remaining)
                slack=sum(b[i] for i in remaining)
                slope=sum((b[i]*S[i])**2 for i in remaining)
                chord=min(cap,base+slack+root_up(q*slope,SCALE*SCALE)) if q else base
                dual=chord
                for price in initial_price if q else ():
                    n,d=price.numerator,price.denominator
                    dual=min(dual,base+slack+up(n*q,d)+sum(peak(b[i]*A[i],b[i]*G[i],c[i],n,d) for i in remaining))
                assert worst<=dual<=chord<=cap
                counts['conditional_subproblems']+=1
                counts['zero_Q']+=q==0
                counts['sharp']+=worst==dual
                counts['dual_improved_chord']+=dual<chord
                if k==0:
                    start={'attained_directed_worst':worst,'dual':dual,'chord':chord,'cap':cap}
        result.append({'multipliers':b,'opening':start,'completion_checks':dict(counts)})
    return {'true_original_ticket_law':'min(64,1+floor(64*(2/3)^(6-d)))','proxy':p,'paid_support':support,
            'maximum':maximum,'clipped_upper_dot':z,'widths':c,'opening_budget':Q0,'valid_full_completions':len(feasible),
            'deletion_order':order,'cases':result}


def storage(kernel):
    field = subject.StateLayout([1,0],True)
    store=subject.StateStore(1,field,subject.Traffic())
    last=[2**(8*w)-1 for w in field.widths]
    store.put(0,last)
    assert store.get(0)==last
    for j,v in ((0,-1),(0,2**192),(len(last)-1,last[-1]+1)):
        bad=last.copy();bad[j]=v
        try:
            store.put(0,bad)
        except subject.Unsupported:
            pass
        else:
            raise AssertionError('invalid packed field accepted')
    subject_state=SimpleNamespace(rows=bytearray(2*17),traffic=subject.Traffic())
    for h,(p,b) in enumerate(((-2**79,0),(2**79-1,T))):
        subject.Compact.put_row(subject_state,0,h,p,b)
        assert subject.Compact.get_row(subject_state,0,h)==(p,b)
    for p,b in ((-2**79-1,1),(2**79,1),(0,-1),(0,T+1)):
        try:
            subject.Compact.put_row(subject_state,0,0,p,b)
        except subject.Unsupported:
            pass
        else:
            raise AssertionError('invalid packed row accepted')
    assert subject.chord_code(0,0)==0
    buf=np.zeros((128,2),dtype='i8')
    out=buf.copy()
    v=(2**63-1)//15
    buf[0]=v,-v
    planes=SimpleNamespace(high=bytes([255])*4096,low=bytes([255])*4096)
    kernel.apply(planes,buf,out,subject.Traffic())
    assert np.all(out==np.array([15*v,-15*v],dtype='i8'))
    buf[0,0] += 1
    try:
        kernel.apply(planes,buf,out,subject.Traffic())
    except subject.Unsupported:
        pass
    else:
        raise AssertionError('C sum guard admitted int64 overflow')
    return {'signed_proxy_bits':80,'largest_ticket':T,'budget_bits':192,
            'C_largest_single_positive_coordinate':v,'C_largest_checked_code_dot':15*v,
            'packed_block_overflows_rejected':3,'packed_row_overflows_rejected':4,'C_overflow_rejected':True}


def native_boundary(kernel):
    # One sealed block plus a funded 64-row tail provides both exact maxima.
    kw=np.zeros((192,128),dtype='<u2')
    kw[::2,0],kw[1::2,0]=0xbf80,0x3f80
    kw[0,1]=0x3200
    query=np.zeros((2,128),dtype='<u2')
    query[:,0]=[0x3f80,0xbf80]
    query[:,2]=0x3200
    values=np.zeros_like(kw);values[:,0]=0x3f80
    assert grid(kw)==grid(query)==-27
    k,q=decode(kw,-27),decode(query,-27)
    dots=k@q.T
    maxgap=int((dots.max(0)-dots).max())
    tick=ExpFloors(-54).floor(maxgap)
    assert maxgap==2**55 and tick==7547734707282599
    b=block_writer(kw[:128],k[:128])
    v=b.span.astype(object)*q[0].astype(object)
    proxy=F*int(b.lo.astype(object)@q[0].astype(object))+(256*(2*b.code.astype(object)+1)+b.mean[16])@v
    expanded=int(F*int(dots[:,0].max())-int(proxy[0]))
    assert expanded==31*2**63
    writer=screen.p.Writer()
    for _ in range(len(kw)):
        writer.append(kw)
    packet=screen.p.Packets(writer)
    layout=packet.layout()
    summary=screen.wire(16,[screen.block_summary(kw[:128],writer.blocks[0],16)])
    basic,_,_=screen.cold('cap','mass_1_over_40',packet,layout,None,kw,values,query,None,0,192,kernel,False)
    failed={}
    for arm in ('chord','quadratic'):
        try:
            screen.cold(arm,'mass_1_over_40',packet,layout,summary,kw,values,query,None,0,192,kernel,False)
        except subject.Unsupported as exc:
            failed[arm]=str(exc)
        else:
            raise AssertionError('68-bit positive expanded gap admitted')
    assert set(failed.values())=={'expanded positive gap outside the 64-bit factor table'}
    return {'rows':192,'stored_blocks':1,'native_exponent':-54,'native_gap':maxgap,'native_floor':tick,
            'expanded_exponent':-67,'expanded_gap':expanded,'expanded_gap_bits':expanded.bit_length(),
            'successful_cap_only_K_rows':basic['bought_original_K_rows'],'compact_exceptions':failed}


def zero_energy(kernel):
    # Both heads tie, every score equals the exact maximum, and every BF16 value is signed zero.
    kw=np.zeros((192,128),dtype='<u2')
    kw[:,0]=0x3f80
    query=np.zeros((2,128),dtype='<u2')
    values=np.zeros_like(kw)
    values[::2,0]=0x8000
    writer=screen.p.Writer()
    for _ in range(len(kw)):
        writer.append(kw)
    packet=screen.p.Packets(writer)
    summary=screen.wire(16,[screen.block_summary(kw[:128],writer.blocks[0],16)])
    norm=screen.p.low_grid_words(values[:128])
    cases=[]
    for name in ('chord','quadratic'):
        for criterion,expected in (('mass_1_over_40',188),('RMS_value',192)):
            info,issued,_=screen.cold(name,criterion,packet,packet.layout(),summary,kw,values,query,
                                      norm if criterion=='RMS_value' else None,0,192,kernel,False)
            assert info['bought_original_K_rows']==info['bought_original_V_rows']==expected
            assert info['head_results'][0]['retained_ID_order_sha256']==info['head_results'][1]['retained_ID_order_sha256']
            for h,(_,words) in enumerate(issued):
                assert not any(words)
                rec=info['head_results'][h]
                if criterion=='RMS_value':
                    assert rec['unopened_upper_ticks']==rec['retained_lower_weight_times_squared_norm']==0
                else:
                    assert 39*rec['unopened_upper_ticks']<=rec['retained_lower_ticks']
            cases.append({'arm':name,'criterion':criterion,'shared_rows':expected,
                          'issued_words_sha256':info['head_results'][0]['FP32_sha256']})
    return cases


if __name__=='__main__':
    kernel=screen.Kernel()
    print(json.dumps({'arithmetic':exact(),'ceil_ticket_witness':ceiling_witness(),'finite_completions':completions(),
                      'packed_extremes':storage(kernel),'full_query_domain_boundary':native_boundary(kernel),
                      'zero_energy_signed_zero_and_shared_ties':zero_energy(kernel)},
                     sort_keys=True,indent=2))
