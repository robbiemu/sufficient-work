"""Check original-row enclosures, the clipped frozen-grid bounds, and difficult inputs."""
from decimal import Decimal, localcontext
from fractions import Fraction
import json
from math import isqrt
from random import Random
import struct
from types import SimpleNamespace

import numpy as np

from backing import Trace, bill, detached, group_read, reader, storage
from chain_replay import audit as legacy_audit
from observe import audit as corrected_audit

UNIT = 1 << 133
D = 128


def bf(w):
    f, = struct.unpack("<f", struct.pack("<I",int(w)<<16))
    a,b = f.as_integer_ratio()
    return a*(UNIT//b)


def word(a):
    z, = struct.unpack("<I",struct.pack("<f",a))
    assert (z & 65535) == 0
    return z>>16


def writer(rows):
    w = storage.Writer()
    for row in rows:
        w.append(row)
    return w


def vector(*entries):
    return tuple(int(i) for i in entries) + (0,)*(D-len(entries))


def fixture(n):
    rows = np.zeros(n,dtype=storage.SOURCE_ROW)
    choices = [0x0001,0x8001,0x7f7f,0xff7f,0x3e00,0xc000,0,0x8000]
    for i,row in enumerate(rows):
        t = ((5*i)%7-3)/8
        if i<256:
            residual = 1/256
        elif i<384:
            residual = 2
        else:
            residual = 1/64
        flip = -1 if (i//3)%2 else 1
        row['key'] = word(t)
        row['key'][1:3] = word(t+flip*residual)
        row['key'][3] = word(t+(i%3==0)/256)
        row['value'] = [choices[(7*i+j+i//11)%len(choices)] for j in range(D)]
    return rows


def geometry(rows):
    w = writer(rows)
    keys = [[bf(x) for x in row] for row in rows["key"]]
    values = [[bf(x) for x in row] for row in rows["value"]]
    results = []
    for form in ((2,1,-1,1),(-2,-1,1,-1),(0,1,-1)):
        q = vector(*(a*UNIT for a in form))
        dots = [sum(a*b for a,b in zip(q,k,strict=True)) for k in keys]
        source, index = detached(w)
        n, entries = storage.directory(w.handle,index)
        bank = reader.BoughtKeys(source, n)
        roots = [reader.RankRoot(entry,j,source,index,q,bank) for j,entry in enumerate(entries)]
        initial = [r.cell(1,0,r.n) for r in roots]
        details = {"reference_splits":0}
        rf, lower, frontier = reader.reference_frontier(roots,initial,details)
        assert lower <= max(dots) <= rf and 32*(rf-max(dots)) <= isqrt(D*UNIT**4)
        seen = {j:[] for j in range(len(roots))}
        for c in frontier:
            seen[c.headroot].extend(range(c.start,c.stop))
        assert all(sorted(seen[j]) == list(range(root.n)) for j,root in enumerate(roots))
        checks = sums = 0
        for j,(root,(start,size,base)) in enumerate(zip(roots,entries,strict=True)):
            ids = list(range(start,start+size))
            if base:
                ids.sort(key=lambda i:(keys[i][0],sum(keys[i]),i))
            assert [root.raw_id(s) for s in range(size)] == ids
            # Original chronological IDs break ties, including identical whole keys.
            rng = Random(62007+j)
            for _ in range(19):
                a,b = sorted((rng.randrange(size+1), rng.randrange(size+1)))
                truth = [sum(v) for v in zip(*(values[i] for i in ids[a:b]))] if a<b else [0]*D
                assert root.range_sum(a,b).tolist() == truth
                sums += 1
            stack = [initial[j]]
            while stack:
                cell = stack.pop()
                local = [dots[i] for i in ids[cell.start:cell.stop]]
                assert cell.low <= min(local) <= max(local) <= cell.high
                assert cell.witness <= max(local)
                # R globally upper-bounds all original scores even before clipping high.
                assert cell.low <= rf
                if cell.stop-cell.start > 1:
                    stack.extend(root.split(cell))
                checks += 1
        s,i = detached(w)
        x,d = reader.query(s,i,w.handle,q)
        check = corrected_audit(rows,q,x)
        assert d["branch"] == "intervals" and Decimal(check["RMS_error_ratio_upper"]) <= Decimal(".039")
        results.append(dict(query_physical=form,roots=[z[1] for z in entries],cell_enclosures=checks,
                            signed_ranges=sums,reference_splits=details["reference_splits"],
                            strict_R_above_true_max=rf>max(dots),frontier_cells=len(frontier),
                            actual=check["RMS_error_ratio_upper"],source_and_index=bill(s.requests,i.requests)))
    return results


def frozen_grid():
    z,k = Fraction(1,16384),Fraction(31,32)
    gamma = Fraction(32,31*(1<<32))
    U, A = 1+z+2*gamma, k*(1-z)-2*gamma
    E = (1-k)**2*(1+z)+2*z+7*gamma
    first,second = U*E/(A*A),U/(65536*A)
    slack = Fraction(38188,10**6)**2-first-second
    assert slack > 0 and slack*slack > 4*first*second
    rng=Random(62011)
    probes=clipped=zero_low=0
    for _ in range(3000):
        cap = 1 << rng.randrange(1,130)
        zb = Fraction(rng.randrange(1,32*cap+1),31)
        zf = zb + Fraction(rng.randrange(0,3*cap+1),7)
        # Force near worst admissible two-tick erosion/dilation.
        L = max(0,k*zb//1-rng.randrange(2))
        H = min(cap,-(-zf//1)+rng.randrange(2))
        assert L<=H and H > 0 and L >= k*zb-2 and H <= zf+2
        c = min(2*L,isqrt(L*H))
        endpoints = [Fraction((H-c)**2,H)]
        if L:
            endpoints.append(Fraction((c-L)**2,L))
        e = -(-max(endpoints)//1)
        assert e <= (zf-k*zb)**2/zf+7
        middle=Fraction(L+H,2)
        assert (middle-c)**2 <= middle*e
        clipped += zf > cap
        zero_low += L == 0
        probes += 1
    n = 131072
    cuts = {}
    for sign in (-1,1):
        dummy=SimpleNamespace(qsum=sign)
        tube=reader.Tube(37,37+n,0,0)
        cells=[(0,n)]
        by_depth={}
        leaf=[]
        while cells:
            a,b=cells.pop()
            aa,bb=(37+a,37+b) if sign<0 else (37+n-b,37+n-a)
            c=reader.Cell(0,1,aa,bb,0,0,0,tube)
            frozen=reader.RankRoot.frozen(dummy,c)
            assert frozen == ((b-a-1)*16384<=a+1)
            if frozen:
                leaf.append((a,b))
            else:
                d=(n//(b-a)).bit_length()-1
                by_depth[d]=by_depth.get(d,0)+1
                mid=(a+b)//2
                cells.extend(((a,mid),(mid,b)))
        assert max(by_depth.values())<=16384
        leaf.sort()
        assert leaf[0][0]==0 and leaf[-1][-1]==n
        for a,b in leaf:
            for r in range(a+1,b):
                assert (b-r)*16384<=r and (r-a)*16384<=r
        cuts[sign]=leaf
    assert cuts[-1] == cuts[1]
    return dict(exact_bound_strictly_below="0.038188",residual_probes=probes,
                ideal_upper_above_cap=clipped,zero_lower_tick=zero_low,
                local_ranks_per_orientation=n,cells_fully_frozen=len(cuts[1]),
                max_nonfrozen_at_one_depth=max(by_depth.values()))


def edge_cases():
    results={}
    one=np.zeros(1,dtype=storage.SOURCE_ROW)
    one["key"][0,:2]=(0x7f7f,0xff7f)
    one["value"][0,:6]=(0x7f7f,0xff7f,1,0x8001,0,0x8000)
    w=writer(one)
    s,i=detached(w)
    singleton_q=vector(1<<2600,-(1<<700))
    x,d=reader.query(s,i,w.handle,singleton_q)
    expected=[0x7f7f0000,0xff7f0000,1<<16,0x80010000,0,0]
    assert x[:6].tolist()==expected and not x[6:].any()
    results["extreme_singleton"]=dict(words=[hex(v) for v in expected],bill=bill(s.requests,i.requests),
                                      actual=corrected_audit(one,singleton_q,x)["RMS_error_ratio_upper"])
    flat=np.zeros(64,dtype=storage.SOURCE_ROW)
    flat["key"][:,1]=flat["key"][:,2]=[word((1 if j%2 else -1)/16) for j in range(64)]
    flat["value"][:,0]=word(1)
    q=vector(0,UNIT,-UNIT)
    w=writer(flat)
    s,i=detached(w)
    x,d=reader.query(s,i,w.handle,q)
    assert x[0]==0x3f800000 and not x[1:].any()
    assert d["reference_dot"]==UNIT**2//8 and d["distinct_attempted_original_keys"]==1
    results["strict_reference_flat_truth"]=dict(true_max=0,reference_before_sqrt128="1/8",
        witness_before_sqrt128=str(Fraction(d['witness_lower_dot'],UNIT**2)),bill=bill(s.requests,i.requests),
        branch=d["branch"],attempted_keys=d["distinct_attempted_original_keys"])
    bad=np.zeros(2051,dtype=storage.SOURCE_ROW)
    bad["key"][:,0]=np.arange(2051)+0x3300
    sign=np.where(np.arange(2051)%2==0,0x3f80,0xbf80)
    bad["key"][:,1]=bad["key"][:,2]=sign
    bad["value"][:,0]=0x3f80
    bad["value"][:,1]=sign
    w=writer(bad)
    q=vector(0,128*UNIT,-128*UNIT)
    s,i=detached(w)
    x,d=reader.query(s,i,w.handle,q)
    assert np.all(bad["key"][:,1]==bad["key"][:,2]) and x[0]==0x3f800000
    assert np.float32(1/len(bad)).view(np.uint32)==x[1] and not x[2:].any()
    assert d["branch"]=="dense_after_key_budget" and d["distinct_attempted_original_keys"]==256
    results["correlated_2051"]=group_read(w,[q])["heads"][0] | dict(true_score_span=0,
        original_uniform_mean_coordinate_1="1/2051",rounded_word=hex(int(x[1])))
    tiny=np.zeros(2,dtype=storage.SOURCE_ROW)
    tiny["key"][1,0],tiny["value"][1,0]=0xbf80,1
    q=vector(2048*UNIT)
    w=writer(tiny)
    s,i=detached(w)
    x,d=reader.query(s,i,w.handle,q)
    assert not x.any()
    with localcontext() as c:
        c.prec=75
        t=(-Decimal(2048)/Decimal(128).sqrt()).exp()
        ratio=(t/(1+t)).sqrt()
        assert ratio < Decimal(2)**-128
    results["positive_energy_subnormal_value"]=dict(words_nonzero=int(np.count_nonzero(x)),
        true_ratio_approx=format(ratio,".12E"),audit=corrected_audit(tiny,q,x)["RMS_error_ratio_upper"])
    extreme=np.zeros(2,dtype=storage.SOURCE_ROW)
    extreme["key"][1,0]=extreme["value"][1,0]=0x3f80
    w=writer(extreme)
    wide=[]
    for power in (951,1300,16384):
        q=vector(1<<power)
        s,i=detached(w)
        x,d=reader.query(s,i,w.handle,q)
        assert x[0]==0x3f800000 and not x[1:].any()
        try:
            legacy_audit(extreme,q,x)
        except OverflowError as e:
            failure=str(e)
        else:
            raise AssertionError("expected the frozen observer's span conversion to overflow")
        got=corrected_audit(extreme,q,x)
        with localcontext() as c:
            c.prec=80
            true_span=Decimal(1<<power)/(Decimal(UNIT)*Decimal(128).sqrt())
            displayed=Decimal(str(got["score_span_approx"]))
            assert abs(displayed/true_span-1)<Decimal("1e-12")
        wide.append(dict(query_power=power,branch=d["branch"],word_0=hex(int(x[0])),
                        span=got["score_span_approx"],old_observer=failure,new_RMS=got["RMS_error_ratio_upper"]))
    results["wide_score_span"]=wide
    out=np.zeros(128,dtype="<u4")
    out[0]=np.float32(.96).view(np.uint32)
    positive=extreme[1:]
    try:
        corrected_audit(positive,vector(0),out)
    except AssertionError:
        results["observer_rejects_point04_error_at_039"]=True
    else:
        raise AssertionError("robust-order observer applied the wrong target")
    return results


def extreme_packed():
    rng=Random(62017)
    rows=np.zeros(128,dtype=storage.SOURCE_ROW)
    words=[0x0001,0x8001,0x7f7f,0xff7f,0x8000,0x0000,0x3f80]
    for row in rows:
        row["key"]=rng.choices(words,k=D)
    rows["value"][:,0]=0x3f80
    rows["value"][:,1]=0x8001
    w=writer(rows)
    s,i=detached(w)
    _,((start,size,base),)=storage.directory(w.handle,i)
    q=vector(1<<930,-(1<<155),UNIT)
    r=reader.RankRoot((start,size,base),0,s,i,q,reader.BoughtKeys(s,128))
    k=[[bf(word) for word in row] for row in rows["key"]]
    ids=sorted(range(size),key=lambda n:(k[n][0],sum(k[n]),n))
    assert ids==[r.raw_id(n) for n in range(size)]
    ref=k[ids[0]]
    shifts=[]
    for node,(a,b) in enumerate(((0,128),(0,64),(64,128)),1):
        data=i.get(r.boxes+(node-1)*256,256)
        shift,=struct.unpack_from("<H",data)
        step=1<<shift
        lo=struct.unpack_from("<127b",data,2)
        hi=struct.unpack_from("<127b",data,129)
        for j in range(1,D):
            truth=[(k[n][j]-k[n][0])-(ref[j]-ref[0]) for n in ids[a:b]]
            l,h=lo[j-1]*step,hi[j-1]*step
            assert l <= min(truth) < l+step and h-step < max(truth) <= h
        shifts.append(shift)
    x,d=reader.query(*detached(w),w.handle,q)
    assert x[0]==0x3f800000 and x[1]==0x80010000 and not x[2:].any()
    return dict(box_shifts=shifts,coordinate_intervals=3*127,branch=d["branch"],
                purchased_keys=d["distinct_attempted_original_keys"],true_output_exact=True)


def thin_forest():
    from chain_replay import fixture as cycling
    rows=cycling(511)
    w=writer(rows)
    r=[]
    for sign in (-1,1):
        q=(sign*(1<<4096),)+tuple((2 if j%2 else -2)*UNIT for j in range(127))
        s,i=detached(w)
        x,d=reader.query(s,i,w.handle,q)
        assert d["branch"]=="intervals" and d["initial_thin_roots"]==d["packed_roots"]==3
        assert d["reference_splits"]==0 and d["distinct_attempted_original_keys"]==66
        _,entries=storage.directory(w.handle,i)
        expected=set()
        for a,size,base in entries:
            if base:
                _,perm,*_=struct.unpack("<6Q",i.get(base,48))
                expected.add(struct.unpack("<I",i.get(base+perm,4))[0])
            else:
                expected.update(range(a,a+size))
        actual={a//512 for a,z in s.requests if a%512==0 and z==256}
        assert actual==expected
        truth=corrected_audit(rows,q,x)
        r.append(dict(anchor_sign=sign,query_bits=4097,large_reference_keys=3,direct_short_keys=63,
                      reference_splits=d["reference_splits"],actual=truth["RMS_error_ratio_upper"]))
    return r


def lifetimes():
    rows=fixture(780)
    w=storage.Writer()
    q=vector(UNIT,-UNIT,UNIT)
    pins={}
    for n,row in enumerate(rows,1):
        w.append(row)
        if n in (195,223,323):
            handle=w.pin()
            if n==195:
                assert w.pin()==handle
            s,i=detached(w)
            x,_=reader.query(s,i,handle,q)
            _,entries=storage.directory(handle,i)
            pins[n]=(handle,x,[a for _,_,a in entries if a])
    assert pins[195][2][:2] == pins[223][2][:2]
    shared=set(pins[195][2])&set(pins[223][2])
    before=w.arena.resident
    sizes=[]
    for n in (195,195,223,323):
        handle,x,_=pins[n]
        s,i=Trace({0:rows[:n].tobytes()}),Trace(w.arena.extents)
        again,_=reader.query(s,i,handle,q)
        assert np.array_equal(again,x)
        w.release(handle)
        sizes.append(w.arena.resident)
        if n==195:
            assert shared <= set(w.arena.extents)
        if n==223:
            assert not shared & set(w.arena.extents)
    assert sizes[0]==before and sizes[-1]==writer(rows).arena.resident
    for handle,_,_ in pins.values():
        try:
            w.arena.read(handle,16)
        except IndexError:
            continue
        raise AssertionError("read through a retired handle")
    return dict(prefixes_and_pin_counts=[[195,2],[223,1],[323,1]],current_rows=len(rows),
                shared_retired_roots=len(shared),resident_B_before_release=before,
                resident_B_after_individual_releases=sizes,reclaimed_B=before-sizes[-1])


if __name__=="__main__":
    print(json.dumps(dict(mixed_forest=geometry(fixture(511)),frozen_grid=frozen_grid(),
                          edges=edge_cases(),versions=lifetimes(),extreme_packed=extreme_packed(),thin_forest=thin_forest()),indent=2,sort_keys=True))
