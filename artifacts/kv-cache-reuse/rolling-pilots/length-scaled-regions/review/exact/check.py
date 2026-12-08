"""Independent checks using exact BF16 lattice arithmetic and 200-bit weight boxes."""
from argparse import ArgumentParser
from decimal import Context, Decimal, ROUND_CEILING, ROUND_FLOOR
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
import itertools
import json
from math import sqrt
from pathlib import Path
import struct
import sys
from types import SimpleNamespace

import numpy as np


def bind(repo, source):
    base = repo / "artifacts/kv-cache-reuse/rolling-pilots"
    sys.path[:0] = list(map(str, (source, repo/"scripts", base/"regional-hull/packed-backing",
        base/"regional-hull/growth", base/"directed-sampled-output",
        repo/"artifacts/kv-summary-sprint", repo/"artifacts/kv-bridge")))
    import forest, gate, marks, packed_backing, reader, replay
    dense = replay.load(base / "projected-bounds/screen/range_completion.py","review_dense").dense_words
    return SimpleNamespace(**locals())


def lattice(word):
    sign = -1 if word & 32768 else 1
    exp = (word >> 7) & 255
    assert exp < 255
    return sign * ((128+(word & 127)) << (exp-1) if exp else word & 127)


TABLE = np.array([lattice(w) if (w >> 7) & 255 != 255 else None for w in range(65536)], dtype=object)
F = Fraction
PREC = 200
UNIT = 1 << PREC
NEAR = Context(prec=110)
DOWN = Context(prec=110, rounding=ROUND_FLOOR)
UP = Context(prec=110, rounding=ROUND_CEILING)
SCALE = Decimal(1 << 266)
ROOT_LO = DOWN.multiply(NEAR.next_minus(NEAR.sqrt(Decimal(128))), SCALE)
ROOT_HI = UP.multiply(NEAR.next_plus(NEAR.sqrt(Decimal(128))), SCALE)


@lru_cache(maxsize=66000)
def weight(dot, origin):
    if dot == 0 and origin == 0.:
        return (UNIT, UNIT)
    x = Decimal(int(dot))
    ref = Decimal.from_float(float(origin))
    lo = DOWN.subtract(DOWN.divide(x, ROOT_LO if x < 0 else ROOT_HI), ref)
    hi = UP.subtract(UP.divide(x, ROOT_HI if x < 0 else ROOT_LO), ref)
    if hi < -PREC:
        return (0, 1)
    lower = DOWN.multiply(NEAR.next_minus(NEAR.exp(lo)), Decimal(UNIT))
    upper = UP.multiply(NEAR.next_plus(NEAR.exp(hi)), Decimal(UNIT))
    return int(DOWN.to_integral_value(lower)), int(UP.to_integral_value(upper))


def f32int(x):
    scaled = F(float(x)) * (1 << 149)
    assert scaled.denominator == 1
    return scaled.numerator


def original(qword, k, v, x, ceiling, opened=None):
    dots = TABLE[k] @ TABLE[qword]
    maximum = max(dots)
    weights = [weight(v-maximum, 0.) for v in dots]
    den0 = sum(a for a,b in weights)
    den1 = sum(b for a,b in weights)
    energy0 = energy1 = 0
    rl = np.zeros(128,dtype=object)
    rh = rl.copy()
    xint = np.array([f32int(z) for z in x],dtype=object)
    for start in range(0,len(v),128):
        chunk = slice(start,start+128)
        scaled = TABLE[v[chunk]] * (1 << 16)
        energy = (scaled*scaled).sum(axis=1)
        lo,hi = np.array(weights[chunk],dtype=object).T
        energy0 += int(energy @ lo)
        energy1 += int(energy @ hi)
        delta = scaled-xint
        rl += (delta*np.where(delta>=0,lo[:,None],hi[:,None])).sum(axis=0)
        rh += (delta*np.where(delta>=0,hi[:,None],lo[:,None])).sum(axis=0)
    ul2 = sum(max(abs(a),abs(b))**2 for a,b in zip(rl,rh))
    ll2 = sum((a if a>0 else b if b<0 else 0)**2 for a,b in zip(rl,rh))
    lower2, upper2 = F(ll2,den1*energy1), F(ul2,den0*energy0)
    assert lower2 <= upper2 <= F(ceiling)**2 and lower2 > 0.
    prev = [f32int(z) for z in np.nextafter(x,np.float32(-np.inf))]
    nxt = [f32int(z) for z in np.nextafter(x,np.float32(np.inf))]
    nearest = sum(2*a > -(z-p)*den0 and 2*b < (u-z)*den0
                  for a,b,z,p,u in zip(rl,rh,xint,prev,nxt))
    ans = dict(original_RMS_error_preview=[sqrt(float(lower2)),sqrt(float(upper2))],
               actual_word_is_nearest_on_n_coordinates=int(nearest), emitted_ceiling=ceiling,
               output_row_sha256=sha256(x.astype("<f4").tobytes()).hexdigest(),
               exact_dot_distinct=len(set(dots)),dyadic_weight_precision=PREC)
    if opened is not None:
        ol,oh = map(sum,zip(*[w for i,w in enumerate(weights) if i in opened]))
        ml,mh = den0-ol,den1-oh
        ans["ordinary_unopened_preview"] = [float(F(ml,ml+oh)),float(F(mh,mh+ol))]
    return ans,dots


def masks(dots, origin, levels, pool, state, h, report):
    marks,earned = state[3:5]
    row_mark = {}
    region_final = [None]*pool
    for reg in marks:
        row_mark.update({reg.start+i:u.interval(64) for i,u in reg.row_mark.items()})
        region_final[reg.start:reg.start+reg.span] = [reg.t]*reg.span
    nchecks=0
    selected_final=[]
    for j in range(earned[h][0]+1):
        selected=[]
        t=F(float(levels[j]))
        for i in range(1,pool):
            lo,hi=weight(dots[i],float(origin))
            if i not in row_mark:
                assert F(hi,UNIT) <= region_final[i]*t
            else:
                a,b=row_mark[i]
                if b*t <= F(lo,UNIT):
                    selected.append(i)
                else:
                    assert a*t > F(hi,UNIT), "unresolved original comparison"
            nchecks+=1
        head=next(x for x in report["visits"][j]["heads"] if x["head"]==h)
        assert selected==sorted(selected) and set(selected_final)<=set(selected)
        assert len(selected)==head["hits"]
        assert sha256(np.asarray(selected,dtype="<u8").tobytes()).hexdigest()==head["hit_sha256"]
        selected_final=selected
    assert selected_final==earned[h][3]
    return nchecks


class Tape:
    def __init__(self,u): self.u=u
    def getrandbits(self,n):
        q=self.u*(1 << n)
        prefix=q.numerator//q.denominator
        self.u=q-prefix
        return prefix


def rank_gap(mod):
    rank_cases = gap_cases = power_cases = 0
    for n in range(1,10):
        for mask in itertools.product((0,1), repeat=n):
            old = [i for i,v in enumerate(mask) if v]
            direct = [i for i,v in enumerate(mask) if not v]
            for j,i in enumerate(direct):
                assert mod.without_old(j,n,old)==i
                rank_cases+=1
    for p in (F(1),F(1,2),F(1,3),F(2,7),F(1,32),F(43,128)):
        for n in (1,2,3,18,63):
            for e in range(n+1):
                low,hi=mod.survival(e,p,64)
                assert low <= (1-p)**e * 2**64 <= hi
                power_cases+=1
            for a in range(1,100,7):
                u=F(a,101)
                assert all(u!=(1-p)**j for j in range(n+1))
                expected=max(j for j in range(n+1) if u<(1-p)**j)
                observed,bits=mod.gap(n,p,Tape(u))
                assert expected==observed
                gap_cases+=1
    return dict(complement_rank_cases=rank_cases,rational_gap_cases=gap_cases,
                outward_survival_cases=power_cases)


def narrow_marks(s):
    checked=[]
    for dot,origin,t in ((1<<266,0.,2.), (-(1<<266),-.5,2.), (-(1<<270),0.,.5)):
        lo,hi=weight(dot,origin)
        threshold_mid=F(lo+hi,2*UNIT)/F(t)
        for above in (False,True):
            u=threshold_mid+(1 if above else -1)*F(1,1<<108)
            assert 0<u<1
            assert (u*F(t)>F(hi,UNIT)) if above else (u*F(t)<F(lo,UNIT))
            mark=s.marks.Uniform(Tape(u),F(0),F(1))
            included=mark.hit(dot,origin,t,0.,4.)
            assert included== (not above) and mark.bits.size>=96
            checked.append(mark.bits.size)
    return dict(strict_adjacent_comparisons=len(checked),bits_used=checked)


def disjoint(s):
    # An atypical but possible outcome of n−1 equal-weight marks. All 127 hit.
    f,r=s.forest,s.reader
    n=128
    known=np.ones((1,1))
    center=np.zeros(128); center[0]=1.
    vals=np.tile(center,(n-1,1))
    vals[::2,1]=2.**-9
    vals[1::2,1]=-2.**-9
    k=np.zeros((n,128))
    box=f.Box.leaf(f.words(k),f.words(np.vstack([center,vals])),center)
    threshold=32.
    bounds=[dict(node=(0,n),lower=np.ones(1),upper=np.ones(1),box=box)]
    selected=np.ones(n-1)
    ratio,x,g=r.check(0,threshold,bounds,(known,known,known),center[None,:],1.+1e-14,
                      center,(selected,selected,selected),vals)
    assert not g["used_mass_intersection"] and g["D_lower"]<=n<=g["D_upper"]
    assert abs(g["D_lower"]-n)<1e-8 and abs(g["D_upper"]-n)<1e-8
    assert 1+threshold*(n-1)-g["mass_radius"]>g["D_upper"]
    assert ratio<.05 and np.all(np.isfinite(x))
    return dict(true_mass=n,realized_HT_mass=1+threshold*(n-1),**g)


def layout(s,codec):
    f=s.forest
    counter=0
    for p in range(1,1025):
        order=(p&-p).bit_length()-1
        for height in range(order+1):
            assert counter==2*(p-1)-(p-1).bit_count()+height
            width=f.PAGE*(1 << height)
            assert f.region_offset(f.PAGE*p-width,width)==counter*f.RECORD
            counter+=1
    k=np.zeros((7*f.PAGE,128)); v=np.zeros_like(k)
    k[:,0]=np.repeat(np.arange(7),f.PAGE); v[:,17]=k[:,0]
    k,v=f.words(k),f.words(v)
    w=f.Publisher(codec,v[0]); w.append(k[:3*f.PAGE],v[:3*f.PAGE])
    old=f.SummaryReads(w)
    old_wire=bytes(w.arena)
    original_keys=w.backing.reader(f.words(np.ones((1,128))*-17))
    assert old.get((0,f.PAGE)).high[0]==k[0,0]
    b=w.append(k[3*f.PAGE:],v[3*f.PAGE:])
    assert bytes(w.arena[:len(old_wire)])==old_wire
    assert old.roots==[(0,256),(256,128)] and old.pool==384
    for node in ((0,128),(128,128),(0,256),(256,128)):
        i,span=node
        box=old.get(node)
        assert np.array_equal(box.low,k[i]) and np.array_equal(box.high,k[i+span-1])
    expected=f.words(np.ones((1,128))*-17)
    assert np.array_equal(original_keys[[3*f.PAGE]],expected)
    rejected=0
    for node in ((-128,128),(384,128),(0,512),(1,128),(0,129),(0,64)):
        try: old.get(node)
        except ValueError: rejected+=1
    assert rejected==6
    full=f.Publisher(codec,v[0]); full.append(k,v)
    assert w.arena==full.arena and len(w.arena)==11*f.RECORD
    assert b["old_region_rereads_B"]==2*f.RECORD and b["regional_writes_B"]==7*f.RECORD
    return dict(pages=1024,contiguous_records=counter,old_snapshot_pool=old.pool,
                retained_old_slices=len(old.touched),old_slices_rejected=rejected,
                second_append_old_region_reread_B=b["old_region_rereads_B"],
                second_append_region_writes_B=b["regional_writes_B"])


def zero_centered(s,codec):
    f,r=s.forest,s.reader
    k=np.zeros((320,128)); v=np.zeros_like(k); v[:,0]=1.
    k,v=f.words(k),f.words(v)
    writer=f.Publisher(codec,v[0]); writer.append(k[:256],v[:256])
    root=f.SummaryReads(writer).get((0,256))
    assert root.radius==root.centered_energy_high==0.
    x,report,state=r.run(writer,np.ones((1,128)),k[256:],v,987,1536,0,"count",2**20,s.dense)
    assert state and report["stops"]==[0] and np.array_equal(x[0],f.decode(v[0]))
    assert report["visits"][0]["heads"][0]["guard"]["centered_radius"]==0.
    safe=r.tail_radius(2.**-1000,2.**-1020,8.)
    assert np.isfinite(safe) and F(float(safe))**2>=16*F(2.**-1000)
    smallest=F(1,1<<133); mass=F(1,1<<17)
    midpoint=smallest*mass
    assert np.float32(float(midpoint))==0 and midpoint**2/(smallest**2*mass)==F(1,1<<17)
    return dict(constant_stops=report["stops"],constant_RMS_ceiling=report["original_RMS_ceiling"][0],
                exact_centered_radius=root.radius,underflowing_Bennett_uses_Bernstein=safe,
                sharp_squared_relative_roundoff=str(midpoint**2/(smallest**2*mass)))


def addressed_bill(writer,report,opened,paid_values):
    bank=writer.backing
    n,m=report["visible"],report["pool"]
    dir_lines,exp_lines=set(),set()
    for i in opened:
        p,j=divmod(i,128)
        directory_address=8*p
        dir_lines.add(directory_address//128)
        page_start=struct.unpack_from("<Q",bank.directory,directory_address)[0]
        exp_lines.add(page_start//128)
        offset=page_start+128+sum(bank.exponents[page_start:page_start+j])
        length=bank.exponents[page_start+j]
        exp_lines.update(range(offset//128,(offset+length-1)//128+1))
    counted=dict(bank=len(bank.bank),directory=128*len(dir_lines),exponents=128*len(exp_lines),
                 signed_mantissas=128*len(opened),raw_suffix=256*(n-m))
    assert counted==report["exact_backing"]
    summaries=128+256+640*((m//128).bit_count()+2*report["refinements"])
    assert summaries==sum(report["query_summary"].values())
    assert sum(counted.values())+summaries==report["K_B"]
    assert 256*(len(paid_values)+n-m)==report["V_B"]
    return dict(K_B=report["K_B"],V_B=report["V_B"],summary_B=summaries,
                sealed_original_K_rows=len(opened),sealed_original_V_rows=len(paid_values))


def main():
    parser=ArgumentParser()
    for a in ("repo","source","raw","out"):
        parser.add_argument(a,type=Path)
    args=parser.parse_args()
    s=bind(args.repo,args.source)
    r,f=s.reader,s.forest
    with np.load(args.raw/"ruler-65536/layer_17.npz",allow_pickle=False) as z:
        codec=s.packed_backing.encode_bank(z["k"][:,0])
    out=dict(
        candidate_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in sorted(args.source.glob("*.py"))},
        rank_and_gap=rank_gap(s.marks),narrow_marks=narrow_marks(s),layout=layout(s,codec),
        mass_disjoint=disjoint(s),zero_centered=zero_centered(s,codec))
    q,k,v=s.replay.family(8192+64,False,f)
    writer=f.Publisher(codec,v[0]); writer.append(k[:8192],v[:8192])
    x,report,state=r.run(writer,q,k[8192:],v,20261208+8192,1536,6,"count",512*8192,s.dense)
    assert report["stops"]==[2]*4
    head=0
    opened=state[-1]|set(range(8192,len(k)))
    o,dots=original(f.words(q[head]),k,v,x[head],report["original_RMS_ceiling"][head],opened)
    assert o["ordinary_unopened_preview"][1]<report["ordinary_unopened_upper"][0]
    o["paid_unopened_ceiling"]=report["ordinary_unopened_upper"][0]
    o["stage_memberships_checked"]=masks(dots,state[0][head],state[1][head],8192,state,head,report)
    o["output_group_sha256"]=report["output_sha256"]
    paid_values={0}
    for _,_,_,ids in state[4].values():
        paid_values.update(ids)
    o["independent_address_bill"]=addressed_bill(writer,report,state[-1],paid_values)
    out["synthetic_8192_head_0"]=o

    # Independent sparse suffix case exercising exact heavy weights above both one and tau.
    m=128
    q=np.zeros((1,128)); q[0,0]=64.
    kv=np.zeros((m+64,128)); kv[42,0]=.5
    vv=np.zeros_like(kv); vv[:,0]=1.; vv[1::2,1]=2.**-9; vv[2::2,1]=-2.**-9
    k,v=f.words(kv),f.words(vv)
    writer=f.Publisher(codec,v[0]); writer.append(k[:m],v[:m])
    x,report,state=r.run(writer,q,k[m:],v,193177,1536,0,"suffix",512*1024,s.dense)
    assert state and report["stops"]==[0]
    idx=42; h=0; t=state[1][h,0]; cache=state[2]
    assert cache[idx][1][h]>max(1.,t) and idx in state[4][h][3]
    o,dots=original(f.words(q[h]),k,v,x[h],report["original_RMS_ceiling"][h])
    o["stage_memberships_checked"]=masks(dots,state[0][h],state[1][h],m,state,h,report)
    o.update(heavy_row=idx,threshold=float(t),weight_interval=[cache[idx][1][h],cache[idx][2][h]],
             selected=len(state[4][h][3]),K_B=report["K_B"],V_B=report["V_B"])
    out["sparse_suffix_heavy"]=o

    matched=s.base/"native-discovery-follow-up/aggregate/receipts/matched-seals.json"
    c=next(a for a in json.loads(matched.read_bytes())["cases"] if a["nominal"]==16384)
    m=c["publication"][0]["pool"]
    with np.load(args.raw/"pg19-16384/layer_17.npz",allow_pickle=False) as z:
        n=int(z["query_positions"][0])+1
        k,v=z["k"][:n,0],z["v"][:n,0]
        qw=z["q"][0,:4]
    writer=f.Publisher(codec,v[0]); writer.append(k[:m],v[:m])
    x,report,state=r.run(writer,f.decode(qw),k[m:],v,20261208+n,1536,6,"count",
        c["rows"][0]["split"]["query_K_B"],s.dense)
    assert state is None and report["fallback"]
    o,dots=original(qw[0],k,v,x[0],report["original_RMS_ceiling"][0])
    o.update(fallback=report["fallback"],visible=n,output_group_sha256=report["output_sha256"])
    assert o["actual_word_is_nearest_on_n_coordinates"]==128
    o["independent_address_bill"]=addressed_bill(writer,report,range(m),range(m))
    out["pg19_16384_offset0_head_0"]=o
    args.out.write_text(json.dumps(out,indent=2,sort_keys=True,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
