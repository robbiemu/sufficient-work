"""One packed reader with regional mark exclusion and a directed FP32 guard."""
from fractions import Fraction as F
from hashlib import sha256
import math
from random import Random

import numpy as np

import kv_cert_intervals as iv
import gate
from forest import LINE, PAGE, WORD_ROW, SummaryReads, decode, poslo
from marks import RegionMarks, dyadic_majorant, unit_down, unit_up


EPS = F(1,20)
RISK = F(1,20)
LEVELS = 4
ROUNDING_FLOOR = math.nextafter(2.**-8.5,math.inf)


class DenseNeeded(Exception):
    pass


class ValueReads:
    def __init__(self, source, pool):
        self.source = source
        self.pool = pool
        self.tail = decode(source[pool:])
        self.sealed = {}

    def rows(self, ids):
        new_ids = [i for i in ids if i not in self.sealed]
        if new_ids:
            self.sealed.update(zip(new_ids,decode(self.source[new_ids]),strict=True))
        return np.asarray([self.sealed[i] for i in ids],dtype=float).reshape(-1,128)

    def paid_bytes(self):
        return (len(self.tail)+len(self.sealed))*WORD_ROW


def score_rows(q,native_words,origin):
    original = decode(native_words)
    if not len(original):
        empty = np.empty((len(q),0),dtype=float)
        return empty.astype(object),empty,empty,empty
    dots = np.concatenate([tile for _,tile in iv.iter_bf16_dots(q,original)],axis=1)
    center = np.ldexp(dots.astype(np.float64),-266)
    inv0,inv1 = iv._inverse_sqrt_bounds(q.shape[1])
    s0 = iv.down(iv.down(center)*np.where(center<0,inv1,inv0))
    s1 = iv.up(iv.up(center)*np.where(center<0,inv0,inv1))
    # An exactly zero integer score has no conversion or scale error.
    s0 = np.where(dots==0,0.,s0)
    s1 = np.where(dots==0,0.,s1)
    s0,s1 = iv.down(s0-origin[:,None]),iv.up(s1-origin[:,None])
    lower,upper = iv.exp_bounds(s0,s1)
    nominal = np.exp(center/np.sqrt(128)-origin[:,None])
    return dots,lower,upper,nominal


def page_scores(q,box):
    s0,s1 = iv.box_scores(q,decode(box.low)[None,:],decode(box.high)[None,:])
    return s0[0][:,0],s1[1][:,0]


def frontier(q,source,refinements):
    active = {}
    for node in source.roots:
        record = source.get(node)
        active[node] = (record,*page_scores(q,record))
    for _ in range(refinements):
        candidates = {node: values for node,values in active.items() if node[1]>PAGE}
        if not candidates:
            break
        # Relative size and the worst support width are public after loading
        # these summaries. No magnitudes from marks or original rows enter.
        start,width = max(candidates,key=lambda n:n[1]*float(np.max(active[n][2]-active[n][1])))
        old = active.pop((start,width))
        half = width//2
        for child in ((start,half),(start+half,half)):
            record = source.get(child)
            lo,hi = page_scores(q,record)
            active[child] = (record,np.maximum(lo,old[1]),np.minimum(hi,old[2]))
    return sorted(active.items())


def plan(q,source,known_k,target,refinements,policy):
    regions = frontier(q,source,refinements)
    lower_known_s,upper_known_s = iv.scores(q,decode(known_k))
    if policy == "count":
        origin = np.maximum(upper_known_s.max(axis=1), np.max([x[1][2] for x in regions],axis=0))
    else:
        origin = lower_known_s.max(axis=1)
    if not np.all(np.isfinite(origin)):
        raise DenseNeeded("score origin range")
    _,w0,w1,wn = score_rows(q,known_k,origin)
    if policy == "count":
        exponent = (max(1,source.pool//target)).bit_length()-1
        exponents = np.full(len(q),exponent,dtype=int)
    else:
        paid_mass = iv.positive_sum_bounds(w0)[0]
        if np.any(paid_mass<=0.) or np.any(~np.isfinite(paid_mass)):
            raise DenseNeeded("known mass cannot define a threshold")
        exponents = np.array([math.frexp(float(v))[1]-1-11 for v in paid_mass])
    # A count-derived horizon starts higher and then halves down to its
    # funded proposal rate. The paid-mass variant spans eight octaves.
    stages = np.arange(LEVELS)[::-1]*(1 if policy=="count" else 3)
    tau = np.exp2(exponents[:,None]+stages)
    if np.any(tau<=0.) or np.any(~np.isfinite(tau)):
        raise DenseNeeded("threshold outside directed range")
    bounds = []
    for node,(record,a,b) in regions:
        lower,upper = iv.exp_bounds(iv.down(a-origin),iv.up(b-origin))
        if policy=="count":
            upper = np.minimum(upper,1.)
        if np.any(~np.isfinite(upper)) or np.any(upper<=0.):
            raise DenseNeeded("regional cap outside directed range")
        bounds.append(dict(node=node,box=record,lower=lower,upper=upper))
    return origin,(w0,w1,wn),tau,bounds


def sum_up(values,axis=-1):
    return iv.positive_sum_bounds(np.asarray(values,dtype=float),axis=axis)[1]


def sum_low(values,axis=-1):
    return iv.positive_sum_bounds(np.asarray(values,dtype=float),axis=axis)[0]


def distance_upper(a,b):
    return float(iv.norm_bounds(np.maximum(abs(iv.down(a-b)),abs(iv.up(a-b))))[1])


def tail_radius(variance,cap,width):
    # The reported radius is never larger than the directed closed-form
    # Bernstein radius. The implementation can use the tighter Bennett test.
    if variance==0. or cap==0.:
        return 0.
    first=iv.sqrt_upper(iv.up(iv.up(2*variance)*width))
    second=iv.up(iv.up(math.nextafter(2./3.,math.inf)*cap)*width)
    bound=float(iv.up(first+second))
    try:
        return min(bound,gate.bennett_radius(variance,cap,width))
    except (ArithmeticError,ValueError):
        return bound


def check(head,t,boxes,known,known_values,upper_core,center,observations,values):
    lower,upper,nominal = [a[head] for a in known]
    wlo,whi,wn = observations
    hlo,hhi,hn = np.maximum(wlo,t),np.maximum(whi,t),np.maximum(wn,t)
    wl,wu,wh = np.r_[lower,hlo],np.r_[upper,hhi],np.r_[nominal,hn]
    population_count = np.asarray([b["node"][1]-int(b["node"][0]==0) for b in boxes])
    lo_w = np.asarray([b["lower"][head] for b in boxes])
    hi_w = np.asarray([b["upper"][head] for b in boxes])
    en0 = np.asarray([b["box"].energy_low for b in boxes])
    # Row zero's energy was included in its published region. Subtract a
    # paid upper from that region's lower before using the exact known rows.
    en0[0] = poslo(en0[0]-upper_core)
    known_energy = poslo(iv.norm_bounds(known_values)[0]**2)
    Dlo = float(poslo(sum_low(lower)+sum_low(poslo(lo_w*population_count))))
    Elo = float(poslo(sum_low(poslo(lower*known_energy))+sum_low(poslo(lo_w*en0))))
    if Dlo<=0. or Elo<=0. or not np.isfinite([Dlo,Elo]).all():
        raise DenseNeeded("positive directed denominator or energy unavailable")
    upper_d = float(sum_up(iv.up(hi_w*population_count)))
    upper_variance = float(sum_up(iv.up(hi_w*np.asarray([b["box"].centered_energy_high for b in boxes]))))
    max_radius = max(b["box"].radius for b in boxes)
    width = gate.float_up(gate.ln_bounds(F(4*len(known[0])*LEVELS)/RISK)[1])
    vector_cap = float(iv.up(t*max_radius)) if max_radius else 0.
    vector_rad = tail_radius(float(iv.up(t*upper_variance)),vector_cap,width)
    mass_rad = tail_radius(float(iv.up(t*upper_d)),float(t),width)
    ht_dlo,ht_dhi = float(sum_low(wl)),float(sum_up(wu))
    Dhi = float(iv.up(float(sum_up(upper))+upper_d))
    if not np.isfinite([Dhi,vector_rad,mass_rad]).all() or Dhi<Dlo:
        raise DenseNeeded("deterministic mass or radius outside domain")
    intersect_low = max(Dlo,float(poslo(ht_dlo-mass_rad)))
    intersect_high = min(Dhi,float(iv.up(ht_dhi+mass_rad)))
    if intersect_low <= intersect_high:
        Dlo,Dhi = intersect_low,intersect_high
    joined = np.concatenate((known_values,values))
    denom = wh.sum()
    if denom<=0. or not np.isfinite(denom):
        raise DenseNeeded("nominal estimator domain")
    proposed = (wh@joined)/denom
    x32 = proposed.astype("<f4")
    x = x32.astype(float)
    if not np.isfinite(x).all():
        raise DenseNeeded("nonfinite FP32 word")
    r0,r1 = gate.vector_sum(wl,wu,iv.down(joined-x),iv.up(joined-x))
    paid_residual = float(gate.box_norm(r0,r1))
    radius = float(iv.up(iv.up(paid_residual+vector_rad)+iv.up(mass_rad*distance_upper(x,center))))
    direct = gate.upper_ratio(radius,Dlo,Elo)

    # Compare the rounded FP32 word through a dyadic approximation to the
    # exact sampled ratio. This lane avoids multiplying rounding error by
    # an unusually large realized HT mass.
    normalized = None
    if ht_dlo>0.:
        nl,nh = gate.vector_sum(wl,wu,joined,joined)
        zlo = iv.down(nl/np.where(nl>=0.,ht_dhi,ht_dlo))
        zhi = iv.up(nh/np.where(nh>=0.,ht_dlo,ht_dhi))
        d_center = float(gate.box_norm(iv.down(zlo-center),iv.up(zhi-center)))
        d_proposed = float(gate.box_norm(iv.down(zlo-proposed),iv.up(zhi-proposed)))
        e = float(iv.up(vector_rad+iv.up(mass_rad*d_center)))
        gamma = gate.upper_ratio(e,Dlo,Elo)
        eta = gate.upper_ratio(float(iv.up(d_proposed*iv.sqrt_upper(Dhi))),1.,Elo)
        normalized = float(iv.up(ROUNDING_FLOOR+iv.up(2*iv.up(gamma+eta))))
    ratio = min(direct,normalized) if normalized is not None else direct
    detail = dict(D_lower=Dlo,D_upper=Dhi,E_lower=Elo, centered_radius=vector_rad,
                  mass_radius=mass_rad, paid_arithmetic_residual=paid_residual,
                  direct_RMS_upper=direct, nearest_word_RMS_upper=normalized,
                  used_mass_intersection=intersect_low<=intersect_high, ratio=ratio)
    return ratio,x32,detail


def ordinary_unopened(boxes,paid,known,observed):
    closed = np.zeros(len(boxes[0]["upper"]))
    revealed = np.stack([r[1] for r in observed.values()],axis=1) if observed else np.empty((len(closed),0))
    known_lo = sum_low(np.concatenate((known[0],revealed),axis=1),axis=1)
    for region,state in zip(boxes,paid,strict=True):
        start,span = region["node"]
        missing = span-len(state.row_mark)-int(start==0 and 0 not in state.row_mark)
        assert missing>=0
        if missing:
            closed = iv.up(closed+iv.up(missing*region["upper"]))
    return [unit_up(F(float(b))/(F(float(b))+F(float(known_lo[h]))))
            if b else 0. for h,b in enumerate(closed)]


def run(writer,q,unsealed_k,values,seed,target,refinements,policy,key_budget,dense):
    norm = SummaryReads(writer)
    kv = writer.backing.reader(unsealed_k)
    v = ValueReads(values,norm.pool)
    center = norm.center
    pool,n = norm.pool,norm.pool+len(unsealed_k)
    known_ids = np.r_[0,np.arange(pool,n,dtype=np.int64)]
    known_k = kv[known_ids]
    known_v = np.concatenate((v.rows([0]),v.tail))
    qh = len(q)
    spent = lambda: sum(norm.ledger().values())+kv.paid_bytes()
    history,details = [],{}
    read_count = 1
    read_set = {0}
    policy_target = int(target)
    rng = Random(seed)
    box_marks = []
    try:
        origin,known,tau,boxes = plan(q,norm,known_k,policy_target,refinements,policy)
        box_marks = [RegionMarks(*b["node"]) for b in boxes]
        details = dict(
            origin=origin.tolist(),thresholds=tau.tolist(),
            frontier=[dict(address=b["node"],lower=b["lower"].tolist(),upper=b["upper"].tolist()) for b in boxes],
        )
        cache = {}
        earned = {}
        upper_core = float(iv.up(iv.norm_bounds(known_v[:1])[1][0]**2))
        for stage in range(tau.shape[1]):
            t = tau[:,stage]
            if spent() >= key_budget:
                raise DenseNeeded("paid sparse key budget")
            counts = []
            for b,mark in zip(boxes,box_marks,strict=True):
                rate = float(np.max(iv.up(b["upper"]/t)))
                p = dyadic_majorant(rate)
                counts.append(float(p)*mark.span)
            stats = dict(level=stage,expected_exposed_rows=counts,proposed=0,heads=[])
            history.append(stats)
            admissible = len(read_set)+int(sum(counts))
            if admissible > key_budget//LINE and not cache:
                raise DenseNeeded("proposal budget before marks")
            rows_new,marks_new = [],[]
            for b,mark in zip(boxes,box_marks,strict=True):
                p = dyadic_majorant(float(np.max(iv.up(b["upper"]/t))))
                for row,uniform in mark.take(max(mark.t,p),rng):
                    if row==0:
                        continue
                    if spent()+5*LINE*(len(rows_new)+1) > key_budget:
                        raise DenseNeeded("candidate budget before original row read")
                    rows_new.append(row)
                    marks_new.append(uniform)
            if rows_new:
                bought = kv[rows_new]
                read_count += len(rows_new)
                read_set.update(rows_new)
                _,sl,sh,wn = operand = score_rows(q,bought,origin)
                for k,row in enumerate(rows_new):
                    cache[row]=(operand[0][:,k],sl[:,k],sh[:,k],wn[:,k],marks_new[k])
            stats["proposed"] = len(rows_new)
            ids = sorted(cache)
            hit_state = {}
            for h in range(qh):
                if h in earned:
                    continue
                selected = [i for i in ids if cache[i][4].hit(cache[i][0][h],origin[h],t[h],
                                                            cache[i][1][h],cache[i][2][h])]
                selected_k = tuple(np.asarray([cache[i][j][h] for i in selected],dtype=float) for j in (1,2,3))
                values_h = v.rows(selected)
                bound,word,guard = check(h,t[h],boxes,known,known_v,upper_core,center,selected_k,values_h)
                hit_state[h]=selected
                stats["heads"].append(dict(head=h,hits=len(selected),guard=guard,hit_sha256=sha256(
                    np.asarray(selected,dtype="<u8").tobytes()).hexdigest()))
                if F(bound)<=EPS:
                    earned[h]=(stage,word,bound,selected)
            if len(earned)==qh:
                result = np.stack([earned[h][1] for h in range(qh)])
                raw_ordinary = ordinary_unopened(boxes,box_marks,known,cache)
                details.update(max_ordinary_unopened_upper=max(raw_ordinary),ordinary_unopened_upper=raw_ordinary,
                               stops=[earned[h][0] for h in range(qh)],
                               original_RMS_ceiling=[earned[h][2] for h in range(qh)])
                observer=(origin, tau, cache, box_marks, earned, read_set.copy())
                break
        else:
            raise DenseNeeded("directed FP32 gate exhausted")
        fallback = None
    except (DenseNeeded,ArithmeticError,ValueError) as reason:
        fallback = str(reason)
        read_count_before = read_count
        full_k = kv[:n]
        full_v = np.concatenate((v.rows(list(range(pool))),v.tail))
        result,dense_bound = dense(q,decode(full_k),full_v,iv,gate)
        details.update(stops=None,original_RMS_ceiling=dense_bound,ordinary_unopened_upper=[0.]*qh,
                       max_ordinary_unopened_upper=0.)
        observer = None
        read_count = n
        details["read_rows_before_dense"] = read_count_before
    clock_bits = sum(m.gap_bits + sum(u.bits.size for u in m.row_mark.values()) for m in box_marks)
    row = dict(
        pool=pool,visible=n,policy=policy,target=target,refinements=refinements,
        K_B=spent(),V_B=n*WORD_ROW if fallback else v.paid_bytes(),norm_B=0,
        query_summary=norm.ledger(),exact_backing=kv.ledger(),
        mark_bits=clock_bits,marks_stored=sum(len(m.row_mark) for m in box_marks),
        geometric_inversions=sum(m.gaps for m in box_marks),reader_rows=read_count,
        fallback=fallback,visits=history,output_sha256=sha256(result.astype("<f4").tobytes()).hexdigest(),**details,
    )
    return result,row,observer
