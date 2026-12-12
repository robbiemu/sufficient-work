"""Review-only causal acquisition, direct absolute-knot mass bounds and deterministic issuance."""
from __future__ import annotations

from dataclasses import dataclass
from math import isqrt

import numpy as np

from arithmetic import D, I64, T, ExpFloors, cheap_dot, decode, digest, grid, ids_digest, issued, tape, upward


KINDS = ("mass_1_over_40","RMS_value")


class KeyPort:
    def __init__(self, words, exponent, q):
        self.words = words
        self.exponent = exponent
        self.q = q
        self.seen = np.zeros(len(words),bool)
        self.dots = np.zeros((len(words),2),dtype="i8")

    def read(self, indices):
        ids = np.atleast_1d(indices)
        ids = ids[~self.seen[ids]]
        if len(ids):
            self.dots[ids] = cheap_dot(decode(self.words[ids],self.exponent),self.q.T)
            self.seen[ids] = True

    def clone(self):
        other = KeyPort(self.words,self.exponent,self.q)
        other.seen,other.dots = self.seen.copy(),self.dots.copy()
        return other


@dataclass
class Stage:
    source: KeyPort
    maximum: np.ndarray
    raw_upper: np.ndarray
    cap: np.ndarray
    floor: np.ndarray
    seed: np.ndarray
    rank: np.ndarray
    refined: np.ndarray
    open_order: tuple
    tape_B: int
    tape_sha: str | None
    before_marks: np.ndarray


def support(b, parts, q):
    c = b.code if parts==16 else b.code//4
    lower = parts*b.lo + c*b.span
    # Max of q*x on the signed per-coordinate interval.
    offsets = (np.maximum(q,0)*b.span).sum(1)
    return -((-cheap_dot(lower,q.T)-offsets)//parts)


def caps(oracle, maximum, scores):
    low = np.column_stack([oracle.ticks(int(m),scores[:,h]) for h,m in enumerate(maximum)])
    return low,np.minimum(T,low+1)


def open_stage(blocks, bins, source, oracle, layer, n, marked):
    pool = len(blocks)*D
    tail = np.arange(pool,n)
    # Fine payload is available only when a paid four-row line is made visible.
    # These arrays simulate immutable byte backing on both sides of that port.
    coarse = np.concatenate([support(b,4,source.q) for b in blocks])
    fine = np.concatenate([support(b,16,source.q) for b in blocks])
    paid = np.full(pool//4,bins==16)
    score = (fine if bins==16 else coarse).copy()

    def purchase_lines(pages):
        pages = np.atleast_1d(pages)
        if len(pages):
            paid[pages] = True
            ids = (4*pages[:,None]+np.arange(4)).ravel()
            score[ids] = fine[ids]

    source.read(tail)
    opens = []
    for h in (0,1):
        rows = []
        best = int(source.dots[source.seen,h].max())
        pre = int(paid.sum())
        while True:
            ids = np.flatnonzero(~source.seen[:pool])
            if not len(ids):
                break
            i = int(ids[np.argmax(score[ids,h])])
            if score[i,h] <= best:
                break
            if not paid[i//4]:
                purchase_lines(i//4)
                continue
            rows.append(i)
            source.read(i)
            best = max(best,int(source.dots[i,h]))
        opens.append((len(rows),int(paid.sum())-pre,ids_digest(rows)))
    maximum = source.dots[source.seen].max(0)
    before = source.seen.copy()

    def effective():
        known = source.seen[:pool]
        v = score.copy()
        v[known] = source.dots[:pool][known]
        return v

    if marked:
        marks,raw = tape(layer,n,pool)
        lo,_ = caps(oracle,maximum,effective())
        tentative = np.flatnonzero((lo>=marks[:,None]).any(1))
        purchase_lines(np.unique(tentative//4))
        lo,_ = caps(oracle,maximum,effective())
        proposals = np.flatnonzero((lo>=marks[:,None]).any(1))
        source.read(proposals)
    else:
        raw = b""
        proposals = np.array([],dtype=int)
    known_lo = np.zeros_like(source.dots)
    known_lo[source.seen] = caps(oracle,maximum,source.dots[source.seen])[0]
    hits = (proposals[(known_lo[proposals]>=marks[proposals,None]).any(1)] if marked else proposals)
    seed = np.r_[hits,tail]
    rowcap = caps(oracle,maximum,score)[1]
    remain = np.flatnonzero(~source.seen[:pool])
    order = remain[np.lexsort((remain,-rowcap[remain].max(1)))]
    return Stage(source,maximum,score,rowcap,known_lo,seed,order,paid,tuple(opens),
                 len(raw),digest(raw) if marked else None,before)


class AggregateBlock:
    """Independent absolute exponent evaluation at every distinct row/knot."""
    def __init__(self, b, parts, q, maximum, support_row, oracle, known_cap):
        self.F = parts*512
        v = q*b.span
        coef = b.code if parts==16 else b.code//4
        off = int(cheap_dot(b.lo,q))*self.F
        self.proxy = np.array([off+int(x) for x in cheap_dot(256*(2*coef+1)+b.mean[parts],v)],dtype=object)
        self.energy = b.radius[parts]**2 * sum(int(t)**2 for t in v)
        top = self.F*int(maximum)
        cut = np.array([self.F*min(int(maximum),int(t)) for t in support_row],dtype=object)
        gap = max(0,max(int(t) for t in cut-self.proxy))
        self.th = tuple(upward(gap*k,32) for k in range(33))
        self.cap = known_cap
        prev_lo = np.zeros(D,dtype="i8")
        inc = []
        prev_t = 0
        for j, t in enumerate(self.th):
            at = np.minimum(cut,self.proxy+t)
            gap_ticks = np.fromiter((oracle.floor(top-int(x)) for x in at),dtype="i8",count=D)
            hi = np.minimum(T,gap_ticks+1)
            if j == 0:
                self.base = hi
            else:
                live = (self.proxy+prev_t < cut) & (prev_t != t)
                inc.append(np.where(live,hi-prev_lo,0))
            prev_lo,prev_t = gap_ticks,t
        self.jumps = np.asarray(inc)
        assert np.all(self.jumps>=0)

    def unknown(self, seen, dots, norm, powers=(0,1)):
        ids = np.flatnonzero(~seen)
        if not len(ids):
            return [(0,0) for _ in powers]
        q = self.energy - sum((self.F*int(dots[i])-int(self.proxy[i]))**2 for i in np.flatnonzero(seen))
        assert q >= 0
        counts = np.array([min(len(ids),q//(int(k)+1)**2) for k in self.th[:-1]])
        mask = np.arange(len(ids))[None,:] < counts[:,None]
        result = []
        for power in powers:
            weight = None
            if power:
                weight = norm[ids]
                if power == 2:
                    weight = np.array([int(w)**2 for w in weight],dtype=object)
            bound = int(self.cap[ids].max())*len(ids)*(1 if weight is None else max(map(int,weight)))
            cast = object if bound>I64 else "i8"
            c,b,j = self.cap[ids].astype(cast),self.base[ids].astype(cast),self.jumps[:,ids].astype(cast)
            if weight is not None:
                w = weight.astype(cast)
                c,b,j = c*w,b*w,j*w
            cap = int(c.sum())
            if mask.any():
                largest = np.sort(j,axis=1)[:,::-1]
                s = sum(map(int,np.where(mask,largest,0).sum(axis=1)))
            else:
                s = 0
            result.append((cap,min(cap,int(b.sum())+s)))
        return result


@dataclass
class Sum:
    a: int=0
    err: int=0
    s: int=0
    s2: int=0
    es: int=0

    def add(self, l, n):
        l,n = int(l),int(n)
        delta = int(l<T)
        self.a += l
        self.err += delta
        self.s += l*n
        self.s2 += l*n*n
        self.es += delta*n


def stats(rows, weights, norms):
    z = Sum()
    for i in rows:
        z.add(weights[i],norms[i])
    return z


def pass_test(kind,z,u,us):
    if z.a <= 0:
        return False
    if kind == KINDS[0]:
        return 39*u<=z.a
    e = u+z.err
    if u==0 and 512*e<=z.a:
        return True
    if z.s2<=0 or e>z.a:
        return False
    x = z.a*(us+z.es)+e*z.s
    return (64500*x)**2 <= (2944**2)*z.a**3*z.s2


def short_prefix(kind, seed, known, exact, weights, norms, u, us, seed_z=None, all_z=None):
    """Search all prefixes when the seed or all-known checkpoint opens."""
    seed_z = seed_z or stats(seed,weights,norms)
    all_z = all_z or stats(known,weights,norms)
    z = Sum(**vars(seed_z))
    missing = u + all_z.a+all_z.err-z.a-z.err
    nw = us + all_z.s+all_z.es-z.s-z.es
    seed_pass = pass_test(kind,z,missing,nw)
    if seed_pass:
        return seed.copy(),z,missing,nw
    if not pass_test(kind,all_z,u,us):
        return None
    rest = np.setdiff1d(known,seed,assume_unique=True)
    ordered = rest[np.lexsort((rest,-exact[rest]))]
    for pos,i in enumerate(ordered,start=1):
        l,n = int(weights[i]),int(norms[i])
        upper = l+int(l<T)
        z.add(l,n)
        missing -= upper
        nw -= upper*n
        if pass_test(kind,z,missing,nw):
            return np.r_[seed,ordered[:pos]],z,missing,nw
    raise AssertionError("all-known gate passed but final prefix failed")


class Observer:
    def __init__(self, keys, q, qexp, exponent, values, oracle):
        self.exponent = exponent
        self.dots = cheap_dot(decode(keys,exponent),q.T)
        self.maximum = self.dots.max(0)
        self.lo,self.hi = caps(oracle,self.maximum,self.dots)
        self.values = values
        self.ve = grid(values)
        vi = decode(values,self.ve)
        ns = vi.astype(object)
        energies = np.sum(ns*ns,1)
        self.metric = []
        for h in (0,1):
            lo = self.lo[:,h].astype(object)
            err = (self.hi[:,h]-self.lo[:,h]).astype(object)
            self.metric.append((int(lo.sum()),int(err.sum()),lo @ ns,err @ np.abs(ns),int(lo @ energies)))

    def original(self,h,ids,words):
        a,err,num,err_abs,energy = self.metric[h]
        scale = 1 << (149+self.ve)
        cert = 0
        for k,w in enumerate(words):
            w = int(w)
            sign,raw = divmod(w,1<<31)
            ex,frac = divmod(raw,1<<23)
            y = frac if ex == 0 else ((1<<23)+frac)<<(ex-1)
            if sign:
                y = -y
            b = abs(int(num[k])*scale-a*y)+int(err_abs[k])*scale+err*abs(y)
            cert += b*b
        den = a*energy*scale*scale
        if den:
            r = isqrt(cert*10**16//den)
            rms = r + int(r*r*den<cert*10**16)
        else:
            assert not np.any(words & 0x7fffffff)
            active = np.any((self.values & 0x7fff) != 0,axis=1)
            numer = sum(map(int,self.hi[active,h]))
            r = isqrt(numer*10**16//a)
            rms = r+int(r*r*a<numer*10**16)
        retain = np.zeros(len(self.values),bool)
        retain[ids] = True
        omitted = sum(map(int,self.hi[~retain,h]))
        return omitted,rms


def verify_answer(receipt, kind, head, count, answer, seen, source, weights, norms, observer):
    ids,z,u,us = answer
    assert (receipt["additional_K_probes"],receipt["source_keys_at_stop"],receipt["retained_rows"])==(
        count,int(seen.sum()),len(ids))
    assert ids_digest(ids)==receipt["retained_ID_order_sha256"]
    assert (z.a,z.err,u)==(receipt["retained_lower_ticks"],receipt["retained_rounding_allowance_ticks"],
                           receipt["unopened_upper_ticks"])
    if kind==KINDS[1]:
        assert (z.s,z.s2,z.es,us)==(receipt["retained_lower_weight_times_norm"],receipt["retained_lower_weight_times_squared_norm"],
                                     receipt["retained_rounding_times_norm"],receipt["unopened_upper_weight_times_norm"])
    assert np.all(seen[ids])
    # Only the chosen original values are supplied to the issuer.
    words = issued(observer.values[ids],weights[ids])
    assert digest(words.tobytes())==receipt["FP32_sha256"]
    true_omitted,rms = observer.original(head,ids,words)
    assert true_omitted==receipt["dense_omitted_upper_ticks"] and true_omitted<=u
    assert rms<=receipt["dense_original_RMS_error_upper_times_1e8"]
    if kind==KINDS[1]:
        assert rms<=5_000_000
    else:
        assert 39*true_omitted<=z.a
    return {"probe":count,"retained":len(ids),"rms_upper_x1e8":rms,
            "kept_order":ids_digest(ids),"word_sha256":digest(words.tobytes())}
