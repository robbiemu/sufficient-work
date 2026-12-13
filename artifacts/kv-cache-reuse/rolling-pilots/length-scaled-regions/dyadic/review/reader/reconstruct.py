"""Independent checks of the two 64K interior Bennett runs. Run from repo root."""
from collections import deque
from fractions import Fraction as F
import hashlib
import json
import math
from pathlib import Path
import random
import sys
from types import SimpleNamespace

import numpy as np

packet, raw, reports = map(Path, sys.argv[1:4])
assert __debug__
sys.path.insert(0, str(packet))
from issue import Run
from dyadic_index import Writer
from bounds import Access, Bounds

S, W = 1 << 64, 1 << 112
PILOTS = Path("artifacts/kv-cache-reuse/rolling-pilots")
CASE = "pg19-65536"
digest = lambda x: hashlib.sha256(x.tobytes()).hexdigest()
def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def decode(u):
    """Use sign, exponent and significand directly, including signed zero."""
    e, m = (u.astype("i4") >> 7) & 255, u & 127
    assert np.all(e != 255)
    return np.copysign(np.ldexp(np.where(e, m+128, m).astype(float),
                                np.maximum(1, e) - 134), np.where(u >> 15, -1., 1.))


def lattice(v):
    for e in range(-21, -60, -1):
        z = np.ldexp(v, -e)
        if np.all(np.rint(z) == z):
            assert abs(z).max() < 2**61
            return z.astype("i8"), e
    raise AssertionError("outside pilot lattice")


def enclosure(gap, scale):
    """Enclose exp(-gap 2^scale / sqrt(128)) in exact 2^-112 ticks."""
    if not gap:
        return W, W
    assert gap > 0
    q = math.isqrt(gap * gap << (2 * (112 + scale - 9) - 7))
    assert q+1 <= W//8
    # Evaluate exp(-q/W). Horner truncation costs <8/7 ticks in total.
    # Degree-19 Taylor remainder and input truncation each cost <1 tick.
    p = W
    for k in range(19, 0, -1):
        p = W - q*p//(k*W)
    l, u = p-4, p+4
    for _ in range(9):
        l, u = l*l >> 112, (u*u+W-1) >> 112
    assert 0 < l <= u
    return l, min(W, u)


def oracle(q, k, ret):
    qi, qe = lattice(q)
    ki, ke = lattice(k)
    assert 256 * int(abs(qi).max()) * int(abs(ki).max()) < 2**63
    dots = qi @ ki.T
    origins = dots[:, ret].max(1)
    ticks = np.array([enclosure(int(x), qe+ke) for x in
                      (origins[:, None] - dots).flat], dtype=object).reshape(4, len(k), 2)
    return dots, qe+ke, ticks[:, :, 0], ticks[:, :, 1]


class Lines(np.ndarray):
    """Trap all physical stage, metadata and payload selections under LineBuffer."""
    def __new__(cls, src, trace, name):
        x = src.view(cls)
        x.trace, x.name, x.width, x.staged = trace, name, x.strides[0], set()
        assert x.width in (4, 16, 32, 256, 512) and x.flags.c_contiguous
        return x

    def __array_finalize__(self, parent):
        if parent is not None:
            self.__dict__.update(getattr(parent, "__dict__", {}))

    def __getitem__(self, ids):
        packed = self.width == 32
        if isinstance(ids, slice):
            assert ids == slice(None, len(self), None)
            if packed:  # reshape only. No backing read until the advanced index.
                return super().__getitem__(ids)
            assert self.name in ("rails","balls","nodes")
            rows = np.arange(len(self))
        else:
            assert isinstance(ids, np.ndarray) and ids.ndim == 1
            assert self.strides[0] == (128 if packed else self.width)
            assert np.array_equal(ids,np.unique(ids))
            rows = ids
        assert np.all((0 <= rows) & (rows < len(self)))
        self.trace.append((self.name, rows.copy()))
        blocks = set(map(int, rows if packed else rows//max(1,128//self.width)))
        assert not (blocks & self.staged), "backing reread"
        self.staged.update(blocks)
        return np.asarray(super().__getitem__(ids))

    def size(self):
        return len(self.staged)*max(128, self.width)


def staged_run(writer, q, phase, seed, doc):
    n, m, trace = writer.n, writer.m, []
    plane = lambda data, name: Lines(data, trace, name)
    # Expose only the live phase, a header and a norm. No reference to the
    # original writer reaches Run except through these intercepted requests.
    cache = SimpleNamespace(n=n, m=m, page=128, width=8, disabled=None,
        base=writer.base.copy(), phases={phase:writer.phases[phase].copy()},
        max_k=writer.max_k, max_v=writer.max_v,
        rails=plane(writer.rails[:m//128], "rails"), balls=plane(writer.balls[:m//128], "balls"),
        nodes={phase:plane(writer.nodes[phase][:m//8], "nodes")},
        k=plane(writer.k[:n], "raw_keys"), v=plane(writer.v[:n], "values"),
        stages=[plane(stage[:m], f"prefix_{t+1}") for t, stage in enumerate(writer.stages)])
    run = Run(cache, q, phase, seed)
    assert run.log == doc and doc["issued"] and not doc["grid"]["terminal_enabled"]
    assert [k for k, _ in trace[:6]] == ["raw_keys","values","rails","balls","nodes","prefix_1"]
    assert np.array_equal(trace[0][1], np.r_[0, m:n]) and np.array_equal(trace[0][1], trace[1][1])
    expected = set()
    reads = []
    for _, _, bought in run.bands:
        new = set(map(int,bought//4)) - expected
        if new:
            reads.append(sorted(new))
        expected.update(new)
    assert [i.tolist() for k,i in trace if k=="prefix_1"] == reads
    items = [cache.k, *cache.stages, cache.rails, cache.balls, cache.nodes[phase]]
    bill = {z.name:z.size() for z in items}
    bill.update(descriptor=128, shared_bank=cache.base.nbytes, phase=cache.phases[phase].nbytes)
    assert bill == doc["traffic"]["K_terms_B"] and cache.v.size() == doc["traffic"]["V_B"]
    assert sum(bill.values()) + cache.v.size() == doc["traffic"]["joint_B"]
    return run, trace


class Bits:
    """Reproduce the pilot source in halves of 64-bit words."""
    def __init__(self, seed):
        self.rng = random.Random(seed)
        self.stream = deque()
        self.calls = self.gap = self.mark = 0

    def take(self, n):
        while n//32 > len(self.stream):
            w = self.rng.getrandbits(64)
            self.calls += 1
            self.stream.extend((w >> 32, w & 0xffffffff))
        return sum(self.stream.popleft() << i for i in range(n-32, -1, -32))

    def uniform(self, a, b):
        n, r = 64, self.take(64)
        while True:
            lower = (a << n) + (b-a)*r
            l, u = [float(F(x, S << n)) for x in (lower, lower + b-a)]
            if l == u:
                self.mark += n
                return l
            assert n < 1280
            n, r = n+32, (r << 32) + self.take(32)

    def failures(self, m, a, b):
        if b == S:
            return 0
        w = self.take(64)
        self.gap += 64
        # Width eight. Compare with every consecutive *exact* survival power.
        for i in range(1, m+1):
            lhs, rhs = S*(S-b)**i, (S-a)**i
            if w*rhs > lhs:
                return i-1
            assert (w+1)*rhs <= lhs
        return m


def independent_tape(run, rec, tau):
    doc, pop = rec["reader"], rec["population"]
    bits = Bits(doc["seed"])
    m = run.m
    ticks = [0] * (m//8)
    marks = np.full(m, np.nan)
    bands = []
    for j, stage in enumerate(doc["attempts"]):
        active = stage["active"]
        old_tau = np.nextafter(tau[active, j], -np.inf)
        p = np.nextafter(run.b.hi[active] / old_tau[:,None], np.inf).max(axis=0)
        fresh = {}
        for r, rate in enumerate(p):
            a = ticks[r]
            b = min(S, math.ceil(F(float(rate))*S))
            if b <= a:
                continue
            pool = [i for i in range(max(1, 8*r), 8*r+8) if math.isnan(marks[i])]
            while pool:
                skip = bits.failures(len(pool), a, b)
                if skip == len(pool):
                    break
                fresh[pool[skip]] = (a, b)
                pool = pool[skip+1:]
            ticks[r] = b
        for i, band in fresh.items():
            marks[i] = bits.uniform(*band)
        assert list(fresh) == run.bands[j][2].tolist()
        bands.append(np.isfinite(marks))
    paid = doc["random"]
    assert not paid["gap_retries"] and not paid["mark_interval_calls"]
    assert (bits.mark, bits.gap, bits.calls*64, len(bits.stream)*32) == (
        paid["mark_bits"], paid["gap_bits"], paid["random_bits"], paid["unused_reservoir_bits"])
    assert np.array_equal(marks[run.proposed], run.marks)
    for i in np.flatnonzero(~bands[-1]):
        marks[i] = bits.uniform(ticks[i//8] if i else 0, S)
    assert digest(marks) == pop["complete_mark_sha256"]
    assert bits.calls*64 == paid["random_bits"] + pop["checker_random"]["random_bits"]
    return marks, bands


def check_wire(w, k, phase):
    """Decode the actual split row bit strings and check their defining cells."""
    bits = w.base["bits"].astype(int)
    sizes = [bits[0], bits[1]-bits[0]]
    B = w.base["basis"].astype(float)
    rec = w.phases[phase]
    a, g, pi = [rec[name].astype(float) for name in ("a","g","pi")]
    slack = [math.inf]*4
    for begin in range(0, w.m, 4096):
        end = min(begin+4096, w.m)
        pages = slice(begin//128, end//128)
        z, e = lattice(k[begin:end])
        assert int(abs(z).max())*int(abs(B).max())*128 < 2**53
        x = np.ldexp(z.astype(float) @ B.T, e-12)
        if begin == 0:
            x[0] = x[1]
        page = x.reshape(-1,128,128)
        rails = w.rails[pages].astype(float)
        assert np.array_equal(rails[:,0], np.floor(page.min(1)*64))
        assert np.array_equal(rails[:,1], np.ceil(page.max(1)*64))
        delta = page - rails.mean(axis=1)[:,None,:]/64
        radii = np.linalg.norm((delta*g).reshape(-1,4,32), axis=-1)
        support = delta.reshape(-1,128) @ a.T + radii @ pi.T
        nodes = w.nodes[phase][begin//8:end//8].astype(float)
        slack[0] = min(slack[0], float((nodes[:,:4]-radii.reshape(-1,8,4).max(1)).min()))
        slack[1] = min(slack[1], float((nodes[:,4:]-support.reshape(-1,8,4).max(1)).min()))
        code = np.zeros_like(x)
        for t, sz in enumerate(sizes):
            cols = np.unpackbits(w.stages[t][begin:end], axis=1, bitorder="little")
            start = 0
            for j, b in enumerate(sz):
                code[:,j] *= 2**b
                code[:,j] += cols[:,start:start+b] @ (1 << np.arange(b))
                start += b
            assert start == 256
            step = np.ldexp((rails[:,1]-rails[:,0])/64, -bits[t])
            mid = rails[:,0,None,:]/64 + (code.reshape(page.shape)+.5)*step[:,None,:]
            gap = abs(page-mid)
            assert np.all(gap <= step[:,None,:]/2)
            norm = np.linalg.norm(2*gap/np.where(step==0,1.,step)[:,None,:], axis=-1)
            slack[2+t] = min(slack[2+t], float((w.balls[pages,t]-norm.max(1)).min()))
    assert min(slack) >= 0, slack
    return dict(witness_min_slack=slack,
                negative_supports=int((w.nodes[phase][:w.m//8,4:]<0).sum()))


def check_bound(run, w, l, u, tau, marks, bands, trace):
    m, n = run.m, run.n
    raw = np.zeros(n, bool)
    raw[run.retained] = True
    exact_ids = np.arange(1,m)
    page = exact_ids//8
    assert np.all(run.b.lo[:,page] <= l[:,exact_ids]) and np.all(run.b.hi[:,page] >= u[:,exact_ids])
    b = Bounds(Access(w), run.q, run.origins, run.log["phase"])
    old, cap, slacks = None, [], []
    for t in range(2):
        old, lo, hi = b.refine(exact_ids, t, old)
        assert np.all(lo <= l[:,exact_ids]) and np.all(hi >= u[:,exact_ids])
        cap.append(np.pad(hi, ((0,0),(1,0))))
        slacks.append(float((hi-u[:,exact_ids]).min()))
    asked = dict(prefix_1=np.zeros(m,bool), prefix_2=np.zeros(m,bool), raw_keys=raw)
    stages = run.log["attempts"]
    for j, stage in enumerate(stages):
        active = stage["active"]
        lower = np.nextafter(tau[active,j], -np.inf)
        cut = np.nextafter(np.outer(lower, np.nextafter(marks, -np.inf)), -np.inf)
        second = bands[j] & (cap[0][active] >= cut).any(axis=0)
        keys = second & (cap[1][active] >= cut).any(axis=0)
        assert keys.sum() == stage["exact_trials"]
        asked["prefix_1"] |= bands[j]
        asked["prefix_2"] |= second
        raw[:m] |= keys
    for name, expected in asked.items():
        ids = np.unique(np.concatenate([i for k,i in trace if k==name]))
        if name.startswith("prefix"):
            rows = sorted(run.access.prefix_rows[int(name[-1])-1])
            assert np.array_equal(rows,np.flatnonzero(expected))
            assert np.array_equal(ids,np.unique(np.asarray(rows)//4))
        else:
            assert np.array_equal(ids, np.flatnonzero(expected))
    skip = ~bands[-1].reshape(-1,8).any(axis=1)
    assert int(skip.sum()) == run.log["regions_without_prefix"]
    touched = raw[:m].reshape(-1,8).any(axis=1)
    return raw, dict(rows_checked=m-1, min_prefix_upper_slack=slacks, whole_no_prefix=int(skip.sum()),
                     whole_no_prefix_or_raw=int((skip & ~touched).sum()), regions=m//8)


def matched_split(k, q, origin, m, marks, theta, doc):
    """Derive 2+1+1 lines directly from physical BF16 extrema and rank counts."""
    finite = decode(np.arange(65536,dtype="<u2")[(np.arange(65536) & 32640)!=32640])
    finite.sort()
    width = np.arange(65536)
    width = np.array([int(x).bit_length() for x in width])
    decisions, rank_widths, min_gap = [], [], math.inf
    cut = np.log(np.outer(theta, marks))
    pos, neg = np.maximum(0., q), np.minimum(0., q)
    for a in range(0,m,128):
        x = k[a:a+128]
        lo, hi = x.min(0), x.max(0)
        passed = []
        for depth in (2,3,4):
            bins = 2**depth
            step = (hi-lo)/bins
            label = sum((x >= lo + step*j).astype(int) for j in range(1,bins))
            low, high = lo + step*label, lo + step*(label+1)
            assert np.all((low <= x) & (x <= high))
            if depth == 3:
                first = np.searchsorted(finite, low, "left")
                last = np.searchsorted(finite, high, "right")-1
                assert np.all(last >= first)
                rank_widths.extend(((width[last-first].sum(1)+7)//8).tolist())
            margin = ((pos @ high.T + neg @ low.T - origin[:,None])/math.sqrt(128)
                      - cut[:,a:a+128]).max(axis=0)
            min_gap = min(min_gap, float(abs(margin).min()))
            passed.append(margin >= 0)
        decisions.append(passed)
    assert min_gap > 1.e-8
    planes = np.concatenate(decisions, axis=1)
    planes[:,0] = False
    coarse, mid, exact = (np.flatnonzero(x) for x in np.logical_and.accumulate(planes))
    exact = np.r_[0,exact]
    ranks, at = set(), 0
    for i, size in enumerate(rank_widths):
        if i % 128 == 0:
            at = ((at+127)//128)*128
        if i == 0 or planes[:,i].all():
            if size:
                ranks.update(range(at//128, (at+size-1)//128+1))
        at += size
    assert ((at+127)//128)*128 == doc["fallback"]["K_terms"]["rank_B"]
    lines = dict(base_B=range(36*m//128), directory_B=range(((m//128+1)*8+127)//128),
                 third_B=set(coarse//8)|{0}, fine_B=set(mid//8), rank_B=ranks,
                 checkpoint_directory_B=set(exact//512), tail_B=range(2*m,2*len(k)), retained_id_B=[])
    bills = {k:len(v)*128 for k,v in lines.items()}
    assert bills == doc["K_terms"], (bills, doc["K_terms"])
    assert sum(bills.values()) == doc["K_B"]
    for name, numbers in lines.items():
        assert digest(np.array(sorted(numbers),dtype="<u4")) == doc["sparse"]["line_ids_sha256"][name]
    return dict(K_B=sum(bills.values()), min_split_log_margin=min_gap, matched_lines=sum(map(len,lines.values())))


def upper_root(num, den):
    # Strict upper, in units of 10^-12, for sqrt(num / den).
    return (math.isqrt((int(num)*10**24)//int(den))+1)/1.e12


def actual_error(v, e, l, u, output):
    """Rational error enclosure using original values and full weight intervals."""
    n = len(v)
    D, E, N = l.sum(1), np.zeros(4, object), np.zeros((4,128), object)
    for j in range(0, n, 2048):
        x, w = v[j:j+2048].astype(object), l[:,j:j+2048]
        E += w @ (x*x).sum(1)
        N += w @ x
    err, A = [], 1 << (-e)
    for h in range(4):
        gap, peak = (u[h]-l[h]).sum(), int(abs(v).max())
        z = [F(float(y))*A for y in output[h]]
        upper = sum((abs(x-D[h]*a)+gap*(peak+abs(a)))**2 for x,a in zip(N[h],z))
        assert 400*upper <= D[h]*E[h]
        err.append(upper_root(upper.numerator, upper.denominator*D[h]*E[h]))
    return err


def sample(v, e, l, u, known, light, tau):
    """Round the exact-interval Horvitz–Thompson estimate with a midpoint proof."""
    vals = v[np.r_[known,light]].astype(object)
    coeff = np.r_[l[known]*tau.denominator, np.full(len(light), W*tau.numerator, object)]
    den = sum(coeff)
    num = coeff @ vals
    gap = sum((u[known]-l[known])*tau.denominator)
    peak = int(abs(vals).max())
    words = np.array([math.ldexp(a/den, e) for a in num], dtype="<f4")
    for sign in (-1,1):
        neighbor = np.nextafter(words, np.float32(sign*np.inf))
        for y,x,p in zip(num,words,neighbor):
            midpoint = (F(float(x))+F(float(p))) * (1 << (-e-1))
            assert sign*(den*midpoint-y) > gap*(peak+abs(midpoint))
    return words


def invert(f, target, lo, hi):
    for _ in range(80):
        mid = (lo+hi)*.5
        if f(mid) < target:
            lo = mid
        else:
            hi = mid
    return (lo+hi)*.5


def poisson(x, budget, side):
    if x == 0:
        return budget if side>0 else 0.
    return invert(lambda d:side*(x*math.log(x/d)+d-x), side*budget,
                  x if side>0 else 0., 4*(x+budget) if side>0 else x)


def guard(w, v, light, ell, theta, vmax, x):
    """Independent near-real Bennett evaluation, using bisections and point estimates."""
    log, norm = math.log, np.linalg.norm
    L, M, T = [log(i*400) for i in (6,12,4)]
    D = math.fsum(w)
    center = w @ v / D
    R = vmax + norm(center)
    k = len(light)
    d0 = D + max(theta*poisson(k,M,-1), math.fsum(ell))
    mu = poisson(k,M,1)
    d1 = D + theta*mu
    z = np.sum(light**2, axis=1)
    Q = w @ np.sum(v**2, axis=1) + max(ell@z, theta*vmax**2*poisson(z.sum()/vmax**2, L, -1))
    observed = (1.-ell/theta) @ np.sum((light-center)**2, axis=1) / R**2
    B = theta*R
    variance = B*B*min(mu,poisson(observed,L,1))
    f = lambda y: (1+y)*math.log1p(y)-y
    target = T*B*B/variance
    high = 1.
    while f(high) < target:
        high *= 2
    radius = (variance/B)*invert(f,target,0.,high)
    A = D + theta*k
    residual = norm(w @ (v-x) + theta*(light-x).sum(0))
    ratio = max((residual + radius + abs(A-d)*norm(x-center))/math.sqrt(d*Q) for d in (d0,d1))
    return ratio, d0, Q, radius, residual


def compare_masks(run, trace, rec, lo, hi, marks, tau, v, vi, e, L, U):
    m, n, doc = run.m, run.n, rec["reader"]
    up = lambda a: np.nextafter(a, np.inf)
    down = lambda a: np.nextafter(a, -np.inf)
    sentinel = len(doc["attempts"])
    first = np.full((4,m),sentinel,"<u2")
    hot = np.full_like(first,sentinel)
    vmax = math.sqrt((v[:m]**2).sum(1).max())
    stops = [None]*4
    output = np.zeros((4,128),"<f4")
    count, difference, clearance = 0, 0., 1.
    all_words = hashlib.sha256()
    for j, stage in enumerate(doc["attempts"]):
        live = [h for h in range(4) if stops[h] is None]
        assert live == stage["active"]
        for h, chk in zip(live,stage["checks"],strict=True):
            theta = tau[h,j]
            yes = lo[h,:m] >= up(up(theta)*up(marks))
            heavy = lo[h,:m] >= up(theta)
            assert np.array_equal(yes, hi[h,:m] >= down(down(theta)*down(marks)))
            assert np.array_equal(heavy, hi[h,:m] >= down(theta))
            yes[0] = heavy[0] = False
            first[h,yes & (first[h]==sentinel)] = j
            hot[h,heavy & (hot[h]==sentinel)] = j
            rows = np.flatnonzero(yes)
            known = np.r_[np.flatnonzero(heavy), run.retained]
            light = np.flatnonzero(yes & ~heavy)
            assert np.all(yes[heavy])
            for i, name in ((rows,"hit"),(np.flatnonzero(heavy),"heavy")):
                assert digest(i.astype("<u8")) == chk[name+"_sha256"]
            true_tau = F(doc["grid"]["start_fraction"][h])/doc["grid"]["divisors"][j]
            x = sample(vi,e,L[h],U[h],known,light,true_tau)
            ell = marks[light]*tau[h,first[h,light]]
            z = np.ldexp(L[h,known].astype(float), -112)
            ratio, d, energy, b, r = guard(z,v[known],v[light],ell,theta,vmax,x.astype(float))
            # Point bisections determine all decisions with room for interval slack.
            assert abs(ratio-chk["rms_upper"]) < 1.e-8
            assert abs(b-chk["bennett_radius"]) < 1.e-8
            assert chk["D_lower"] <= d+1.e-12 and chk["energy_lower"] <= energy+1.e-12
            assert r <= chk["residual_upper"]+1.e-13
            difference = max(difference, abs(ratio-chk["rms_upper"]))
            clearance = min(clearance, abs(ratio-.05))
            level, head, got, heavy_got, entry, words, passed = run.events[count]
            assert j==level and h==head and (ratio <= .05) == passed == chk["passed"]
            assert np.array_equal(rows,got) and np.array_equal(heavy[rows],heavy_got)
            assert np.array_equal(entry, first[h,rows]) and x.tobytes() == words.tobytes()
            all_words.update(x.tobytes())
            count += 1
            if ratio<=.05:
                stops[h], output[h] = j, x
    assert stops == doc["stops"] and digest(output) == doc["output_sha256"]
    assert count == len(run.events) and output.tobytes() == run.output.tobytes()
    for x, field in ((first,"first_entry_sha256"),(hot,"first_heavy_entry_sha256")):
        assert digest(x) == rec["split"][field]
    union = np.r_[0,np.flatnonzero((first<sentinel).any(0)),m:n]
    assert digest(union.astype("<u4")) == rec["split"]["sparse"]["value_ids_sha256"]
    assert np.array_equal(union, np.unique(np.concatenate([i for k,i in trace if k=="values"])))
    assert len(union)*256 == rec["split"]["V_B"]
    return dict(stops=stops, candidate_words=count*128, candidate_sha256=all_words.hexdigest(),
                max_guard_difference=float(difference), min_distance_to_cut=float(clearance),
                output_words=512, output_sha256=digest(output), max_guard=max(doc["rms_upper"]))


def check_one(writer, q, k, v, off, rec, historical):
    n, m, phase = writer.n, writer.m, writer.n-1
    assert m == n-64 and m%128 == 0 and writer.page == 128 and writer.width == 8
    doc = rec["reader"]
    assert doc["head_level_risk"]=="1/400" and doc["call_risk"]=="1/20"
    assert doc["grid"]["divisors"] == [512,896,1280,1792,2560]
    run, trace = staged_run(writer, q, phase, 2026121117+n-65216, doc)
    ret = np.r_[0,m:n]
    assert np.array_equal(ret, run.retained)
    dots, scale, L, U = oracle(q,k,ret)
    origin = dots[:,ret].max(1)
    assert np.array_equal(origin.astype(object) << (266+scale), run.origins)
    lo = np.nextafter(np.ldexp(L.astype(float),-112), -np.inf)
    hi = np.nextafter(np.ldexp(U.astype(float),-112), np.inf)
    lo[L==W] = hi[L==W] = 1.
    assert np.all((lo[:,ret] >= run.rlo) & (hi[:,ret] <= run.rhi))
    starts = []
    for h in range(4):
        mass = np.nextafter(run.rlo[h].sum()*(1.-2.**-42), -np.inf)
        d = F(float(mass))
        assert d*W <= sum(L[h,ret])
        lower = d + sum(F(float(x))*8 for x in run.b.lo[h])-F(float(run.b.lo[h,0]))
        start = max(d, lower/2)
        assert str(start)==doc["grid"]["start_fraction"][h]
        starts.append(start)
    tau = np.array([[float(s/d) for d in doc["grid"]["divisors"]] for s in starts])
    assert np.array_equal(tau, run.nom)
    print(off, "staged reader and native integer score intervals checked", flush=True)
    marks, bands = independent_tape(run,rec,tau)
    assert np.all((marks>0)&(marks<1))
    wire = check_wire(writer,k,phase)
    raw_rows, bounds = check_bound(run,writer,lo,hi,tau,marks,bands,trace)
    print(off, "seeded tape, packed cells, upper/lower bounds and addresses checked", flush=True)
    vi,e = lattice(v)
    verification = compare_masks(run,trace,rec,lo,hi,marks,tau,v,vi,e,L,U)
    rms = actual_error(vi,e,L,U,run.output)
    assert max(abs(a-b) for a,b in zip(rms,rec["population"]["realized_rms_upper"])) < 1.e-9
    mass = []
    for h in range(4):
        low = F(sum(L[h,~raw_rows]),sum(U[h]))
        high = F(sum(U[h,~raw_rows]),sum(L[h]))
        assert high <= F(doc["k3"]["upper"][h])
        assert high-low < F(1,10**18)
        mass.append(float(low))
    assert max(mass)>.025 and not doc["k3"]["passed"]
    final_tau = tau[np.arange(4),verification["stops"]]
    split = matched_split(k,q,np.ldexp(origin.astype(float),scale),m,marks,final_tau,rec["split"])
    bill = doc["traffic"]["joint_B"]
    physical = split["K_B"] + rec["split"]["V_B"]
    archived = historical["split"]["query_K_B"]+historical["common"]["V_B"]
    assert rec["historical_split_joint_B"] == archived and rec["split"]["joint_B"] == physical
    bits = doc["random"]["random_bits"]
    source = 128*((bits+1023)//1024)
    assert bill+source == doc["joint_plus_source_B"] < min(archived,physical)
    print(off,"passed all checks",flush=True)
    return dict(offset=off, **verification, **wire, **bounds, ordinary_unread_mass=mass,
                realized_rms_ceiling_e12=[round(x*1.e12) for x in rms],
                paid_source_bits=bits, extra_source_B=source, tape_sha256=digest(marks),
                K_B=doc["traffic"]["K_B"], V_B=doc["traffic"]["V_B"], joint_B=bill, split=split,
                historical_joint_B=archived, matched_joint_B=physical,
                margin_with_source_B=physical-bill-source, K3_passed=False)


def main():
    case = raw/CASE
    manifest = case/"manifest.json"
    published = PILOTS.parent / "rolling-generalization/capture-manifests/raw/smollm3" / CASE / "manifest.json"
    layer = case/"layer_17.npz"
    assert sha(manifest)==sha(published)=="a22ce826e6ee7eb6cd00d9d299b961af6ae6e37a235561312baf282a06a61f39"
    spec = json.loads(published.read_bytes())
    assert sha(layer)==spec["layer_file_sha256"][layer.name]
    with np.load(layer, allow_pickle=False) as f:
        q,k,v,pos = [f[name] for name in ("q","k","v","query_positions")]
    assert pos.tolist() == spec["query_positions"]
    for name,data in zip("qkv",(q,k,v)):
        assert digest(data) == spec["operand_sha256_le_u16"]["17"][name] and data.dtype==np.dtype("<u2")
    q, k, v = q[:,:4].copy(), k[:,0].copy(), v[:,0].copy()
    historical = PILOTS/"native-discovery-follow-up/aggregate/receipts/matched-seals.json"
    archive = next(case for case in json.loads(historical.read_bytes())["cases"] if case["nominal"]==65536)
    assert archive["archive_sha256"] == sha(layer)
    writer = Writer(len(k), (packet/"prefill-bank.bin").read_bytes(), (65088,65215,65343,65471))
    names = ("issue.py","replay_paid.py","audit_paid.py","bounds.py","dyadic_index.py","gaps.py",
             "split_control.py","inputs.py","calibrate.py","prefill-bank.bin","calibration.json",
             "terminal.py","support.py","lifecycle.py")
    hashes = {name:sha(packet/name) for name in names}
    for file in (PILOTS/"directed-sampled-output/gate.py", Path("scripts/kv_cert_intervals.py"),
                 PILOTS/"length-scaled-regions/native-grants/scaled_pick.py", historical):
        hashes[str(file)] = sha(file)
    results = []
    for off, p in enumerate(pos[:256]):
        n = int(p)+1
        writer.append(k[writer.n:n],v[writer.n:n])
        if off not in (127,255):
            continue
        path = reports/f"{CASE}-{off}.json"
        rec = json.loads(path.read_bytes())
        assert rec["writer"] == writer.lifecycle()
        assert rec["layer_sha256"] == sha(layer) and rec["bank_sha256"]==hashes["prefill-bank.bin"]
        hashes[path.name] = sha(path)
        row = next(r for r in archive["rows"] if r["offset"]==off)
        results.append(check_one(writer,decode(q[off]),decode(k[:n]),decode(v[:n]),off,rec,row))
    assert len(results)==2
    out = dict(case=CASE, layer=17, group=0, python=sys.version.split()[0], numpy=np.__version__,
               archive=sha(layer), verifier=sha(Path(__file__)), sha256=hashes, results=results)
    Path(sys.argv[4]).write_text(json.dumps(out, indent=2, sort_keys=True, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
