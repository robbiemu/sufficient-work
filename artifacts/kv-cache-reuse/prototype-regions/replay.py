"""Test regional mass summaries on pinned native layer-zero BF16 query operands.

The paid reader never receives the oracle's prefix keys, current prefix scores,
or ordinary unread mass. Its reusable store contains position-dependent
summaries, a joint class dictionary, routing fields and the raw suffix.
"""
import argparse
import gzip
import hashlib
import json
import math
from pathlib import Path
import struct
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
H, D, WIDTH, LINE = 6, 128, 128, 128
MODES = ("mass", "extrema", "box")


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def digest(array):
    return hashlib.sha256(np.ascontiguousarray(array).tobytes()).hexdigest()


def align(n):
    return ((int(n) + LINE - 1) // LINE) * LINE


def decode(w):
    return (np.asarray(w).astype("<u4") << 16).view("<f4").astype("f8")


def write(path, obj):
    b = (json.dumps(obj, separators=(",", ":"), allow_nan=False) + "\n").encode()
    path.write_bytes(gzip.compress(b, mtime=0) if path.suffix == ".gz" else b)


def mask_hex(mask):
    return np.packbits(mask, bitorder="little").tobytes().hex()


def upper32(x):
    p = x.astype("<f4")
    return np.where(p.astype(float) < x, np.nextafter(p, np.float32(np.inf)), p).astype("<f4")


def lower32(x):
    p = x.astype("<f4")
    return np.where(p.astype(float) > x, np.nextafter(p, np.float32(-np.inf)), p).astype("<f4")


def ps(x, axis=-1):
    return ci.positive_sum_bounds(x, axis)[1]


def pl(x, axis=-1):
    return ci.positive_sum_bounds(x, axis)[0]


def add(a, b):
    return ci.up(a + b)


def multiply(a, b):
    return ci.up(a * b)


def lower_product(a, b):
    return np.maximum(0., ci.down(a * b))


def lower_sqrt(x):
    candidate = np.maximum(0., ci.down(np.sqrt(x)))
    return np.where(ci.up(candidate * candidate) <= x, candidate, 0.)


def lower_scale(z, energy):
    return lower_product(lower_sqrt(z), lower_sqrt(energy))


def score_weights(q, keys, shift):
    slo, shi = ci.scores(q, keys)
    return ci.exp_bounds(ci.down(slo-shift[:, None]), ci.up(shi-shift[:, None]))


def reduce_regions(x, starts, high):
    # Each group is nonempty and contains at most WIDTH nonnegative operands.
    assert (x >= 0).all()
    approx = np.add.reduceat(x, starts, axis=-1)
    slack = ci._slack(WIDTH)
    if high:
        return ci.up(approx*(1+slack))
    return np.maximum(0., ci.down(approx*(1-slack)))


class Layout:
    def __init__(self, kind, ids, words, values, dimension):
        self.kind = kind
        self.pool = len(ids)
        self.classes = len(values)
        if kind == "chronological":
            order = np.arange(self.pool)
            starts = np.arange(0, self.pool, WIDTH)
        else:
            order = np.argsort(ids, kind="stable")
            sorted_ids = ids[order]
            first = np.r_[0, 1 + np.flatnonzero(np.diff(sorted_ids) != 0)]
            stops = np.r_[first[1:], len(order)]
            starts = np.concatenate([np.arange(a, b, WIDTH) for a, b in zip(first, stops)])
        self.starts = starts
        self.counts = np.diff(np.r_[starts, self.pool]).astype("<u2")
        self.representatives = ids[order[starts]].astype("<u2")
        self.postings = order.astype("<u2") if kind == "prototype" else None
        self.ids = ids if kind == "chronological" else None
        self.order_for_audit = order
        self.region_of_slot = np.repeat(np.arange(len(starts)), self.counts)
        self.regions = len(starts)
        assert self.pool < 65536 and 0 < self.counts.min() <= self.counts.max() <= WIDTH
        self.header_bytes = LINE
        # Fixed-width independent arrays. Global sealed context is limited to 65535 here.
        self.directory_bytes = align(2*self.regions) * (2 if kind == "prototype" else 1)
        self.postings_storage = align(2*self.pool)
        keys = decode(words)
        origin = keys.min(0)
        extent = keys.max(0)-origin
        step = np.exp2(np.ceil(np.log2(np.maximum(extent, np.finfo("f4").tiny)/256)))
        # Grids are exactly represented binary values on this archive.
        self.grid = np.stack((origin, step)).astype("<f4")
        origin, step = self.grid.astype(float)
        if not (np.isfinite(self.grid).all() and (step > 0).all()):
            raise ValueError("unrepresentable grid")
        rmin = np.minimum.reduceat(keys[order], starts, axis=0)
        rmax = np.maximum.reduceat(keys[order], starts, axis=0)
        single = self.counts == 1
        self.codes = np.zeros((len(starts), D), "u1")
        if single.any():
            self.codes[single] = np.clip(np.floor((rmin[single]-origin)/step),0,255)
        wide = ~single
        low = np.clip(np.floor((rmin[wide]-origin)/(16*step)), 0,15).astype("u1")
        high = np.clip(np.floor((rmax[wide]-origin)/(16*step)), 0,15).astype("u1")
        self.codes[wide] = low | (high << 4)
        lo, hi = self.decode_boxes()
        assert np.all(lo <= rmin) and np.all(hi >= rmax)
        if kind == "chronological":
            rep = decode(values[self.representatives])
            actual = decode(values[ids[order]])
            rad = ci.distance_upper(actual, np.repeat(rep, self.counts, axis=0))
            elo = lower_product(ci.norm_bounds(actual)[0], ci.norm_bounds(actual)[0])
            self.radius = upper32(np.maximum.reduceat(rad, starts))
            self.energy = lower32(np.minimum.reduceat(elo, starts))
            self.value_field_bytes = 2*align(len(starts)*4)
        else:
            assert np.array_equal(np.repeat(self.representatives, self.counts), ids[order])
            self.radius = np.zeros(len(starts), "<f4")
            self.energy = None
            self.value_field_bytes = 0
        self.width = dimension

    def decode_boxes(self):
        origin, step = self.grid.astype(float)
        single = (self.counts == 1)[:,None]
        low = np.where(single, self.codes.astype(float), 16*(self.codes & 15).astype(float))
        high = np.where(single, self.codes.astype(float)+1, 16*((self.codes >> 4).astype(float)+1))
        return ci.down(origin+low*step), ci.up(origin+high*step)

    def fields(self):
        return dict(grid=align(self.grid.nbytes), codes=align(self.codes.nbytes),
                    region_directory=self.directory_bytes, value_fields=self.value_field_bytes,
                    position_or_assignment_stream=self.postings_storage,
                    codes_sha256=digest(self.codes), grid_sha256=digest(self.grid),
                    count_sha256=digest(self.counts), representative_sha256=digest(self.representatives),
                    order_sha256=digest(self.order_for_audit.astype("<u2")), max_rows=int(self.counts.max()),
                    regions=self.regions, multirow_regions=int((self.counts>1).sum()))


class Refinement:
    """Load complete touched lines once and reconstruct only purchased rows."""
    def __init__(self, layout, key_words, values, group):
        self.layout = layout
        self.keys = key_words
        self.values = values
        self.group = group
        self.lines = set()
        self.used_classes = set()

    def obtain(self, regions):
        ly = self.layout
        # starts/counts are already published. All queried slots are charged,
        # including extra entries that share an aligned postings/ID line.
        slots = np.concatenate([np.arange(ly.starts[r], ly.starts[r]+int(ly.counts[r]))
                                for r in regions])
        self.lines.update(np.unique(slots // (LINE//2)).tolist())
        if ly.kind == "prototype":
            pos = ly.postings[slots].astype(np.int64)
            classes = np.repeat(ly.representatives[regions], ly.counts[regions])
        else:
            pos = slots
            classes = ly.ids[slots]
        self.used_classes.update(np.unique(classes).tolist())
        key_rows = self.keys.take_rows(classes) if hasattr(self.keys,"take_rows") else self.keys[classes]
        native = physical.rotate(key_rows[:, None, :], pos)[:,0,:]
        return decode(native), self.values[classes], classes

    def posting_charge(self):
        return LINE*len(self.lines)


def centered_limits(ly, norms):
    centers = ly.representatives
    c_norm = norms[1][centers]
    vmin2 = lower_product(norms[0][centers], norms[0][centers])
    if ly.energy is not None:
        vmin2 = ly.energy.astype(float)
    return c_norm, vmin2


def oracle_stats(ly, q, key):
    s_lo, s_hi = ci.scores(q, key[ly.order_for_audit])
    return dict(s_lo=s_lo,s_hi=s_hi,
                low=np.minimum.reduceat(s_lo,ly.starts,axis=1),
                high=np.maximum.reduceat(s_hi,ly.starts,axis=1),
                max_lo=np.maximum.reduceat(s_lo,ly.starts,axis=1),
                min_hi=np.minimum.reduceat(s_hi,ly.starts,axis=1))


def mass_intervals(mode, ly, q, shift, oracle):
    if hasattr(ly,"regional_mass") and mode in ("near_pairs","singletons"):
        return ly.regional_mass(q,shift)
    if mode == "box":
        low, high = ly.decode_boxes()
        left, right = ci.box_scores(q, low, high)
        lraw, uraw = left[0], right[1]
    elif mode == "mass":
        w_lo, w_hi = ci.exp_bounds(ci.down(oracle["s_lo"]-shift[:,None]),
                                    ci.up(oracle["s_hi"]-shift[:,None]))
        return reduce_regions(w_lo,ly.starts,False), reduce_regions(w_hi,ly.starts,True)
    else:
        lraw, uraw = oracle["low"], oracle["high"]
    wl, wu = ci.exp_bounds(ci.down(lraw-shift[:,None]), ci.up(uraw-shift[:,None]))
    if mode == "box":
        return lower_product(wl, ly.counts), multiply(wu, ly.counts)
    # At least one row attains each *true* extremum. This determines the
    # full mass for size one and size two up to enclosure precision.
    large, small = ci.exp_bounds(ci.down(oracle["max_lo"]-shift[:,None]),
                                  ci.up(oracle["max_lo"]-shift[:,None]))[0], ci.exp_bounds(
                                  ci.down(oracle["min_hi"]-shift[:,None]),
                                  ci.up(oracle["min_hi"]-shift[:,None]))[1]
    count_minus_one = ly.counts.astype(float)-1.
    return np.maximum(0.,ci.down(lower_product(wl,count_minus_one)+large)), add(multiply(wu,count_minus_one),small)


def truth(q, k, v):
    s = q @ k.T / math.sqrt(D)
    w = np.exp(s - s.max(1)[:,None])
    z = w.sum(1)
    vv = np.einsum("ij,ij->i",v,v)
    return w @ v/z[:,None], np.sqrt((w @ vv)/z), w/z[:,None]


def account(ly, store, mode, n, dense):
    # Directory and posting arrays are shared in a layer invocation. The
    # group accounts below are standalone; the layer deduplicates these lines.
    fields = ly.fields()
    return dict(header=LINE, region_directory=ly.directory_bytes,
                value_fields=ly.value_field_bytes, grid=fields["grid"] if mode=="box" else 0,
                codes=fields["codes"] if mode=="box" else 0,
                all_value_prototypes=256*ly.classes, refined_key_prototypes=256*len(store.used_classes),
                position_lines=store.posting_charge(), exact_tail=512*(n-ly.pool),
                fallback=dense)


def candidate(mode, ly, q, tail_k, tail_v, value_bank, ordinary, refine, batch):
    # The paid branch is called with ordinary=None. That branch has no raw
    # prefix tensors or previous query statistics in its reachable operands.
    if mode == "box":
        assert ordinary is None
    n = ly.pool+len(tail_k)
    c_norm, min_energy = centered_limits(ly, ci.norm_bounds(value_bank))
    vcap = max(float(c_norm.max()), float(ci.norm_bounds(value_bank)[1].max()),
               float(ci.norm_bounds(tail_v)[1].max()))
    tq_lo, tq_hi = ci.scores(q, tail_k)
    shift = tq_hi.max(1)
    # All actual sealed scores in this development sample have representable
    # exponentials in this tail-only shift. Infinite summary caps sort first.
    wl, wu = ci.exp_bounds(ci.down(tq_lo-shift[:,None]),ci.up(tq_hi-shift[:,None]))
    tail_energy = lower_product(ci.norm_bounds(tail_v)[0],ci.norm_bounds(tail_v)[0])
    mass_lo, mass_hi = mass_intervals(mode, ly, q, shift, ordinary)
    midpoint = mass_lo*.5 + mass_hi*.5
    finite = np.isfinite(midpoint) & np.isfinite(mass_hi)
    midpoint = np.where(finite,midpoint,0.)
    r = np.maximum(ci.up(midpoint-mass_lo),ci.up(mass_hi-midpoint))
    with np.errstate(invalid="ignore",over="ignore"):
        radial = np.where(ly.radius[None] == 0, 0., multiply(mass_hi,ly.radius[None]))
        uncertainty = add(radial, multiply(r,add(c_norm,vcap)))
    uncertainty = np.where(np.isfinite(uncertainty),uncertainty,np.inf)
    rank = np.max(uncertainty/np.maximum(pl(wl),np.finfo(float).tiny)[:,None],axis=0)
    order = np.argsort(-rank,kind="stable")
    opened = np.zeros(ly.regions,dtype=bool)
    refined_rows = 0
    open_num = wl @ tail_v
    open_den = wl.sum(1)
    open_zhi = ps(wu)
    paid_z, paid_q = pl(wl), pl(lower_product(wl,tail_energy[None]))
    open_width = ps(ci.up(wu-wl))
    # Earlier stops need no unopened K or V. The final check below
    # encloses the particular returned vector independently of this filter.
    for i in range(0,len(order)+batch,batch):
        if i:
            chunk = order[max(0,i-batch):i]
            if len(chunk):
                k, v, _ = refine.obtain(chunk)
                low, high = score_weights(q,k,shift)
                if not np.isfinite(high).all():
                    raise ArithmeticError("visible scores need a new shift")
                energy_l = ci.norm_bounds(v)[0]
                energy_l = lower_product(energy_l,energy_l)
                paid_z = np.maximum(0.,ci.down(paid_z+pl(low)))
                paid_q = np.maximum(0.,ci.down(paid_q+pl(lower_product(low,energy_l))))
                open_width = add(open_width,ps(ci.up(high-low)))
                opened[chunk] = True
                open_num += low @ v
                open_den += low.sum(1)
                open_zhi=add(open_zhi,ps(high))
                refined_rows += len(v)
        rem = ~opened
        zlo = np.maximum(0.,ci.down(paid_z+pl(mass_lo[:,rem])))
        qlo = np.maximum(0.,ci.down(paid_q+pl(lower_product(mass_lo[:,rem],min_energy[rem]))))
        # The midpoint output is a positive weighted average of actual value
        # representatives, hence its real norm is <= vcap. The 0.001 margin
        # is a policy choice; only the final directed enclosure authorizes it.
        err = add(ps(uncertainty[:,rem]),multiply(open_width,2*vcap))
        with np.errstate(invalid="ignore",divide="ignore",over="ignore"):
            predicted = err/lower_scale(zlo,qlo)
        if np.all(np.isfinite(predicted)&(predicted<=.049)) or not np.any(rem):
            break
    else:
        raise AssertionError("selection failed to finish")
    theta = midpoint[:,rem]
    C = value_bank[ly.representatives[rem]]
    # Points use exact BF16 prototype values. A serialized interval with a
    # huge upper endpoint forces an opening before entering this reduction.
    num = open_num + theta@C
    den = open_den+theta.sum(1)
    x = num/den[:,None]
    zupper = add(open_zhi,ps(mass_hi[:,rem]))
    zerr = np.maximum(ci.up(den-zlo),ci.up(zupper-den))
    nerr = add(multiply(open_width,vcap),ps(add(multiply(r[:,rem],c_norm[rem]),radial[:,rem])))
    # Ordinary binary64 reductions, products, and the two final sums, with
    # an unsigned sum-of-vector-norms majorant and absolute underflow cover.
    mag = multiply(add(open_zhi,ps(theta)),vcap)
    nerr = add(nerr,add(multiply(ci._slack(n+ly.regions+16),mag),2.**-600))
    radii = add(nerr,add(multiply(zerr,ci.norm_bounds(x)[1]),rounded_residual(num,den,x)))
    relative = ci.up(radii/lower_scale(zlo,qlo))
    fallback = not(np.all(np.isfinite(relative)&(relative<=ci.down(.05))))
    if fallback:
        raise ArithmeticError("the regional numerical enclosure requires exact fallback")
    nclosed = int(np.sum(ly.counts[rem],dtype=np.int64))
    components = ly.price(refine,n) if hasattr(ly,"price") and mode in ("near_pairs","singletons") else account(ly,refine,mode,n,0)
    return dict(regions=ly.regions, opened_regions=int(opened.sum()), closed_rows=nclosed,
                closed_multirow_regions=int(np.sum(rem&(ly.counts>1))),
                closed_multirow_rows=int(np.sum(ly.counts[rem&(ly.counts>1)],dtype=np.int64)),
                closed_mask_lsb_hex=mask_hex(rem),components=components,group_bytes=sum(components.values()),
                observed_later=None,bound=relative.tolist(),fallback=fallback,
                output_sha256=digest(x.astype("<f8")),upper_q_shift=shift.tolist(),
                opened_exact_rows=refined_rows), x, rem, refine.lines


def dense_retry(q, keys, values):
    lo,hi=ci.scores(q,keys)
    shift=hi.max(1)[:,None]
    lo,hi=ci.down(lo-shift),ci.up(hi-shift)
    vlo,vhi=ci.norm_bounds(values)
    vcap=float(vhi.max())
    if vcap==0:
        return np.zeros_like(q),np.zeros(len(q)),False
    for use_int in (False,True):
        if use_int:
            lo,hi=ci.scores_shifted_exact(q,keys)
        wl,wu=ci.exp_bounds(lo,hi)
        zlo,zhi=pl(wl),ps(wu)
        qlo=pl(lower_product(wl,lower_product(vlo,vlo)))
        num=wl@values;den=wl.sum(1)
        with np.errstate(invalid="ignore",divide="ignore",over="ignore"):
            x=num/den[:,None]
            if not np.isfinite(x).all():continue
            gap=ps(ci.up(wu-wl))
            rounded=add(multiply(ci._slack(len(values)+16),multiply(zhi,vcap)),2.**-600)
            zerr=np.maximum(ci.up(den-zlo),ci.up(zhi-den))
            numerator=add(add(multiply(gap,vcap),rounded),
                          add(multiply(zerr,ci.norm_bounds(x)[1]),rounded_residual(num,den,x)))
            bound=ci.up(numerator/lower_scale(zlo,qlo))
        if np.all(np.isfinite(bound)&(bound<=ci.down(.05))):
            return x,bound,use_int
    raise ArithmeticError("exact full read could not certify an emitted binary64 vector")


def run_reader(mode,ly,q,tail_k,tail_v,key_bank_words,value_bank,group,ordinary,baseline,
               batch=32,test_retry=False):
    refine=Refinement(ly,key_bank_words,value_bank,group)
    try:
        if test_retry:raise ArithmeticError("forced fallback fixture")
        with np.errstate(over="ignore",invalid="ignore",divide="ignore",under="ignore"):
            return candidate(mode,ly,q,tail_k,tail_v,value_bank,ordinary,refine,batch)
    except (ArithmeticError,ValueError) as exc:
        # Read all positions/K/V anew. In mixed mode the bulk K file and every
        # eligible raw class are both fetched. The failed attempt remains billed.
        n=ly.pool+len(tail_k)
        bill=ly.price(refine,n) if hasattr(ly,"price") and mode in ("near_pairs","singletons") else account(ly,refine,mode,n,0)
        retry=Refinement(ly,key_bank_words,value_bank,group)
        k,v,_=retry.obtain(np.arange(ly.regions))
        x,bound,used_int=dense_retry(q,np.concatenate((k,tail_k)),np.concatenate((v,tail_v)))
        # Conservative fallback charge includes all layout fields again,
        # full raw postings and values, and a second pass if exact shifts run.
        full=ly.price(retry,n) if hasattr(ly,"price") and mode in ("near_pairs","singletons") else account(ly,retry,mode,n,0)
        bill["fallback"]=sum(full.values())*(1+int(used_int))
        closed=np.zeros(ly.regions,dtype=bool)
        rec=dict(regions=ly.regions,opened_regions=ly.regions,closed_rows=0,closed_multirow_regions=0,
           closed_multirow_rows=0,closed_mask_lsb_hex=mask_hex(closed),components=bill,group_bytes=sum(bill.values()),
           observed_later=None,bound=bound.tolist(),fallback=True,fallback_reason=str(exc),integer_retry=used_int,
           output_sha256=digest(x.astype("<f8")),opened_exact_rows=ly.pool)
        return rec,x,closed,refine.lines


def combine(g):
    left,right = g
    r = left["components"]
    assert (r["header"],r["region_directory"],left["regions"]) == (
           right["components"]["header"],right["components"]["region_directory"],right["regions"])
    sets = [set(x["line_ids"]) for x in g]
    common = LINE*len(sets[0]&sets[1])+r["header"]+r["region_directory"]
    return left["group_bytes"]+right["group_bytes"]-common


def load_inputs(base,row,capture,stores):
    store_dir = stores / row["id"]
    names = ("header.bin","indices.bin","prototypes.bin","tail.bin")
    hashes = {name:sha(store_dir/name) for name in names}
    h = (store_dir/"header.bin").read_bytes()
    magic, m, c, stride = struct.unpack_from("<8sIII", h)
    assert len(h)==LINE and magic==b"JOINTKV2" and stride==1024
    assert m == (row["query_positions"][0]+1-64)//WIDTH*WIDTH
    ids = np.fromfile(store_dir/"indices.bin", "<u2", count=m)
    bank = np.fromfile(store_dir/"prototypes.bin", "<u2").reshape(c,2,2,D)
    tail = np.fromfile(store_dir/"tail.bin","<u2").reshape(-1,2,2,D)
    path = capture/row["id"]/"layer_00.npz"
    assert sha(path) == row["layer_file_sha256"][path.name]
    with np.load(path) as f:
        q,k,v = f["q"],f["k"],f["v"]
        assert f["query_positions"].tolist() == row["query_positions"]
    for name, array in (("q",q),("k",k),("v",v)):
        assert digest(array)==row["operand_sha256_le_u16"]["0"][name]
    assert np.array_equal(bank[ids,1],v[:m])
    for a in range(0,m,256):
        b = min(a+256,m)
        assert np.array_equal(physical.rotate(bank[ids[a:b],0],np.arange(a,b)),k[a:b])
    assert np.array_equal(tail[:,0],k[m:]) and np.array_equal(tail[:,1],v[m:])
    return m,ids,bank,tail,q,k,v,hashes


def run(args):
    global ci, physical, rounded_residual
    base = args.repo.resolve()
    sys.path[:0] = [str(base/"scripts"),str(base/"artifacts/kv-cache-reuse/layer0")]
    import kv_cert_intervals as ci
    import physical
    from replay_kv_decoder_certificates import rounded_residual
    packet=base/"artifacts/kv-cache-reuse"
    manifest_path = packet/"greedy-manifest.json"
    baseline_path = packet/"layer0/greedy-joint.json"
    manifest = json.loads(manifest_path.read_bytes())
    baseline = json.loads(baseline_path.read_bytes())
    assert baseline["manifest_sha256"] == sha(manifest_path)
    report=dict(source_sha256=sha(__file__),manifest_sha256=sha(manifest_path),
                baseline_sha256=sha(baseline_path),numpy=np.__version__,python=sys.version.split()[0],
                helper_sha256={Path(f).name:sha(f) for f in (ci.__file__,physical.__file__,
                             rounded_residual.__code__.co_filename)},histories=[])
    for row in manifest["prompts"]:
        if args.prompt and row["id"] not in args.prompt:
            continue
        m,ids,bank,tail,qw,kw,vw,hashes = load_inputs(base,row,args.captures,args.stores)
        base_hist = baseline["traces"][row["id"]]
        base_calls = {entry["offset"]:entry for entry in base_hist["calls"]}
        by_group={}
        fields={}
        for group in range(2):
            value_bank = decode(bank[:,1,group])
            k = decode(kw[:,group]); v=decode(vw[:,group])
            lays = {kind:Layout(kind,ids,kw[:m,group],bank[:,1,group],D)
                    for kind in ("chronological","prototype")}
            fields[str(group)]={k:l.fields() for k,l in lays.items()}
            for off in args.offset or manifest["primary_offsets"]:
                n=row["query_positions"][off]+1
                q=decode(qw[off,group*H:(group+1)*H])
                y,rms,prob=truth(q,k[:n],v[:n])
                paid = base_calls[off]
                assert paid["n"]==n and paid["cold_joint_exact_bytes"]==(
                    LINE+align(2*m)+1024*len(bank)+1024*(n-m))
                for kind,lay in lays.items():
                    oracle = oracle_stats(lay,q,k[:m])
                    for mode in MODES:
                        rec,x,closed,lines=run_reader(mode,lay,q,decode(tail[:n-m,0,group]),
                           decode(tail[:n-m,1,group]),bank[:,0,group],value_bank,group,
                           None if mode=="box" else oracle,paid)
                        # Independent checks with the original chronological order.
                        err=np.linalg.norm(x-y,axis=1)/rms
                        assert (err<=np.array(rec["bound"])+1e-13).all()
                        mask=np.zeros(m,dtype=bool)
                        mask[lay.order_for_audit]=np.repeat(closed,lay.counts)
                        rec["observed_later"]=err.tolist()
                        rec["ordinary_unread_mass"]=prob[:,:m][:,mask].sum(1).tolist()
                        rec["line_ids"]=sorted(lines)
                        by_group[off,kind,mode,group]=rec
                print(row["id"],group,off,flush=True)
        calls=[]
        for off in args.offset or manifest["primary_offsets"]:
            paid=base_calls[off]
            n=paid["n"]
            obs=dict(offset=off,n=n,exact_dense_bytes=paid["dense_bf16_bytes"],
                     paid_cold_joint_bytes=paid["cold_joint_exact_bytes"],
                     full_packed_k_coded_v_bytes=paid["full_packed_key_coded_values_bytes"]["deflate"],
                     exact_tail_bytes=(n-m)*1024,free_exact_NZQ_headroom=paid["cold_joint_exact_bytes"]-(n-m)*1024,
                     layouts={})
            for kind in ("chronological","prototype"):
                methods={}
                for mode in MODES:
                    g=[by_group[off,kind,mode,i] for i in range(2)]
                    bill=combine(g)
                    shared_position_lines=len(set(g[0]["line_ids"])|set(g[1]["line_ids"]))
                    for z in g:
                        del z["line_ids"]
                    methods[mode]=dict(layer_bytes=bill,headroom_vs_paid=paid["cold_joint_exact_bytes"]-bill,
                                       shared_position_lines=shared_position_lines,groups=g)
                obs["layouts"][kind]=methods
            calls.append(obs)
        report["histories"].append(dict(id=row["id"],workload=row["workload"],context=row["nominal_context"],
            pool=m,classes=len(bank),store_sha256=hashes,operand_sha256=row["operand_sha256_le_u16"]["0"],
            npz_sha256=row["layer_file_sha256"]["layer_00.npz"],layouts=fields,calls=calls))
        write(args.output,report)


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("repo","captures","stores","output"):
        parser.add_argument(name,type=Path)
    parser.add_argument("--prompt",nargs="+")
    parser.add_argument("--offset",nargs="+",type=int)
    run(parser.parse_args())

