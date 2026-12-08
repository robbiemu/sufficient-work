"""Six directed nested-value policies on the same captured, growing BF16 cache.

Physical records are rebuilt and decoded at the writer. This offline reference
keeps page arrays and batches independent page products. The modeled cold
reader streams the exact tail, then sealed pages in reverse order, retaining
one shared certificate line. It never consults the dense comparison.
"""
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor, as_completed
import gzip
from hashlib import sha256, file_digest
import json
import multiprocessing
import os
from pathlib import Path
import struct
import sys

for variable in ("VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[variable] = "1"
import numpy as np

T = 128
ROW = 256
ETA = .049
LIMIT = .05
STRIDE = {"plain": 768, "centroid": 1024, "spectral": 784}
ARMS = tuple(f"{bound}-{budget}" for bound in STRIDE for budget in ("local", "rolling"))


def align(size):
    return ((size + 127) // 128) * 128


def file_hash(path):
    with path.open("rb") as f:
        return file_digest(f, "sha256").hexdigest()


def write_receipt(path, item):
    buf = (json.dumps(item, separators=(",", ":"), allow_nan=False) + "\n").encode()
    temp = path.with_suffix(".part")
    temp.write_bytes(gzip.compress(buf, mtime=0))
    temp.replace(path)


def modules(repo, work):
    global roll, sv, oracle, ci, stream, fmt, base, seal_ledger
    packet = repo / "artifacts/kv-cache-reuse/cross-layer-rolling"
    sys.path[:0] = [str(packet / "compact/program"), str(packet / "review")]
    import rolling_replay as roll
    roll.modules(repo, work)
    import split_values as sv
    import oracle_control as oracle
    import kv_cert_intervals as ci
    import coded_value_stream as stream
    import check_mass_formats as fmt
    import greedy_baselines as base
    from growing_wire import seal_ledger


def offsets_for(positions):
    count = len(positions)
    seals = (positions + 1 - 64) // T
    offsets = {0, 1, count-1, *range(16, count, 32)}
    for i in np.flatnonzero(np.diff(seals)) + 1:
        offsets.update((int(i)-1, int(i), int(i)+1))
    return sorted(i for i in offsets if 0 <= i < count)


def center_words(raw, coarse):
    # Identical BF16-truncated nominal center to the archived spectral writer.
    return (((raw - coarse).sum(axis=0) / T).astype("<f4").view("<u4") >> 16).astype("<u2")


def centered_row_radius(raw, coarse, center):
    # Enclose raw - coarse - center as an exact two-subtraction expression.
    delta = raw - coarse
    lo = ci.down(ci.down(delta) - center)
    hi = ci.up(ci.up(delta) - center)
    return ci.norm_bounds(np.maximum(np.abs(lo), np.abs(hi)))[1]


class Certificate:
    def __init__(self, kind):
        self.kind = kind
        fields = [("energy", "<f2", T), ("full", "<f2", T)]
        if kind != "plain":
            fields.append(("center", "<u2", T))
        if kind == "spectral":
            fields += [("gamma", "<f8"), ("sigma", "<f8")]
        else:
            fields.append(("coarse", "<f2", T))
        self.dtype = np.dtype(fields, align=False)
        assert self.dtype.itemsize == STRIDE[kind]
        self.data = bytearray()

    def append(self, energy, full_error, raw, coarse, center, gamma, sigma):
        rec = np.zeros(1, dtype=self.dtype)
        rec["energy"], rec["full"] = energy, full_error
        if self.kind != "plain":
            rec["center"] = center
        if self.kind == "spectral":
            rec["gamma"], rec["sigma"] = gamma, sigma
        else:
            cap = (ci.distance_upper(raw, coarse) if self.kind == "plain"
                   else centered_row_radius(raw, coarse, roll.decode(center)))
            rec["coarse"] = sv._half_bound(cap, upper=True)
        self.data.extend(rec.tobytes())

    def reopen(self):
        rec = np.frombuffer(self.data, dtype=self.dtype)
        return {key: (roll.decode(rec[key]) if key == "center" else rec[key].astype(float))
                for key in rec.dtype.names}


class Pages:
    """Offline arrays of independently encoded and reopened writer outputs."""
    def __init__(self, key_words, value_words, pages, kinds):
        end = pages*T
        self.keys, self.raw = roll.decode(key_words), roll.decode(value_words)
        self.raw_norm2 = np.einsum("ij,ij->i", self.raw, self.raw)
        keys = fmt.DeflateCache()
        keys.append(key_words[:end])
        reader = fmt.DeflateReader(keys)
        self.key_prices = np.diff(reader.entries.astype("u8") >> 16).astype("i8")
        assert reader.fixed == align(32+8*(pages+1))
        self.full = np.empty((pages,T,T))
        self.coarse = np.empty_like(self.full)
        self.full_energy = np.empty((pages,T))
        self.full_cap = np.empty(pages)
        self.coarse_cap = np.empty(pages)
        self.prices = np.zeros((pages,4), dtype="i8")
        self.modes = np.zeros(pages, dtype="u1")
        certs = {kind: Certificate(kind) for kind in kinds}
        for p in range(pages):
            a, b = p*T, (p+1)*T
            lead, widths = reader.peek(p)
            actual_keys = reader.reveal(p, lead, widths, fmt.packed.REGIONS)
            assert np.array_equal(actual_keys, key_words[a:b])
            raw = self.raw[a:b]
            widths, reference = base.encode(raw, ETA)
            pre, ref, old = sv._encode(value_words[a:b], raw, widths, True)
            _, pu, _, su = sv._geometry(widths)
            length = int(pu+su)
            joined = (pre[:pu] + ref[:su]).ljust(align(length), b"\0")
            # Exercise the physical decoder for each chosen comparator and both
            # split banks. Low tag bits fit the aligned single-offset directory.
            prices, modes = oracle.typed_tile(old.tobytes(), pre, ref, joined)
            self.prices[p], self.modes[p] = prices, modes[-1]
            prefix, pc = sv._deflate(pre)
            suffix, sc = sv._deflate(ref) if ref else (b"", False)
            assert (len(prefix),len(suffix)) == tuple(prices[1:3])
            read_pre = sv._inflate(prefix,pc)
            full = sv._decode(read_pre, sv._inflate(suffix,sc))
            coarse = sv._decode(read_pre,None)
            assert np.array_equal(reference.view("u8"), full.view("u8"))
            assert sv._baseline_deflate_bytes(old, full) == prices[0]
            self.full[p], self.coarse[p] = full, coarse
            fl, fh = ci.norm_bounds(full)
            self.full_energy[p] = np.maximum(0.,ci.down(fl*fl))
            self.full_cap[p], self.coarse_cap[p] = fh.max(), ci.norm_bounds(coarse)[1].max()
            rawlo = ci.norm_bounds(raw)[0]
            energy = sv._half_bound(np.maximum(0.,ci.down(rawlo*rawlo)), upper=False)
            full_error = sv._half_bound(ci.distance_upper(raw,full), upper=True)
            if "spectral" in kinds:
                center, gamma, sigma = sv._center_caps(raw,coarse)
            elif "centroid" in kinds:
                center, gamma, sigma = center_words(raw,coarse), None, None
            else:
                center = gamma = sigma = None
            for cert in certs.values():
                cert.append(energy,full_error,raw,coarse,center,gamma,sigma)
        assert reader.raw+reader.prefix+reader.suffix+reader.fixed == reader.exact_bytes
        self.fields = {kind: cert.reopen() for kind,cert in certs.items()}
        self.cert_hashes = {kind:sha256(cert.data).hexdigest() for kind,cert in certs.items()}
        self.complete_prices = np.minimum.reduce((self.prices[:,0], self.prices[:,1]+self.prices[:,2], self.prices[:,3]))
        self.split_prices = self.prices[:,1]+self.prices[:,2]


class FullWire:
    """Replay an exceptional complete read with the selected representation."""
    def __init__(self, pages, p, n, split):
        self.pages, self.pool, self.n = pages, p*T, n
        self.kdir = align(32+8*(p+1))
        self.vdir = align(32+(16 if split else 8)*(p+1))
        self.vprices = pages.split_prices if split else pages.complete_prices

    def begin(self):
        self.kr, self.vr = self.kdir, self.vdir
        self.retry_start = None

    def traffic(self):
        return self.kr, self.vr

    def charge_retry_directories(self):
        self.retry_start = self.traffic()
        self.kr += 2*self.kdir
        self.vr += self.vdir

    def key(self, i, j):
        self.kr += (j-i)*ROW if i >= self.pool else int(self.pages.key_prices[i//T])
        return self.pages.keys[i:j]

    def value(self, i, j):
        if i >= self.pool:
            self.vr += (j-i)*ROW
            return self.pages.raw[i:j]
        self.vr += int(self.vprices[i//T])
        return self.pages.full[i//T]


def full_retry(q, pages, p, n, split):
    wire = FullWire(pages,p,n,split)
    try:
        out, upper, exact, extra = stream.decision(q,wire,n,ETA)
        if not np.all(np.isfinite(upper) & (upper <= LIMIT)):
            raise ArithmeticError("final complete gate")
        return out, upper, None, wire.traffic(), bool(exact), tuple(map(int,extra))
    except (ValueError,ArithmeticError) as e:
        initial = wire.retry_start
        extra = tuple(x-y for x,y in zip(wire.traffic(),initial)) if initial is not None else (0,0)
        return None, None, str(e), wire.traffic(), initial is not None, extra


def positive_weights(w, x, upper=False):
    direct = ci.up if upper else ci.down
    return ci.positive_sum_bounds(np.maximum(0.,direct(w*x)))[int(upper)]


def low_root(z,q):
    return np.maximum(0.,ci.down(roll.root_lower(z)*roll.root_lower(q)))


def normal_pass(q, data, p, n, arms):
    """Shared offline RHS batch. Gate inputs are identical to a one-page scan."""
    raw, keys = data.raw, data.keys
    tail = raw[p*T:n]
    score_lo, score_hi = ci.scores(q,keys[:n])
    shift = score_hi[:,p*T:].max(1, keepdims=True)
    lo, hi = ci.exp_bounds(ci.down(score_lo-shift),ci.up(score_hi-shift))
    if not np.all(np.isfinite(hi)):
        raise ArithmeticError("nonfinite shifted weights")
    tl, th = lo[:,p*T:], hi[:,p*T:]
    tslo, tshi = ci.positive_sum_bounds(tl)[0], ci.positive_sum_bounds(th)[1]
    vl, vh = ci.norm_bounds(tail)
    tq = positive_weights(tl, np.maximum(0.,ci.down(vl*vl)))
    tg = ci.positive_sum_bounds(np.maximum(0.,ci.up(th-tl)))[1]
    tz = tl.sum(axis=1)
    numerator = tl @ tail
    h = len(q)
    wl = np.ascontiguousarray(lo[:,:p*T].reshape(h,p,T).transpose(1,0,2))
    wu = np.ascontiguousarray(hi[:,:p*T].reshape(h,p,T).transpose(1,0,2))
    zlo = ci.positive_sum_bounds(wl)[0]
    zhi = ci.positive_sum_bounds(wu)[1]
    tile_z = wl.sum(axis=2)
    gap = ci.positive_sum_bounds(np.maximum(0.,ci.up(wu-wl)))[1]
    full_points = wl @ data.full[:p]
    full_q = positive_weights(wl, data.full_energy[:p,None])
    # The complete comparator knows the encoder's per-row relative contract.
    # Its dot rounding is paid by the archived complete-reader margin.
    result = {}
    zl = np.maximum(0.,ci.down(tslo))
    zh = ci.up(tshi)
    ql = np.maximum(0.,ci.down(tq))
    mass_gap = ci.up(tg)
    z, num = tz.copy(), numerator.copy()
    for j in range(p):
        zl, zh = roll.add(zl,zlo[j],ci.down), roll.add(zh,zhi[j],ci.up)
        ql = roll.add(ql,full_q[j],ci.down)
        mass_gap = ci.up(mass_gap+gap[j])
        z += tile_z[j]
        num += full_points[j]
    cap = max(float(vh.max()),float(data.full_cap[:p].max(initial=0.)))
    if cap == 0.:
        result["complete"] = (np.zeros_like(num),np.zeros(h),None)
    elif np.all(zl>0.) and np.all(ql>0.) and np.all(z>0.):
        out = num/z[:,None]
        scale = low_root(zl,ql)
        rr = ci.up(ci.up(ci._slack(4*n+2048)*ci.up(zh*cap))+ci.up(2.**-620*max(1.,cap)))
        dr = np.maximum(ci.up(z-zl),ci.up(zh-z))
        err = ci.up(ci.up(ci.up(mass_gap*cap)+rr) + ci.up(roll.rounded_residual(num,z,out)+ci.up(dr*ci.norm_bounds(out)[1])))
        upper = ci.up(ci.up(ci.up(1.+ETA)*ci.up(err/scale))+ETA)
        if np.all(np.isfinite(upper) & (upper<=LIMIT)):
            result["complete"] = (out,upper,None)

    first = data.fields[arms[0].split("-")[0]]
    tile_q = positive_weights(wl,first["energy"][:p,None])
    full_err = positive_weights(wu,first["full"][:p,None],True)
    coarse_points = wl @ data.coarse[:p]
    errors = {}
    kinds = {arm.split("-")[0] for arm in arms}
    centered = center_cap = None
    for kind in kinds:
        fields = data.fields[kind]
        if kind != "plain" and centered is None:
            center = fields["center"][:p]
            centered = coarse_points + tile_z[:,:,None]*center[:,None,:]
            center_cap = ci.up(data.coarse_cap[:p]+ci.norm_bounds(center)[1])
        if kind == "spectral":
            mean = wl.mean(axis=2,keepdims=True)
            spread = np.maximum(np.abs(ci.down(wl-mean)),np.abs(ci.up(wu-mean)))
            dispersion = ci.norm_bounds(spread)[1]
            errors[kind] = ci.up(ci.up(zhi*fields["gamma"][:p,None])+ci.up(dispersion*fields["sigma"][:p,None]))
        else:
            errors[kind] = positive_weights(wu,fields["coarse"][:p,None],True)
    local = np.maximum(0.,ci.down(ci.down(ETA)*low_root(zlo,tile_q)))
    prefix = np.empty_like(local)
    zl, zh, ql = tslo.copy(), tshi.copy(), tq.copy()
    z = tz.copy()
    for j in reversed(range(p)):
        zl, zh = roll.add(zl,zlo[j],ci.down), roll.add(zh,zhi[j],ci.up)
        ql = roll.add(ql,tile_q[j],ci.down)
        prefix[j] = np.maximum(0.,ci.down(ci.down(ETA)*low_root(zl,ql)))
        z += tile_z[j]
    scale = low_root(zl,ql)
    if np.any(scale<=0.) or not np.all(np.isfinite(scale)) or np.any(z<=0.):
        return result
    for arm in arms:
        kind, budget = arm.split("-")
        ec = errors[kind]
        points = coarse_points if kind=="plain" else centered
        caps = data.coarse_cap if kind=="plain" else center_cap
        mask = np.zeros(p,dtype=bool)
        bound = np.zeros(h)
        cap = float(vh.max())
        num = numerator.copy()
        weight_error = ci.up(tg*cap)
        rounding_scale = ci.up(tshi*cap)
        for j in reversed(range(p)):
            candidate = ci.up(bound+ec[j])
            test = ec[j]<=local[j] if budget=="local" else candidate<=prefix[j]
            coarse = data.prices[j,2]>0 and bool(np.all(test))
            mask[j] = coarse
            bound = candidate if coarse else ci.up(bound+full_err[j])
            num += points[j] if coarse else full_points[j]
            vc = caps[j] if coarse else data.full_cap[j]
            cap = max(cap,vc)
            weight_error = ci.up(weight_error+ci.up(gap[j]*vc))
            rounding_scale = ci.up(rounding_scale+ci.up(zhi[j]*vc))
        out = num/z[:,None]
        onorm = ci.norm_bounds(out)[1]
        dr = np.maximum(ci.up(z-zl),ci.up(zh-z))
        magnitude = ci.up(rounding_scale+ci.up(zh*onorm))
        arith = ci.up(ci.up(ci._slack(8*n+8*T+4096)*magnitude)+2.**-620*max(1.,cap))
        emission = ci.up(roll.rounded_residual(num,z,out)+ci.up(dr*onorm))
        upper = ci.up(ci.up(ci.up(bound+weight_error)+ci.up(arith+emission))/scale)
        result[arm] = (out,upper,mask)
    return result


def observed(q, data, n, out, upper):
    logits = q@data.keys[:n].T/np.sqrt(T)
    w = np.exp(logits-logits.max(axis=1,keepdims=True))
    w /= w.sum(axis=1,keepdims=True)
    dense, rms = w@data.raw[:n], np.sqrt(w@data.raw_norm2[:n])
    error = np.linalg.norm(out-dense,axis=1)
    ratio = np.divide(error,rms,out=np.full_like(error,np.inf),where=rms>0.)
    ratio[(error==0.) & (rms==0.)] = 0.
    if np.any(ratio>upper):
        # A large common score can defeat any binary64 unshifted observer.
        # Re-evaluate with exact BF16 dots before applying the dense comparison.
        sl, sh = ci.scores_shifted_exact(q,data.keys[:n])
        w = np.exp((sl+sh)*.5)
        w /= w.sum(axis=1,keepdims=True)
        dense, rms = w@data.raw[:n], np.sqrt(w@data.raw_norm2[:n])
        error = np.linalg.norm(out-dense,axis=1)
        ratio = np.divide(error,rms,out=np.full_like(error,np.inf),where=rms>0.)
        ratio[(error==0.) & (rms==0.)] = 0.
    assert np.all(np.isfinite(upper) & (ratio<=upper) & (upper<=LIMIT))
    return ratio


def snapshot(data, n, p, arm):
    kd = align(32+8*(p+1))
    split = arm != "complete"
    vd = align(32+(16 if split else 8)*(p+1))
    k = int(data.key_prices[:p].sum())
    v = int((data.split_prices if split else data.complete_prices)[:p].sum())
    meta = align(STRIDE[arm.split("-")[0]]*p) if split else 0
    return 2*(n-p*T)*ROW+kd+vd+k+v+meta


def bill(data, offset, n, p, prev, arm, mask):
    kd = align(32+8*(p+1))
    split = arm!="complete"
    vd = align(32+(16 if split else 8)*(p+1))
    tail = (n-p*T)*ROW
    vals = data.split_prices if split else data.complete_prices
    b = {"append_raw_pair_write":2*ROW} if offset else {}
    stride = STRIDE[arm.split("-")[0]] if split else 0
    if p!=prev:
        b.update(seal_ledger(prev*T,p*T,int(data.key_prices[:prev].sum()),int(data.key_prices[:p].sum()),kd,
                  int(vals[:prev].sum()),int(vals[:p].sum()),vd,
                  align(stride*p)-(stride*prev//T)*T,n))
        if (stride*prev)%T:
            b["seal_certificate_boundary_read"] = T
    omitted = int(data.prices[:p,2][mask].sum()) if mask is not None else 0
    b.update(key_read=kd+int(data.key_prices[:p].sum())+tail,value_read=vd+int(vals[:p].sum())+tail-omitted,
             fallback_read=0)
    if split:
        b["certificate_read"] = align(stride*p)
    return b, omitted


def group_trial(qs,kw,vw,positions,offsets,arms,group):
    all_p = (positions+1-64)//T
    pmax = int(all_p[-1])
    data = Pages(kw,vw,pmax,{arm.split("-")[0] for arm in arms})
    rows = []
    previous = 0
    for ix in offsets:
        n, p = int(positions[ix])+1, int(all_p[ix])
        assert 64<=n-p*T<=191
        phase = "cold" if ix==0 else "seal" if all_p[ix]!=all_p[ix-1] else "warm"
        assert ix==0 or phase=="seal" or previous==p
        q = roll.decode(qs[ix])
        try:
            with np.errstate(all="ignore"):
                ordinary = normal_pass(q,data,p,n,arms)
            reason = "unusable normalizer or weighted energy"
        except (ArithmeticError,ValueError) as exc:
            ordinary,reason = {},str(exc)
        row = dict(group=group,offset=ix,position=n-1,phase=phase,pages=p,arms={})
        for arm in ("complete",*arms):
            out, upper, mask = ordinary.get(arm,(None,None,None))
            b, omitted = bill(data,ix,n,p,previous,arm,mask)
            good = upper is not None and np.all(np.isfinite(upper) & (upper<=LIMIT))
            failure, exact, terminal = None, False, None
            if not good:
                failure = "final bound above limit" if upper is not None else reason
                out,upper,terminal,traffic,exact,extra = full_retry(q,data,p,n,arm!="complete")
                if arm == "complete":
                    # This is the archived complete path, including the exact
                    # score pass when needed. Charge the observed partial first
                    # attempt and every actual retry read, even on terminal exit.
                    b["key_read"],b["value_read"] = (x-y for x,y in zip(traffic,extra))
                    b["fallback_read"] = sum(extra)
                else:
                    b["fallback_read"] = sum(traffic)
            rec = dict(bill=b,bytes=sum(b.values()),capacity_B=snapshot(data,n,p,arm),
                       eligible_refinements=int(np.count_nonzero(data.prices[:p,2])),
                       omitted_refinements=int(mask.sum()) if mask is not None else 0,omitted_B=omitted,
                       mask_hex=np.packbits(mask,bitorder="little").tobytes().hex() if mask is not None else None,
                       fallback=(not good and arm!="complete") or exact,exact_score_retry=exact,
                       fallback_reason=failure,terminal_uncertified=terminal)
            if out is not None:
                err = observed(q,data,n,out,upper)
                rec.update(output_sha256=sha256(out.astype("<f8").tobytes()).hexdigest(),
                           bound=upper.tolist(),observed=err.tolist())
            row["arms"][arm] = rec
        rows.append(row)
        previous = p
    states = []
    for p in np.unique(all_p):
        sel = np.flatnonzero(all_p==p)
        # Peak inside a phase occurs at its last position because only raw rows grow.
        last = int(sel[-1])
        states.append(dict(first=int(sel[0]),last=last,pages=int(p),
                           capacity_at_last={arm:snapshot(data,int(positions[last])+1,int(p),arm)
                                             for arm in ("complete",*arms)}))
    wire = dict(group=group,keys=data.key_prices.tolist(),values=data.prices.tolist(),
                complete_mode=np.bincount(data.modes,minlength=3).tolist(),certificate_sha256=data.cert_hashes,
                capacity_states=states)
    return rows, wire


def trial(repo,work,case,layer,out,arms,override):
    modules(repo,work)
    manifest_path=case/"manifest.json"
    m=json.loads(manifest_path.read_bytes())
    layer_file=case/f"layer_{layer:02d}.npz"
    digest=file_hash(layer_file)
    assert digest==m["layer_file_sha256"][layer_file.name]
    with np.load(layer_file,allow_pickle=False) as f:
        q,k,v,pos=(f[name] for name in ("q","k","v","query_positions"))
    for name,arr in (("q",q),("k",k),("v",v)):
        assert arr.dtype==np.dtype("<u2")
        assert sha256(arr.tobytes(order="C")).hexdigest()==m["operand_sha256_le_u16"][str(layer)][name]
        assert not np.any((arr&0x7f80)==0x7f80)
    assert pos.tolist()==m["query_positions"] and np.all(np.diff(pos)==1)
    assert k.shape==v.shape and k.shape[0]==int(pos[-1])+1 and len(pos)==len(q)
    groups=k.shape[1]
    sharing=q.shape[1]//groups
    assert sharing*groups==q.shape[1] and q.shape[2]==k.shape[2]==T and sharing>0
    offsets=offsets_for(pos)
    if override is not None:
        seals=np.flatnonzero(np.diff((pos+1-64)//T))+1
        offsets=sorted({0,*override,*map(int,seals)})
        assert all(0<=i<len(pos) for i in offsets)
    rows, wires=[],[]
    for g in range(groups):
        rs, wire=group_trial(q[:,g*sharing:(g+1)*sharing],k[:,g],v[:,g],pos,offsets,arms,g)
        rows.extend(rs)
        wires.append(wire)
    item=dict(case=m["id"],workload=m["workload"],model=m.get("model"),nominal_context=m.get("nominal_context"),
              groups=groups,sharing_heads=sharing,layer=layer,capture_sha256=digest,manifest_sha256=file_hash(manifest_path),
              source_sha256=file_hash(Path(__file__)),arms=arms,offsets=offsets,query_positions=pos.tolist(),
              unmeasured_append_B=(len(pos)-len(offsets))*2*ROW*groups,rows=rows,wire=wires)
    write_receipt(out/f"{m['id']}-L{layer:02d}.json.gz",item)
    return m["id"],layer,len(rows),sum(r["arms"][arms[-1]]["bytes"]-r["arms"]["complete"]["bytes"] for r in rows)


def main():
    parser=ArgumentParser(description=__doc__)
    for name in ("repo","captures","out"):
        parser.add_argument(name,type=Path)
    parser.add_argument("--case",action="append")
    parser.add_argument("--layers",type=int,nargs="+")
    parser.add_argument("--arms",choices=("all",*ARMS),default="all")
    parser.add_argument("--jobs",type=int,default=4)
    parser.add_argument("--offsets",type=int,nargs="+",help="development crosschecks only")
    args=parser.parse_args()
    repo,captures,out=(p.resolve() for p in (args.repo,args.captures,args.out))
    out.mkdir(parents=True,exist_ok=True)
    work=out/"working"
    work.mkdir(exist_ok=True)
    arms=list(ARMS if args.arms=="all" else (args.arms,))
    cases=[captures/name for name in args.case] if args.case else sorted(p.parent for p in captures.glob("*/manifest.json"))
    assert cases
    jobs=[]
    for case in cases:
        m=json.loads((case/"manifest.json").read_bytes())
        layers=args.layers if args.layers is not None else sorted(map(int,m["operand_sha256_le_u16"]))
        jobs.extend((repo,work,case,layer,out,arms,args.offsets) for layer in layers)
    if args.jobs==1:
        for job in jobs: print(*trial(*job),flush=True)
    else:
        with ProcessPoolExecutor(max_workers=args.jobs,mp_context=multiprocessing.get_context("spawn")) as pool:
            futures=[pool.submit(trial,*job) for job in jobs]
            for f in as_completed(futures):print(*f.result(),flush=True)


if __name__=="__main__":
    main()
