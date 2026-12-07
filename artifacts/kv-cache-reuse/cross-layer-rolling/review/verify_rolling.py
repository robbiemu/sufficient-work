"""Independent high-precision outputs and cold-line accounting for nested Qwen K/V."""
from argparse import ArgumentParser
from decimal import Decimal as D, getcontext
import gzip
from hashlib import sha256
import json
import os
from pathlib import Path
import struct
import sys
import zlib

for name in ("VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[name] = "1"
import numpy as np

T, DIM, HF, ETA = 128, 128, 6, D("0.049")
ZERO = D(0)
ONE = D(1)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def words_to_float(words):
    return (words.astype("<u4") << 16).view("<f4").astype(float)


def to_word(values):
    return (np.asarray(values, dtype="<f4").view("<u4") >> 16).astype("<u2")


def align(n):
    return (int(n) + 127) // 128 * 128


def serialized_size(data):
    return min(len(data), align(len(zlib.compress(data, 1)) + 2)) if data else 0


def pack(parts, nbits):
    digits = np.arange(nbits, dtype=np.uint8)
    return np.packbits((parts[:, None] >> digits) & 1, bitorder="little").tobytes()


def signed_unpack(data, nbits):
    bits = np.unpackbits(np.frombuffer(data, dtype="u1"), bitorder="little").reshape(-1, nbits)
    mags = np.sum(bits * (1 << np.arange(nbits)), axis=1)
    return np.where(mags & (1 << (nbits - 1)), mags - 2**nbits, mags)


def interleaved_to_nested(record):
    """Recover old code digits and construct new streams independently of their writer."""
    native = memoryview(record)
    tags = []
    for tagbyte in native[:32]:
        tags.extend(((tagbyte >> shift) & 3 for shift in (0, 2, 4, 6)))
    pre, refine = bytearray(native[:32]), bytearray()
    pos = 32
    coarse = np.empty((T, DIM))
    fine = np.empty((T, DIM))
    counts = [0, 0, 0, 0]
    zero_bin = [0, 0]
    for row, ty in enumerate(tags):
        counts[ty] += 1
        w = (4, 6, 8, 16)[ty]
        if w == 16:
            raw = native[pos:pos+2*DIM]
            pos += 2*DIM
            pre.extend(raw)
            coarse[row] = fine[row] = words_to_float(np.frombuffer(raw, dtype="<u2"))
            continue
        scale_data = native[pos:pos+4]
        scale, = struct.unpack("<f", scale_data)
        pos += 4
        end = pos + w*DIM//8
        code = signed_unpack(native[pos:end], w)
        pos = end
        sgn = np.where(code < 0, -1, 1)
        digit = (np.abs(code) // (2**(w-4)) + np.where(sgn < 0, 8, 0)).astype("u1")
        pre.extend(scale_data)
        pre.extend(pack(digit, 4))
        step = 2**(w-4)
        lo = np.abs(code) % step
        if w > 4:
            refine.extend(pack(lo.astype("u1"), w-4))
            zero_bin[0] += int(np.sum(code == 0))
            zero_bin[1] += int(np.sum((code < 0) & (np.abs(code) < step)))
        coarse[row] = sgn * ((np.abs(code) - lo) + (step-1)/2) * scale
        fine[row] = code.astype(float) * scale
    assert not any(native[pos:]) and pos <= len(record)
    p = bytes(pre).ljust(align(len(pre)), b"\0")
    s = bytes(refine).ljust(align(len(refine)), b"\0")
    return p, s, coarse, fine, counts, zero_bin


def bfint(word):
    w = int(word)
    biased, fract = (w >> 7) & 255, w & 127
    u = ((128+fract) << (biased-1)) if biased else fract
    return -u if w & 0x8000 else u


def decfloat(x):
    return D.from_float(float(x))


def intunits(*arrays):
    maps = []
    last = 0
    for arr in arrays:
        vals, inv = np.unique(arr, return_inverse=True)
        splits = [float(v).as_integer_ratio() for v in vals]
        pows = [d.bit_length()-1 for _, d in splits]
        last = max(last, max(pows))
        maps.append((arr.shape, inv.reshape(-1), splits, pows))
    result = [np.array([n << (last-p) for (n, _), p in zip(splits, pows)], dtype=object)[idx].reshape(shape)
              for shape, idx, splits, pows in maps]
    return 2**last, result


def exact_caps(raw, coarse, fine, fields):
    """Check row fields, mean error, and the exact rational centered Gram row sums."""
    from fractions import Fraction
    center, gamma, sigma, elo, rup = fields
    denom, (r, c, f, centerint) = intunits(raw, coarse, fine, center)
    E = r-c
    sums = E.sum(axis=0)
    g = sums-T*centerint
    gamma2 = Fraction(sum(g*g), (denom*T)**2)
    assert gamma2 <= Fraction(float(gamma))**2
    centered = T*E - sums
    gram = centered.T @ centered
    gershgorin = Fraction(max(np.sum(np.abs(gram), axis=1)), (T*denom)**2)
    assert gershgorin <= Fraction(float(sigma))**2
    for i, (rv, fv) in enumerate(zip(r, f)):
        energy = Fraction(sum(rv*rv), denom**2)
        delta = rv - fv
        err2 = Fraction(sum(delta*delta), denom**2)
        assert Fraction(float(elo[i])) <= energy
        assert np.isinf(rup[i]) or err2 <= Fraction(float(rup[i]))**2
        assert err2 <= Fraction(49,1000)**2 * energy
    return dict(exact_gram_to_sigma_sq=(float(gershgorin)/sigma**2 if sigma>0 else 0),
                exact_mean_error_to_gamma_sq=(float(gamma2)/gamma**2 if gamma>0 else 0))


def actual_score_weights(qwords, kwords):
    """Compute exact integer BF16 dots, followed by the independent Decimal exponential."""
    table = np.array([bfint(i) for i in range(65536)], dtype=object)
    qi = table[qwords]
    dots = np.empty((len(qwords), len(kwords)), dtype=object)
    for i in range(0,len(kwords),T):
        dots[:,i:i+T] = qi @ table[kwords[i:i+T]].T
    scale = D(2)**(-266) / D(DIM).sqrt()
    weights = []
    for row in dots:
        # Independent shift can avoid extreme common offsets, including adversarial ones.
        maxdot = max(row)
        values = {}
        wr = []
        for dot in row:
            d = dot-maxdot
            if d not in values:
                values[d] = (D(d)*scale).exp()
            wr.append(values[d])
        weights.append(wr)
    return weights


def bfnorms(words):
    table = np.array([bfint(i)**2 for i in range(65536)], dtype=object)
    unit = D(2)**(-266)
    result = []
    for i in range(0,len(words),256):
        result.extend(D(s)*unit for s in table[words[i:i+256]].sum(axis=1))
    return result


def dense_error(w, vwords, norms, output):
    table = np.empty(65536, dtype=object)
    used = np.unique(vwords)
    table[used] = [decfloat(x) for x in words_to_float(used)]
    numer = np.full(len(output), ZERO, dtype=object)
    for i in range(0,len(w),256):
        count = min(256, len(w)-i)
        numer += np.array(w[i:i+count], dtype=object) @ table[vwords[i:i+count]]
    z = sum(w)
    q = sum(x*size for x,size in zip(w,norms))
    error2 = sum((m-z*decfloat(o))**2 for m,o in zip(numer,output))
    return (error2/(z*q)).sqrt() if q else ZERO if error2==0 else D("Infinity")


def decimal_mask(weights, norms, tape):
    """Exact-real version of the policy, with a full guard evaluated for every proposed skip."""
    pages = tape.pool//T
    sell = [False]*pages
    z = [sum(w[tape.pool:]) for w in weights]
    q = [sum(x*y for x,y in zip(w[tape.pool:],norms[tape.pool:])) for w in weights]
    bound = [ZERO]*len(z)
    closest = None
    for tile in reversed(range(pages)):
        _, gamma, sigma, energies, row_errors = tape.get_fields(tile)
        gamma, sigma = decfloat(gamma), decfloat(sigma)
        lower = list(map(decfloat, energies))
        upper = list(map(decfloat, row_errors))
        fine, coarse, ratios = [], [], []
        for h, w in enumerate(weights):
            a = w[tile*T:(tile+1)*T]
            mass = sum(a)
            z[h] += mass
            q[h] += sum(x*y for x,y in zip(a,lower))
            mean = mass / T
            norm = sum((wi-mean)**2 for wi in a).sqrt()
            candidate = bound[h]+mass*gamma+norm*sigma
            coarse.append(candidate)
            fine.append(bound[h]+sum(x*y for x,y in zip(a,upper)))
            ratios.append(candidate/(z[h]*q[h]).sqrt() if q[h]>0 else D("Infinity"))
        headmax = max(ratios)
        if tape.suffix_bytes(tile)>0:
            dist = abs(headmax-ETA)
            closest = dist if closest is None else min(closest, dist)
            sell[tile] = headmax <= ETA
        bound = coarse if sell[tile] else fine
    return sell, float(closest) if closest is not None else None


def construct(q, k, v, repo, work, synthetic=False):
    from growing_wire import Values
    from split_values import SplitValues
    import check_mass_formats as fmt
    pages = len(k)//T
    kcache = fmt.DeflateCache()
    for i in range(0,len(k),7*T):
        kcache.append(k[i:i+7*T])
    old = Values(.049)
    old.append(v)
    tape = SplitValues(.049, compress=True)
    for i in range(0,len(v),11*T):
        tape.append(v[i:i+11*T])
    orig, pre, refine = [],[],[]
    small_checks, counts, zero_bins = {}, [0]*4, [0,0]
    for tile,(at,end) in enumerate(zip(old.entries,old.entries[1:])):
        row = bytes(old.stream[at:end])
        p,s,c,f,count,zero = interleaved_to_nested(row)
        counts = [a+b for a,b in zip(counts,count)]
        zero_bins = [a+b for a,b in zip(zero_bins,zero)]
        orig.append(serialized_size(row))
        pre.append(serialized_size(p))
        refine.append(serialized_size(s))
        assert (orig[-1],pre[-1],refine[-1]) == (tape.base_record_bytes(tile), tape.prefix_bytes(tile),tape.suffix_bytes(tile))
        tag_p, tag_s = struct.unpack_from("<QQ", tape.directory(), 32+16*tile)
        for bank, tag, predicted, size in [(tape._prefix,tag_p,p,pre[-1]),(tape._suffix,tag_s,s,refine[-1])]:
            start=tag & -128
            data = bytes(bank[start:start+size])
            if tag & 1:
                m, = struct.unpack_from("<H",data)
                assert not any(data[2+m:])
                data = zlib.decompress(data[2:2+m])
            assert data == predicted
        assert np.array_equal(c.view("u8"), tape.decode(tile,True).view("u8"))
        assert np.array_equal(f.view("u8"), tape.decode(tile,False).view("u8"))
        if synthetic or tile in {0,pages//2,pages-1}:
            raw = words_to_float(v[tile*T:(tile+1)*T])
            small_checks[str(tile)] = exact_caps(raw, c, f, tape.get_fields(tile))
    return kcache, tape, np.array(orig), np.array(pre), np.array(refine), counts, zero_bins, small_checks


def synthetic_case():
    rng = np.random.default_rng(39061)
    n = 448
    values = rng.normal(size=(n, DIM)) * .2
    # Multiple widths, including 4-bit scale-zero rows and both signed zero bins for wider codes.
    values[::13] = 0
    values[1::13] = 0
    values[1::13,0] = 1
    k = np.zeros((n, DIM))
    q = np.zeros((HF,DIM))
    q[:,0] = [7,8,4,5,6,8]
    q[:,1] = [1,0,-1,1,1,-1]
    k[:,1] = rng.integers(-2,3,size=n)
    k[0,0] = 16
    k[T:2*T,1] = 0
    return to_word(q),to_word(k),to_word(values)


def verify_one(args, roll):
    import check_mass_formats as fmt
    if args.case is None:
        q,k,v = synthetic_case()
        n = len(v)
        capture = None
        records = []
    else:
        capture = args.captures/args.case/f"layer_{args.layer:02d}.npz"
        manifest = json.loads((capture.parent/"manifest.json").read_bytes())
        assert digest(capture) == manifest["layer_file_sha256"][capture.name]
        with np.load(capture,allow_pickle=False) as data:
            n = int(data["query_positions"][args.offset])+1
            q = data["q"][args.offset,6*args.group:6*(args.group+1)]
            k = data["k"][:n,args.group]
            v = data["v"][:n,args.group]
        records = []
        if args.receipt:
            src=json.loads(gzip.decompress(args.receipt.read_bytes()))
            assert src["source"]["capture_sha256"]==digest(capture)
            records=[r for r in src["rows"] if r["group"]==args.group]
    pool = (n-64)//T*T
    keys,tape,orig,pre,suf,counts,zero,small = construct(q,k[:pool],v[:pool],args.repo,args.work,capture is None)
    query,tail_k,tail_v = words_to_float(q),words_to_float(k[pool:]),words_to_float(v[pool:])
    output,upper,mask,kread,vread,cert = roll.rolling(query,fmt.DeflateReader(keys),tail_k,tail_v,tape)
    assert np.all(upper<=.05)
    assert kread==len(keys.metadata())+len(keys.stream)+256*(n-pool)
    vd0 = align(32+8*(pool//T+1))
    vd1 = align(32+16*(pool//T+1))
    assert vread==vd1+256*(n-pool)+int((pre+suf*(~mask)).sum())
    assert cert==896*(pool//T)
    weights = actual_score_weights(q,k)
    norms = bfnorms(v)
    gate, margin = decimal_mask(weights,norms,tape)
    assert gate==mask.tolist()
    heads = range(HF) if capture is None else [args.head]
    obs = {}
    for h in heads:
        e = dense_error(weights[h],v,norms,output[h])
        assert e <= decfloat(upper[h])
        obs[str(h)] = dict(decimal_observed=float(e),reported_bound=float(upper[h]))
    out_hash=sha256(output.astype("<f8").tobytes()).hexdigest()
    mx=mask.astype(np.uint8)
    result=dict(case=args.case or "synthetic",layer=args.layer,offset=args.offset,group=args.group,rows=n,
        widths=counts,zero_magnitude_and_negative_low_bin=zero,exact_integer_caps=small,
        high_precision_heads=obs,smallest_true_gate_distance=margin,coarse_tiles=int(mx.sum()),
        mask_hex=np.packbits(mx,bitorder="little").tobytes().hex(), output_sha256=out_hash,
        key_read=kread,value_read=vread,certificate_read=cert,
        original_complete_value_read=int(orig.sum())+vd0+256*(n-pool),
        oracle_complete_value_read=vd0+int(np.minimum(orig,pre+suf).sum())+256*(n-pool),
        typed_complete_value_read=vd1+int((pre+suf).sum())+256*(n-pool))
    if capture:
        result["capture_sha256"]=digest(capture)
        phases={}
        before=0
        for row in records:
            if row["rows"]>n: continue
            p=row["sealed"]//T
            nn=row["rows"]
            tail=256*(nn-p*T)
            m=np.unpackbits(np.frombuffer(bytes.fromhex(row["rolling"]["coarse_mask_hex"]),dtype="u1"),bitorder="little",count=p).astype(bool)
            assert not row["rolling"]["retry"] and not row["complete"]["retry"]
            price0 = align(32+8*(p+1))+tail+int(orig[:p].sum())
            price1 = align(32+16*(p+1))+tail+int((pre[:p]+suf[:p]*(~m)).sum())
            for which,price in [("complete",price0),("rolling",price1)]:
                bill=row[which]["bill"]
                assert bill["value_read"]==price and bill["fallback_read"]==0
                assert bill.get("append_raw_pair_write",0)==(512 if row["offset"] else 0)
                assert sum(bill.values())==row[which]["bytes"]
                if before!=p:
                    seal = orig if which=="complete" else pre+suf
                    static = 0 if which=="complete" else 896*(p-before)
                    dsz=align(32+(8 if which=="complete" else 16)*(p+1))
                    assert bill["seal_raw_pair_read"]==512*T*(p-before)
                    assert bill["seal_value_data_write"]==int(seal[before:p].sum())
                    assert bill["seal_value_directory_write"]==dsz and bill["seal_static_write"]==static
                    if not before: assert bill["cold_raw_tail_write"]==2*tail
                    else: assert bill["seal_directory_read"]==bill["seal_key_directory_write"]+dsz
                if which=="rolling": assert bill["certificate_read"]==896*p
            if row["offset"]==args.offset:
                assert row["rolling"]["coarse_mask_hex"]==result["mask_hex"]
                assert row["rolling"]["output_sha256"]==result["output_sha256"]
                assert row["rolling"]["bound"]==upper.tolist()
                assert row["rolling"]["bill"]["key_read"]==kread
            oracle_imp = int((orig[:p]-np.minimum(orig[:p],pre[:p]+suf[:p])).sum())
            if before!=p:
                oracle_imp += int((orig[before:p]-np.minimum(orig[before:p],pre[before:p]+suf[before:p])).sum())
            cat=phases.setdefault(row["phase"],dict(calls=0,delta_sum=0,oracle_complete_delta_sum=0))
            cat["calls"]+=1
            d=row["rolling"]["bytes"]-row["complete"]["bytes"]
            cat["delta_sum"]+=d
            cat["oracle_complete_delta_sum"]+=d+oracle_imp
            before=p
        if records: result["verified_receipt_phases"]=phases
    return result


def fallback_test(roll, qwords, kwords, vwords):
    import check_mass_formats as fmt
    import coded_value_stream as stream
    pool=128
    keys,tape,orig,pre,suf,_,_,_ = construct(qwords,kwords[:pool],vwords[:pool],None,None,False)
    q,k,v=map(words_to_float,(qwords,kwords,vwords))
    try:
        roll.rolling(q,fmt.DeflateReader(keys),k[pool:],v[pool:],tape)
    except (ArithmeticError,ValueError) as exc:
        reason=str(exc)
    else:
        raise AssertionError("expected directed retry")
    kd = len(keys.metadata())
    keypg = np.diff(np.array(keys.entries+[len(keys.stream)<<16],dtype='u8')>>16)
    caller=roll.CompleteWire(k,v[pool:],tape,kd,keypg)
    caller.split=True
    with np.errstate(all="ignore"):
        out,bd,retry,extra=stream.decision(q,caller,len(k),.049)
    wb=actual_score_weights(qwords,kwords)
    norms=bfnorms(vwords)
    actual=dense_error(wb[0],vwords,norms,out[0])
    assert actual<=decfloat(bd[0])
    full_k=kd+int(keypg.sum())+256*(len(k)-pool)
    full_v=tape.directory_bytes+int((pre+suf).sum())+256*(len(k)-pool)
    billed=caller.traffic()
    if retry: assert extra==(2*full_k,full_v) and billed[0]>=2*full_k and billed[1]>=full_v
    else: assert billed==(full_k,full_v)
    return dict(reason=reason,exact_score_retry=retry,actual=float(actual),bound=float(bd[0]),fallback_kv=list(billed),
                extra_complete_retry=list(extra),complete_split_kv=[full_k,full_v])


def main():
    parser=ArgumentParser(description=__doc__)
    for key in ("repo","program","work","out"): parser.add_argument(key,type=Path)
    parser.add_argument("--captures",type=Path)
    parser.add_argument("--case")
    parser.add_argument("--layer",type=int,default=0)
    parser.add_argument("--offset",type=int,default=0)
    parser.add_argument("--group",type=int,default=0)
    parser.add_argument("--head",type=int,default=0)
    parser.add_argument("--receipt",type=Path)
    args=parser.parse_args()
    getcontext().prec=75
    sys.path.insert(0,str(args.program))
    import rolling_replay as roll
    roll.modules(args.repo,args.work)
    result=verify_one(args,roll)
    if not args.case:
        n=192
        q=np.zeros((HF,DIM))
        k=np.zeros((n,DIM))
        v=np.zeros_like(k)
        q[:,0]=2.**60
        q[:,1]=1
        k[:,0]=2.**60
        k[0,1]=128
        v[0,0]=1
        result["cancellation_fallback"]=fallback_test(roll,to_word(q),to_word(k),to_word(v))
        result["zero_signal_fallback"]=fallback_test(roll,to_word(q*0),to_word(k*0),to_word(v*0))
    result["reader_sha256"]=digest(args.program/"rolling_replay.py")
    result["writer_sha256"]=digest(args.program/"split_values.py")
    result["audit_sha256"]=digest(Path(__file__))
    args.out.write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(result))


if __name__=="__main__":
    main()
