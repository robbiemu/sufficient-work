"""Independent original-population and finite-grid audit of the two endpoints."""
import argparse
from decimal import Context, Decimal, ROUND_CEILING
from fractions import Fraction as F
import gzip
import hashlib
import importlib.util
import json
import math
import os
from pathlib import Path
import sys

import numpy as np

import dense_support as ds
import finite_field_review as field


CAL = ("pg19-16384", "pg19-32768", "ruler-16384", "ruler-32768", "ruler-65536")
PHASES = (65088, 65471)
N = 65536
CONTEXT = Context(prec=100)


def digest(x):
    return hashlib.sha256(x).hexdigest()


def xsum(values, square=False):
    "Exact dyadic sum; each term is a binary64 word or its exact square."
    pairs = [float(x).as_integer_ratio() for x in values]
    if not pairs:
        return F(0)
    exponent = max(d.bit_length()-1 for _, d in pairs)
    acc = sum((n << (exponent+1-d.bit_length())) ** (2 if square else 1)
              for n, d in pairs)
    return F(acc, 1 << ((2 if square else 1)*exponent))


def peak(values):
    return max(abs(int(values.min())), abs(int(values.max())))


def fits_inner(left, right):
    assert max(sum(map(abs, map(int, x))) for x in left) * peak(right) < 2**63


def exp_interval(integer, shift):
    integer = np.ascontiguousarray(integer, dtype=np.int64)
    lo = np.empty(integer.shape, dtype=float)
    hi = np.empty(integer.shape, dtype=float)
    ds.lib.weights(integer, integer.size, shift, 128, lo, hi)
    return lo, hi


def rotate(q, phase, frequencies):
    angle = np.asarray(phase)[..., None] * frequencies
    u, v = np.split(q, 2, axis=-1)
    return np.concatenate([np.cos(angle)*u - np.sin(angle)*v,
                           np.sin(angle)*u + np.cos(angle)*v], axis=-1)


def reconstruct_calibration(raw, receipt, config):
    with (raw / "pg19-65536/manifest.json").open() as f:
        manifest = json.load(f)
    assert digest(config.read_bytes()) == manifest["checkpoint_sha256"]["config.json"]
    conf = json.loads(config.read_bytes())
    assert conf["no_rope_layers"][17] and conf["rope_scaling"] is None
    freq = (np.float32(conf["rope_theta"]) ** (np.arange(0,128,2,dtype="<f4") / 128))
    freq = np.reciprocal(freq).astype("<f8")
    base = []
    for name in CAL:
        path = raw / name / "layer_17.npz"
        assert digest(path.read_bytes()) == receipt["calibration"][name]
        with np.load(path, allow_pickle=False) as a:
            phasefree = rotate(ds.bf(a["q"][:, :4]), -a["query_positions"][:, None], freq)
            base.append(phasefree.reshape(-1,128))
            if name == "ruler-65536":
                anchor_family = phasefree.mean(0)
                ruler_keys = ds.bf(a["k"][:65024, 0])
    anchors = np.array([rotate(anchor_family, pos, freq) for pos in PHASES])
    assert digest(anchors.astype("<f8").tobytes()) == receipt["anchors_sha256"]
    calibration = np.concatenate([rotate(np.concatenate(base), pos, freq) for pos in PHASES])
    ruler_pages = ruler_keys.reshape(-1,128,128)
    centered = (ruler_pages - ruler_pages.mean(1, keepdims=True)).reshape(-1,128)
    eig, mat = np.linalg.eigh(centered.T @ centered / len(centered))
    assert eig.min() > 0.
    s = np.sqrt(eig)
    root = (mat*s) @ mat.T
    inverse = (mat/s) @ mat.T
    _, _, axes = np.linalg.svd(calibration @ root, full_matrices=False)
    matrix = axes @ inverse
    matrix *= np.sign(matrix[np.arange(128), abs(matrix).argmax(1)])[:,None]
    basis = np.rint(matrix*512).astype("<i2")
    assert digest(basis.tobytes()) == receipt["basis_sha256"]
    b = basis.astype(float) / 512
    coefficient = np.linalg.solve(b.T, calibration.T).T
    widths = np.ptp((ruler_keys @ b.T).reshape(-1,128,128), axis=1).mean(0)
    merit = np.square(widths)*(coefficient*coefficient).mean(0)
    bits = np.ones(128, dtype=np.int64)
    for _ in range(32):
        # Marginal improvement of one more grid bit on this coordinate.
        delta = (1/(2.**bits-1)**2) - (1/(2.**(bits+1)-1)**2)
        bits[np.argmax(np.where(bits < 7, merit*delta, 0.))] += 1
    assert np.array_equal(bits, receipt["widths"])
    return basis, bits, anchors


def rank_ids(anchors, k, count, peg=None):
    # Subtract row zero in the key coordinate space before multiplying.
    proposals = anchors @ (k - (k[0] if peg is None else peg)).T / math.sqrt(128)
    proposals[:,0] += math.log(2)
    return [np.array(sorted(np.argsort(-p.max(0), kind="stable")[:count])) for p in proposals]


def fields(stream, bits):
    stream = np.asarray(stream, dtype=np.int64)
    out = np.empty((len(stream),len(bits)), dtype=np.int64)
    offset = 0
    for j, width in enumerate(bits.tolist()):
        col, within = divmod(offset, 8)
        x = stream[:, col] >> within
        if within + width > 8:
            x = x | (stream[:, col+1] << (8-within))
        out[:,j] = x & ((1 << width)-1)
        offset += width
    return out


def covers_signed_logit(left, right):
    "Compare left >= (right * 2^-52)/sqrt(128) by exact integer arithmetic."
    num, den = float(left).as_integer_ratio()
    target = int(right)
    if num >= 0 > target:
        return True
    if num < 0 <= target:
        return False
    sqdiff = 128*(num*2**52)**2 - (target*den)**2
    return sqdiff >= 0 if num >= 0 else sqdiff <= 0


def observe(reader, q, basis, bits, frozen, phase, pivot):
    "Observe only the emitted exponent endpoints and variance operands; reconstruct their input separately."
    probs, variances = [], []
    exponent, sqrt = reader.iv.exp_bounds, reader.iv.sqrt_upper

    def logged_exp(lo, hi):
        ends = exponent(lo, hi)
        probs.append((np.array(hi), ends[1].copy()))
        return ends

    def logged_sqrt(a):
        if np.asarray(a).shape == (4,):
            variances.append(np.array(a))
        return sqrt(a)

    reader.iv.exp_bounds, reader.iv.sqrt_upper = logged_exp, logged_sqrt
    try:
        result, comp = reader.upper(q, basis.tobytes(), bits.astype("u1").tobytes(),
                                    frozen, phase, pivot)
    finally:
        reader.iv.exp_bounds, reader.iv.sqrt_upper = exponent, sqrt
    assert len(variances) == len(probs)//2 + 1
    return result, comp, probs, variances[:-1]


def verify_codes(q, kint, kscale, delta, shift, basis, bits, frozen, phase, mask,
                 digits, comp, probs, variances):
    grid = np.rint(np.linalg.solve(basis.astype(float).T/512, q.T).T * 2**19).astype(np.int64)
    m = len(mask)
    fits_inner(basis, kint[:m])
    y = (kint[:m] @ basis.T.astype(np.int64)) * (2**23 // kscale)
    data = np.frombuffer(frozen[0]["codes"][phase], dtype="u1", count=int((~mask).sum())*20)
    data = data.reshape(-1,20)
    rail_blob = np.frombuffer(frozen[0]["rails"], dtype="<i2").reshape(-1,2,128)
    active_pages = int(np.any(~mask.reshape(-1,128),axis=1).sum())
    assert len(probs) == 2*active_pages and len(variances) == active_pages
    per_head_sum = [F(0)]*4
    per_head_v2 = [F(0)]*4
    second_remainders, max_individual = [F(0)]*4,[F(0)]*4
    cursor = page_hit = 0
    z = F(comp["z_upper"])
    assert z*z >= 2*F(CONTEXT.next_plus(CONTEXT.ln(Decimal(800))))
    for j, rail in enumerate(rail_blob):
        sl = slice(j*128, (j+1)*128)
        select = ~mask[sl]
        length = int(select.sum())
        x = y[sl]
        lo = x.min(0) // (2**26)
        hi = -((-x.max(0)) // (2**26))
        assert np.array_equal(rail, np.stack((lo,hi)))
        if length == 0:
            continue
        span = (hi-lo)*(2**10)
        step = -((-span) // ((2**bits)-1))
        unit = np.maximum(step,1)
        t_grid = (x-(lo*2**26)) // unit
        u = digits[sl].astype(np.int64)
        codes = (t_grid+u) // N
        actual = fields(data[cursor:cursor+length], bits)
        assert np.array_equal(actual, codes[select])
        cursor += length
        # The centered grid numerator on the 2^-33 lattice, before the absolute snap allowance.
        error = (65535-2*((t_grid+u)%N)) * step
        assert np.all(error[step[None,:].repeat(128,axis=0)==0] == 0)
        fits_inner(grid,error)
        score_error = grid @ error[select].T
        base = delta[:,sl][:,select]*2**(shift+52)
        assert peak(delta[:,sl])*2**(shift+52) + peak(score_error) < 2**63
        _, target = exp_interval(base+score_error,-52)
        sh, e = probs[page_hit*2]
        p, ep = probs[page_hit*2+1]
        assert all(covers_signed_logit(x,s) for x,s in zip(sh.flat,(base+score_error).flat))
        assert np.all(e >= target)
        vh = variances[page_hit]
        page_hit += 1
        for h in range(4):
            v = F(sum((int(c)*int(s))**2 for c,s in zip(grid[h],step)), 12*128*2**70)
            assert F(vh[h]) >= v
            assert F(p[h])**2 >= z*z*F(vh[h])
            exp_upper = F(CONTEXT.next_plus(CONTEXT.exp(Decimal.from_float(float(p[h])))))
            assert F(ep[h]) >= exp_upper
            per_head_sum[h] += xsum(e[h])
            per_head_v2[h] += F(vh[h])*xsum(e[h], square=True)
            amax = F(e[h].max())
            second_remainders[h] = max(second_remainders[h], amax*(exp_upper-1-F(p[h])))
            max_individual[h] = max(max_individual[h], amax*exp_upper)
    assert cursor == len(data) == comp["row_codes"]
    for h in range(4):
        assert per_head_sum[h] <= F(comp["decoded_sum"][h])
        assert z*z*per_head_v2[h] <= F(comp["spread_charge"][h])**2
        assert second_remainders[h] <= F(comp["largest_charge"][h])
        assert max_individual[h] <= F(comp["largest_individual_cap"][h])
    return cursor


def verify_append(k, basis, bits, digits, run, ledger, ids):
    start, count = ledger["start"], ledger["count"]
    native = k[start:start+count]
    kscale = ds.min_bf_scale(native)
    keys = (ds.bf(native) * kscale).astype(np.int64)
    assert np.array_equal(keys/kscale, ds.bf(native)) and 2**23 % kscale == 0
    fits_inner(basis,keys)
    y = (keys @ basis.T.astype(np.int64)) * (2**23 // kscale)
    lo = y.min(0) // 2**26
    hi = -((-y.max(0)) // 2**26)
    assert np.array_equal(np.frombuffer(run["rails"],dtype="<i2").reshape(2,128), [lo,hi])
    step = -((-(hi-lo)*2**10) // ((2**bits)-1))
    residues = (y-lo*2**26) // np.maximum(step,1)
    codes = (residues+digits[start:start+count]) // N
    for phase, selected in enumerate(ids):
        mask = np.ones(count,dtype=bool)
        mask[selected] = False
        raw = run["codes"][phase]
        used = int(mask.sum())*20
        assert np.array_equal(fields(np.frombuffer(raw[:used],"u1").reshape(-1,20),bits), codes[mask])
        assert not any(raw[used:])


def real_threshold(j):
    t = float(2.**(-j/4))
    lo, hi = t, t
    while F(lo)**4 > F(1,2**j):
        lo = math.nextafter(lo,-math.inf)
    while F(hi)**4 < F(1,2**j):
        hi = math.nextafter(hi,math.inf)
    return lo,hi


def directed_rms(word, vwords, wl, wu):
    v = ds.bf(vwords)
    shift = max(ds.grid_for((word,)), ds.min_bf_scale(vwords))
    V, X = (v*shift).astype(np.int64), (word.astype(float)*shift).astype(np.int64)
    assert np.array_equal(V/shift,v) and np.array_equal(X/shift, word)
    L = np.floor(wl*2**61).astype(np.int64)
    U = np.ceil(wu*2**61).astype(np.int64)
    dl, du, numerator, energy = ds.dense_moments(V,L,U)
    bounds = []
    for h in range(4):
        err = (abs(numerator[h]-dl[h]*X[h].astype(object)) +
               (du[h]-dl[h])*abs(V-X[h]).max(0).astype(object))
        bounds.append(F(sum(err*err), dl[h]*int(energy[h])))
    return bounds


def original(row, endpoint, mask, qwords, kwords, vwords, dense_control, expected_split):
    m,n = row["m"],row["n"]
    q,k,v = ds.bf(qwords),ds.bf(kwords[:n]),ds.bf(vwords[:n])
    Q,K = ds.min_bf_scale(qwords), ds.min_bf_scale(kwords[:n])
    qi,ki = (q*Q).astype(np.int64), (k*K).astype(np.int64)
    assert np.array_equal(q,qi/Q) and np.array_equal(k,ki/K)
    fits_inner(qi,ki)
    dots = qi @ ki.T
    assert dots.argmax(1).tolist() == endpoint["pivots"]
    delta = dots - dots.max(1)[:,None]
    shift = -(K*Q).bit_length()+1
    wl,wu = exp_interval(delta,shift)
    nominal_log = np.ldexp(dots.astype(float),shift) / math.sqrt(128)
    nominal = np.exp(nominal_log - nominal_log.max(1)[:,None])
    tape = ds.mark_tape(row)
    hidden = ~mask
    union = np.zeros(m, dtype=bool)
    words = []
    observed_counts, observed_hots = [],[]
    observed_losses, heavy_ids = [], []
    for h, (j,check) in enumerate(zip(endpoint["issuer"]["stops"],endpoint["issuer"]["checks"])):
        tlo,thi = real_threshold(j)
        mark_lo,mark_hi = np.nextafter(tape, -math.inf),np.nextafter(tape,math.inf)
        possible = wu[h,:m] >= np.nextafter(tlo*mark_lo,-math.inf)
        certain = wl[h,:m] >= np.nextafter(thi*mark_hi,math.inf)
        hot = wl[h,:m] >= thi
        assert np.array_equal(possible,certain) and np.array_equal(hot,wu[h,:m]>=tlo)
        assert np.all(~hot|certain)
        miss = hidden & certain
        loss = xsum(wu[h,:m][miss & hot]) + F(thi)*int((miss & ~hot).sum())
        ordinary = xsum(wu[h,:m][hidden])
        maximum = max(wu[h,:m][hidden])
        assert ordinary <= F(endpoint["validation"]["actual_ordinary_upper"][h]) <= F(endpoint["mass_cap"][h])
        assert maximum <= endpoint["validation"]["largest_unseen_weight_upper"][h] <= endpoint["components"]["largest_individual_cap"][h]
        assert loss <= F(check["observed_HT_upper"]) <= F(check["HT_upper"])
        assert miss.sum() == check["observed_missed_count"] <= check["count_upper"]
        assert (miss & hot).sum() == check["observed_heavy_missed"]
        assert bool(check["no_missed_heavy_certified"]) == bool(endpoint["components"]["largest_individual_cap"][h] < tlo)
        above = wl[h,:m][hidden] >= 2**-18
        assert np.array_equal(above,wu[h,:m][hidden]>=2**-18)
        assert above.sum() == endpoint["validation"]["missed_above_2pow18"][h]
        retrieved = xsum(wl[h,:m][mask & hot]) + F(tlo)*int((mask & certain & ~hot).sum())
        assert F(check["missed_pool_fraction_upper"]) >= loss/(retrieved+loss)
        # Compare the published homogeneous Poisson bound to independent 100-digit upper endpoints.
        ceil_decimal = Context(prec=100,rounding=ROUND_CEILING)
        risk_ratio = ceil_decimal.divide(Decimal(161*400),Decimal(3))
        log_upper = F(CONTEXT.next_plus(CONTEXT.ln(risk_ratio)))
        intensity = F(endpoint["mass_cap"][h])/F(tlo)
        dimensionless = min((intensity*(F(CONTEXT.next_plus(CONTEXT.exp(lam)))-1)+log_upper)/F(lam)
                            for lam in [Decimal(2)**k for k in range(-4,5)])
        ht_cap = dimensionless*F(thi)
        assert F(check["HT_upper"]) >= ht_cap and check["count_upper"] >= math.floor(dimensionless)
        assert F(check["missed_pool_fraction_upper"]) >= ht_cap/(retrieved+ht_cap)
        union |= certain & mask
        true_t = 2**(-j/4)
        paid_hot = mask & hot
        paid_light = mask & certain & ~hot
        vh = nominal[h,:m][paid_hot] @ v[:m][paid_hot]
        num = nominal[h,m:] @ v[m:] + vh + true_t*v[:m][paid_light].sum(0)
        denom = nominal[h,m:].sum()+nominal[h,:m][paid_hot].sum()+true_t*int(paid_light.sum())
        word = (num/denom).astype("<f4")
        assert digest(word.tobytes()) == check["word_sha256"]
        words.append(word)
        observed_counts.append(int(miss.sum()))
        observed_hots.append(int((miss & hot).sum()))
        observed_losses.append(math.nextafter(float(loss), math.inf))
        heavy_ids.append(np.flatnonzero(miss & hot).tolist())
    word = np.array(words)
    assert digest(word.tobytes()) == endpoint["output_sha256"]
    bounds = directed_rms(word, vwords[:n], wl, wu)
    assert all(v <= F(check["original_word_RMS_upper"])**2 for v,check in zip(bounds,endpoint["issuer"]["checks"]))
    assert (int(union.sum())+n-m)*256 == endpoint["issuer"]["values"]
    assert (n-m+int(mask.sum()))*256 == endpoint["direct_K_B"]
    assert expected_split["common_V_B"] == endpoint["split_V_B"] and expected_split["paid_K_B"] == endpoint["split_K_B"]
    assert endpoint["split_joint_margin_B"] == endpoint["split_V_B"]+endpoint["split_K_B"]-endpoint["issuer"]["values"]-endpoint["query_K_B"]
    dense = ((nominal @ v)/nominal.sum(1)[:,None]).astype("<f4")
    assert digest(dense.tobytes()) == dense_control["output_FP32_sha256"]
    dense_bounds = directed_rms(dense, vwords[:n], wl, wu)
    assert all(x <= F(y)**2 for x,y in zip(dense_bounds, dense_control["directed_RMS_bounds"]))
    assert dense_control["V_B"] == n*256
    return q, ki, K, delta, shift, dict(offset=row["offset"],stops=endpoint["issuer"]["stops"],
        group_sha256=digest(word.tobytes()),shared_mark_sha256=digest(tape.astype("<f8").tobytes()),
        missed_counts=observed_counts,missed_heavies=observed_hots,value_rows=int(union.sum())+n-m,
        missed_heavy_ids=heavy_ids, missed_HT_upper=observed_losses,
        fp32_words_le_hex=[w.astype("<f4").tobytes().hex() for w in words],
        per_head_rms_upper=[math.nextafter(math.sqrt(y),math.inf) for y in bounds],
        max_rms_upper=math.nextafter(max(map(math.sqrt,bounds)),math.inf),
        dense_rms_upper=math.nextafter(max(map(math.sqrt,dense_bounds)),math.inf))


def main():
    ap=argparse.ArgumentParser()
    for arg in ("repo", "raw", "packet", "out"):
        ap.add_argument(arg,type=Path)
    ap.add_argument("--paid-name", default="paid.json")
    ap.add_argument("--boundary-name", default="recent-boundary.json")
    a=ap.parse_args()
    assert __debug__
    sys.path.insert(0,str(a.packet.resolve()))
    src=a.packet/"dither_mass.py"
    spec=importlib.util.spec_from_file_location("dither",src)
    reader=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(reader)
    reader.setup(a.repo)
    receipt=json.loads((a.packet/a.paid_name).read_bytes())
    boundary=json.loads((a.packet/a.boundary_name).read_bytes())
    assert receipt["public_seed_hex"] == field.SEED.hex()
    digits=field.digit_table(field.SEED).reshape(-1,128)
    basis,bits,anchors = reconstruct_calibration(a.raw,receipt,Path(os.environ["K_SMOLLM3_CONFIG"]))
    archive_path=a.raw/"pg19-65536/layer_17.npz"
    with archive_path.open("rb") as f:
        assert hashlib.file_digest(f, "sha256").hexdigest() == receipt["archive_sha256"]
    with np.load(archive_path,allow_pickle=False) as archive:
        k,v=archive["k"][:,0], archive["v"][:,0]
        qwords=archive["q"][[0,-1],:4]
    index = a.repo/"artifacts/kv-cache-reuse/rolling-generalization/index/rows/smollm3/pg19-65536/layer_17.json.gz"
    with gzip.open(index) as f:
        rows=json.load(f)["rows"]
    split=json.loads((a.repo/"artifacts/kv-cache-reuse/rolling-pilots/split-prefix/paid.json").read_bytes())["replays"]
    cold=rank_ids(anchors,ds.bf(k[:65024]),6000)
    records=reader.writer(k,v,basis,bits.astype("u1"),anchors)
    for run, ledger in zip(records, receipt["publisher_runs"]):
        start,count,claim=ledger["start"],ledger["count"],ledger["claimed_per_phase"]
        assert len(run["descriptor"]) == 128 and run["descriptor"][72:120] == field.SEED
        assert list(np.frombuffer(run["descriptor"][:72],dtype="<u8"))[:3] == [start,count,claim]
        assert np.frombuffer(run["descriptor"][64:72],dtype="<u8")[0] == 1
        assert run["descriptor"][120:] == bytes(8) and ledger["published_seed_B_inside_descriptor"] == 48
        assert ledger["global_rails_read_B"] == (512 if start else 0)
        assert ledger["common_previous_norm_read_B"] == (128 if start else 0)
        assert ledger["generated_digits_per_row"] == 128
        ids=rank_ids(anchors,ds.bf(k[start:start+count]),claim,ds.bf(k[:1])[0])
        if start:
            verify_append(k,basis,bits,digits,run,ledger,ids)
        for phase,ii in enumerate(ids):
            expected=ii.astype("<u2").tobytes()
            assert run["ranks"][phase] == expected+bytes((-len(expected))%128)
            assert digest(run["ranks"][phase]) == ledger["ranks_sha256"][phase]
            assert digest(run["codes"][phase]) == ledger["code_sha256"][phase]
        code_stream_lines = ((count-claim)*20+127)//128
        assert ledger["codes_B"] == 2*code_stream_lines*128
        assert ledger["rank_B"] == 2*((claim*2+127)//128)*128
        assert ledger["rails_B"] == count//128*512 and ledger["native_rails_write_B"] == 512
        assert ledger["descriptor_B"] == 128 and ledger["new_raw_backing_B"] == count*256
        assert ledger["raw_input_B"] == (1 if start else 2)*count*256
        assert ledger["common_value_norm_input_B"] == count*256 and ledger["common_value_norm_write_B"] == 128
        if "persisted_row_zero_pegs_write_B" in ledger:
            assert ledger["persisted_row_zero_pegs_write_B"] == (0 if start else 128)
            assert ledger["row_zero_pegs_read_B"] == (128 if start else 0)
            assert ledger["reload_basis_width_anchor_B_if_not_resident"] == 41088
    outputs=[]
    for phase,(e,row,s) in enumerate(zip(receipt["endpoints"],rows,split)):
        m,n=e["pool"],e["n"]
        assert int(row["position"]) == PHASES[phase] and (row["m"],row["n"]) == (m,n)
        mask=np.zeros(m,dtype=bool);mask[cold[phase]]=True;mask[65024:]=True
        assert int(mask.sum()) == e["selected"]
        addr=cold[phase].astype("<u2").tobytes()
        assert digest(addr+bytes((-len(addr))%128)) == receipt["publisher_runs"][0]["ranks_sha256"][phase]
        dense_control=boundary["endpoints"][phase]["fallback"] if phase else e["double_bound_control"]
        if "sunk_index_B" in dense_control:
            assert dense_control["earlier_raw_K_B"]+dense_control["remaining_raw_K_B"] == n*256
            assert dense_control["earlier_raw_V_B"]+dense_control["remaining_raw_V_B"] == n*256
            assert dense_control["K_B"] == n*256+dense_control["sunk_index_B"]
            assert dense_control["V_B"] == n*256
        q,ki,K,delta,shift,out=original(row,e,mask,qwords[phase],k,v,dense_control,s)
        state=reader.raw_subset(q,k,np.flatnonzero(mask),m,n)
        frozen=records[:1]
        B,comp,prob,vh=observe(reader,q,basis,bits,frozen,phase,state["pivot_low"])
        assert B.tolist() == e["mass_cap"] and comp == e["components"]
        words=verify_codes(q,ki,K,delta,shift,basis,bits,frozen,phase,mask[:65024],digits,comp,prob,vh)
        assert comp["generated_query_digits"] == (len(prob)//2)*128*128
        assert receipt["randomness"]["field_multiplies_per_generated_digit"] == 11
        assert e["public_seed_result"] == dict(distinct_row_digits=words*128,seed_B_charged_in_each_descriptor=48,
                                               additional_tape_B=0)
        side={key:val for key,val in e["side"].items()}
        assert side["rank_B"]==len(records[0]["ranks"][phase]) and side["rails_B"]==len(records[0]["rails"])
        assert side["code_B"]==(words*20+127)//128*128 and side["bank_B"]==128*128*2+128+512
        assert side["descriptor_B"]==(1+3*phase)*128 and e["query_K_B"]==sum(side.values())+e["direct_K_B"]
        out.update(decoded_records_verified=words,coordinate_codes_verified=words*128,
                   generated_query_words=(len(prob)//2)*128*128,
                   generated_field_multiplies=(len(prob)//2)*128*128*11,
                   active_pages=len(prob)//2,
                   all_row_score_endpoints_verified=words*4,margin=e["split_joint_margin_B"])
        outputs.append(out)
        print(json.dumps({k:v for k,v in out.items() if k != "fp32_words_le_hex"}),flush=True)
    with a.out.open("x") as f:
        json.dump(outputs,f,indent=2);f.write("\n")


if __name__ == "__main__":
    main()
