"""Independent audit of projected row cells on two specified endpoints. Run from the research root."""
import hashlib
import itertools
import json
import math
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np

packet, raw_dir, evidence, output = map(Path, sys.argv[1:])
sys.path.insert(0, str(packet))
import physical_rows as P

D, PAGE, LEAF, LINE = 128, 128, 16, 128
PILOT = Path("artifacts/kv-cache-reuse/rolling-pilots")
RECEIPT = json.loads(evidence.read_bytes())
hashval = lambda value: hashlib.sha256(value).hexdigest()


def words_to_int(words, shift):
    """Decode BF16 bits directly in integer arithmetic; each nonzero must fit the chosen scale."""
    palette = np.zeros(65536, np.int64)
    for w in np.flatnonzero(np.bincount(np.asarray(words).ravel(), minlength=65536)):
        w = int(w)
        exponent, mantissa = (w >> 7) & 255, w & 127
        assert exponent != 255
        mantissa = mantissa + (128 if exponent else 0)
        exponent = (exponent - 134 if exponent else -133) + shift
        if exponent < 0:
            quotient, remainder = divmod(mantissa, 1 << -exponent)
            assert not remainder
        else:
            quotient = mantissa << exponent
        assert quotient.bit_length() <= 63
        palette[w] = -quotient if w & 32768 else quotient
    return palette[words]


def line_set(start, end):
    return set(range(start // LINE, (end + LINE - 1) // LINE)) if end > start else set()


def abs_budget(a, b):
    """Bounds every partial sum using Python's unbounded integers."""
    return int(np.max(np.abs(a))) * max(sum(map(abs, map(int, row))) for row in b)


def min_cap_for_score(score_num, den):
    def safe(c):
        u,v = c.as_integer_ratio()
        if score_num == 0:
            return u >= 0
        if score_num > 0:
            return u >= 0 and (u*den)**2*D >= (score_num*v)**2
        return u >= 0 or (u*den)**2*D <= (score_num*v)**2
    cap = float(score_num / den / math.sqrt(D))
    while not safe(cap):
        cap = math.nextafter(cap, math.inf)
    while safe(math.nextafter(cap, -math.inf)):
        cap = math.nextafter(cap, -math.inf)
    return cap


def check_score_bound(cap, score, den):
    u,v = float(cap).as_integer_ratio()
    s = int(score)
    if s >= 0:
        assert u >= 0 and (u*den)**2*D >= (s*v)**2
    elif u < 0:
        assert (u*den)**2*D <= (s*v)**2


def check_optimal_ball(weights, radius, allowance, exponent):
    """Rational KKT for max sum W_i*t_i, 0<=t_i<=1 and sum t_i^2<=R^2."""
    weights = sorted((int(x) for x in weights if x), reverse=True)
    a, b = float(radius).as_integer_ratio()
    num, den = float(allowance).as_integer_ratio()
    num <<= exponent
    fixed, rest, k = 0, sum(w*w for w in weights), 0
    while k < len(weights) and weights[k]**2 * (a*a-k*b*b) > rest*b*b:
        fixed += weights[k]
        rest -= weights[k]**2
        k += 1
    if rest == 0:
        assert num >= fixed*den
    else:
        assert a*a >= k*b*b
        assert num >= fixed*den and ((num-fixed*den)*b)**2 >= rest*(a*a-k*b*b)*den**2
    return k


def unpack_codes(raw, widths):
    """Read consecutive little-endian bit fields one coordinate at a time."""
    n = len(raw)//(sum(widths)//8)
    words = np.frombuffer(raw, dtype="u1").reshape(n, -1)
    padded = np.pad(words.astype(np.int32), ((0,0),(0,1)))
    codes = np.zeros((n,D), np.int64)
    for i,(start,length) in enumerate(zip(itertools.accumulate([0]+list(widths)),widths)):
        byte, bit = divmod(int(start),8)
        if length:
            v = padded[:,byte] + 256*padded[:,byte+1]
            codes[:,i] = (v >> bit) & ((1 << length)-1)
    return codes


class Trace:
    def __init__(self, raw):
        self.raw = raw
        self.ids = set()
        self.reads = []

    def __len__(self):
        return len(self.raw)

    def __getitem__(self, ids):
        indices = np.arange(len(self.raw))[ids]
        self.reads.append(tuple(map(int, np.atleast_1d(indices))))
        self.ids.update(self.reads[-1])
        return self.raw[ids]


def verify_lattice(pub, reader, words, query_words):
    m = pub.m
    basis = np.frombuffer(pub.basis_B, "<i2").reshape(D,D).astype("i8")
    widths = list(map(int, np.frombuffer(pub.widths_B,"u1")))
    depths = np.array(widths)
    assert sum(widths) == 256 and max(widths) <= 7
    digits = 1 << depths
    codes = unpack_codes(pub.codes,widths)
    keys = words_to_int(words,23)
    q20 = words_to_int(query_words,20)
    coef = reader.coeff
    coeff_budget = abs_budget(basis.T,coef)
    assert coeff_budget < 2**53
    identity = q20 * 256
    residual = identity - np.einsum("ij,jk->ik",coef,basis,optimize=False)
    rails = np.stack([keys[:m].min(axis=0),keys[:m].max(axis=0)])
    assert np.array_equal(words_to_int(np.frombuffer(pub.global_grid(),"<u2").reshape(2,D),23),rails)
    remainder_budget = abs_budget(rails, residual)
    assert remainder_budget < 2**53
    remainder = np.max(np.multiply(residual[:,None,:],rails),axis=1).sum(axis=1)
    assert np.array_equal(reader.tiny, np.ldexp(remainder.astype(float),-51))
    budget = abs_budget(keys,basis)
    dot_budget = abs_budget(keys,q20)
    assert budget < 2**53 and dot_budget < 2**63
    scores = np.einsum("ij,kj->ik",q20,keys,optimize=False)
    true_pivots = scores.argmax(axis=1).tolist()
    den = 1 << 43
    orthant_counts, clipped_coords, exact_cells = [], 0, 0
    max_center_budget, max_row_accum, ambiguous_norm_rows = 0,0,0
    boundary_rows, checks, ball_head_checks = 0,0,0
    zero_counts = 0
    max_hiw = 0
    grid_shift = 24
    grid_unit = 1 << grid_shift
    tight_pages = np.zeros((len(coef),m//PAGE))
    for page_id in range(m//PAGE):
        st, en = page_id*PAGE, (page_id+1)*PAGE
        x = np.einsum("ij,kj->ik",keys[st:en],basis,optimize=False)
        chunk=bytes(pub.rails[514*page_id:514*(page_id+1)])
        lo,hi=np.frombuffer(chunk[:512],"<i2").astype("i8").reshape(2,D)
        radius=float(np.frombuffer(chunk[512:],"<f2")[0])
        unit=1 << 26
        assert np.array_equal(lo,x.min(0)//unit)
        assert np.array_equal(hi,-((-x.max(0))//unit))
        span=(hi-lo)*unit
        width=span//digits
        bucket=codes[st:en]
        with_nonzero=width != 0
        assert np.all(bucket[:,~with_nonzero] == 0)
        exact_cells+=int((~with_nonzero).sum())*PAGE
        assert np.array_equal(bucket[:,with_nonzero],np.minimum(digits[with_nonzero]-1,
             (x[:,with_nonzero]-lo[with_nonzero]*unit)//width[with_nonzero]))
        left=lo*unit+bucket*width
        delta=x-left
        assert (delta>=0).all() and (delta<=width).all()
        targeted=(delta==width)&with_nonzero
        boundary_rows+=int(targeted.sum())
        centered=2*delta-width
        t_num=np.abs(centered)
        width_bounded=np.maximum(width,1)
        assert int(t_num.max())*grid_unit+int(width.max()) < 2**63
        t_hi=(t_num*grid_unit+width_bounded-1)//width_bounded
        row_uppers=np.sum(t_hi*t_hi,axis=1)
        rn,rd=radius.as_integer_ratio()
        for i in range(PAGE):
            if int(row_uppers[i])*rd*rd > rn*rn*grid_unit**2:
                ambiguous_norm_rows+=1
                e=sum(Fraction(int(n),int(d))**2 for n,d in zip(t_num[i],width) if d)
                assert e <= Fraction(rn,rd)**2
        signed_budget=abs_budget(centered,coef)
        assert signed_budget < 2**63
        max_center_budget=max(max_center_budget,signed_budget)
        exact_error=np.einsum("ij,kj->ik",coef,centered,optimize=False).max(axis=1)
        compact_width=(hi-lo)*(1<<(max(widths)-depths))
        vs=compact_width*np.abs(coef)
        max_hiw=max(max_hiw,int(vs.max()))
        row_scale=1<<(26-max(widths))
        absolute_axis=np.maximum(np.abs(left),np.abs(left+width)).max(axis=0)//row_scale
        row_accum=2*max(sum(abs(int(c))*int(bound) for c,bound in zip(head,absolute_axis)) for head in coef)
        assert row_accum < 2**53
        max_row_accum=max(max_row_accum,row_accum)
        for h in range(len(coef)):
            u,v = reader.error[h,page_id].as_integer_ratio()
            assert int(exact_error[h])*v <= (u << (32+19+1))
            k0=check_optimal_ball(vs[h],radius,reader.error[h,page_id],19+6+max(widths)+1)
            clipped_coords+=k0
            zero_counts+=int(k0==0)
            ball_head_checks+=1
            txt_score=int(scores[h,st:en].max())
            tight_pages[h,page_id]=min_cap_for_score(txt_score,den)
            check_score_bound(reader.pages[h,page_id],txt_score,den)
        for block in range(st//LEAF,en//LEAF):
            cap=reader.block(block)[0]
            s=scores[:,block*LEAF:(block+1)*LEAF]
            for f,i in zip(cap.flat,s.flat):
                check_score_bound(f,i,den)
                checks+=1
    return dict(basis_dot_absolute_budget=budget, query_dot_absolute_budget=dot_budget,
                coefficient_dot_absolute_budget=coeff_budget,residual_dot_absolute_budget=remainder_budget,
                centered_cell_dot_absolute_budget=max_center_budget,max_integer_halfwidth_weight=max_hiw,
                row_endpoint_midpoint_absolute_budget=max_row_accum,
                interval_shared_upper_endpoints=boundary_rows,collapsed_row_coordinates=exact_cells,
                normalized_exact_fallback_rows=ambiguous_norm_rows,exact_box_ball_optima_checked=ball_head_checks,
                optimizers_saturating_no_coordinates=zero_counts,optimizers_saturated_coordinates_sum=clipped_coords,
                signed_score_comparisons=checks,pivots=true_pivots),tight_pages


def physical_oracle(pub, q, k, v, src, writer, split, directed, orig_q, expected):
    m,n=src["m"],src["n"]
    reader=P.Reader(pub,q)
    rawkeys,rawvalues=Trace(k),Trace(v)
    keys=P.wire.RawKeys(q,rawkeys,m)
    shift,pivotlo,winners=P.choose_pivot(keys,reader)
    pn=len(rawkeys.ids & set(range(m)))
    seed=P.ref.seed_for(tuple(src[i] for i in P.IDENTITY),0)
    levels,entries,heavy,out,path,marks,vals,_=P.wire.sample_adaptively(keys,reader,rawvalues,m,
                                                shift,pivotlo,seed,writer.vmax)
    fp32=out.astype("<f4")
    words=b"".join(bytes.fromhex(h) for h in directed["output_words_little_endian_hex"])
    assert fp32.tobytes()==words
    assert winners==directed["pivot"] and list(levels)==directed["stops"]
    assert fp32.size==512
    for h,j,hits,hot in path:
        item=directed["head_checks"][h][j]
        assert int(h)==item["head"] and int(j)==item["level"]
        assert hashval(hits.astype("<u4").tobytes())==item["hits_sha256"]
        assert hashval(hot.astype("<u4").tobytes())==item["heavy_ids_sha256"]
        assert item["passed"] == (j==levels[h])
    paid=np.asarray([i in rawkeys.ids for i in range(m)])
    assert paid.sum()==expected["proof"]["distinct_exact_pool_rows"]
    assert len(rawkeys.ids)==sum(map(len,rawkeys.reads))==int(paid.sum())+n-m
    assert len(rawvalues.ids)==sum(map(len,rawvalues.reads))==len(vals)+n-m
    assert set(vals)|set(range(m,n))==rawvalues.ids
    assert q.shape==(4,D)
    code_lines=set().union(*(line_set(LEAF*i*32, LEAF*(i+1)*32) for i in reader.fine))
    assert code_lines==reader.open_code_lines
    assert all(i in code_lines for i in range(len(pub.codes)//LINE))
    bank_lines=len(line_set(0,128*128*2+128+128*2*2))
    page_lines=len(line_set(0,len(pub.rails)))
    kbytes=LINE*(len(code_lines)+page_lines+bank_lines)+len(rawkeys.ids)*D*2
    vbytes=len(rawvalues.ids)*D*2
    assert kbytes==expected["bought_K_B"]["raw"]
    assert vbytes==expected["query_ledger_B"]["common_V"]==split["common_V_B"]
    assert expected["query_ledger_B"]["common_norm"]==split["common_norm_read_B"]==128
    split_k=sum(split[i] for i in ("base_B","checkpoint_directory_B","directory_B","fine_B","rank_B","third_B")) + split["tail"]*256
    assert split_k==split["paid_K_B"]==expected["bought_K_B"]["matched_split"]
    signed=P.ref.key_bill(paid,n-m,P.ref.signed_model(k[:m]))
    assert signed["signed_lines_B"]+LINE*(len(code_lines)+page_lines+bank_lines)==expected["bought_K_B"]["signed_addresses"]
    assert sum(signed[i] for i in ("directory_B","prefix_B","raw_B","mantissa_B","tail_B"))==signed["signed_lines_B"]
    assert pn==expected["proof"]["rows_used_in_pivot"]
    mathchecks,tight_pages=verify_lattice(pub,reader,k,orig_q)
    assert mathchecks["pivots"]==winners
    lo,_=P.prior.scores(q,P.prior.decode(k))
    blockcaps=np.concatenate([reader.block(i)[0] for i in range(m//LEAF)],axis=1)
    tape=P.ref.ClockForest(P.ref.dyadic_roots(m),seed).complete(m)
    assert np.array_equal(tape[marks>0],marks[marks>0])
    tight=P.coarse_grant_screen(reader,(tight_pages,),blockcaps,tape,levels,lo,P.prior.SignedPlan.encode(k[:m]),split)
    tight=json.loads(json.dumps(tight))
    assert tight==expected["hybrid_coarse_grant"], (tight["strict_K_split_slack"],expected["hybrid_coarse_grant"]["strict_K_split_slack"])
    return dict(offset=src["offset"], physically_addressed_k_rows=len(rawkeys.ids), physical_k_B=kbytes,
                physically_addressed_v_rows=len(rawvalues.ids), physical_v_B=vbytes,
                signed_backing_operand_details=signed, split_query_K_B=split_k,
                paid_pool_key_ids_sha256=hashval(np.flatnonzero(paid).astype("<u4").tobytes()),
                paid_pool_value_ids_sha256=hashval(np.asarray(vals,dtype="<u4").tobytes()),
                emitted_words_equal=fp32.size, head_level_checks=len(path), per_level_hashes_equal=2*len(path),
                tight_exact_page_maximum_grant_matches=True, math=mathchecks)


def stress():
    b=np.eye(D,dtype=np.int64)*512
    widths=np.full(D,2,dtype=np.int64)
    widths[:4]=[0,0,4,4]
    rows=np.zeros((256,D),np.float32)
    pattern=[(1,0),(-1,0),(0,1),(0,-1)]
    rows[:128,:2]=np.array(pattern*32)
    rows[128:,:2]=[-2.,4.]
    w=(rows.view(np.uint32)>>16).astype(np.uint16)
    q=np.zeros((4,D))
    q[:,:2]=[[1,-1],[-1,1],[-1,-1],[1,1]]
    qr=(q.astype("f4").view("u4")>>16).astype("u2")
    side=P.Records(b,widths)
    side.write(w[:128])
    original=bytes(side.codes),bytes(side.rails)
    side.write(w[128:])
    assert side.codes.startswith(original[0]) and side.rails.startswith(original[1])
    reader=P.Reader(side,q)
    res, _=verify_lattice(side,reader,w,qr)
    assert np.all(reader.error[:,0]<1.42) and np.all(reader.error[:,0]>=math.sqrt(2))
    assert np.all(reader.error[:,1]==0)
    # BF16 exponent far outside the checked 2^-23 lattice: writer must fail.
    tiny=w[:128].copy()
    tiny[0,0]=1
    try:
        P.Records(b,widths).write(tiny)
    except P.ReaderDomainError:
        pass
    else:
        raise AssertionError("native subnormal unexpectedly accepted")
    # A broad checked lattice still needs an absolute dot budget against INT64.
    # q=(2^50,0) and an exactly-collapsed k is in BF16. The current q28 conversion
    # must reject this native word before issuing an answer.
    x=q.copy()
    x[0,0]=2.**50
    with np.errstate(invalid="ignore"):
        try:
            P.Reader(side,x)
        except P.ReaderDomainError:
            pass
        else:
            raise AssertionError("unbounded native q unexpectedly accepted")
    return dict(first_page_rho=float(reader.page[0]["rho"]),projected_error=reader.error[:,0].tolist(),
                collapsed_page_error=reader.error[:,1].tolist(),normalized_ball_fixture=res,
                unsupported_Finite_BF16_subnormal_rejected=True,unsupported_large_query_rejected=True)


def main():
    import os
    assert __debug__
    assert (sys.version_info.major,sys.version_info.minor,sys.version_info.micro)==(3,12,10)
    assert np.__version__=="2.5.5"
    b,width=P.train(raw_dir,"external-ends",256)
    pub=P.Records(b,width)
    reports=[]
    cap=raw_dir/"pg19-65536"/"layer_17.npz"
    with np.load(cap,allow_pickle=False) as z:
        qraw=z["q"][[0,-1],:4].copy()
    hist=[]
    for it,(writer,q,k,v,src,native,split,directed,seals) in enumerate(P.prepared(cap)):
        for seal in seals[len(hist):]:
            added_end=seal["pool"]
            before=(bytes(pub.codes),bytes(pub.rails),pub.global_grid() if hist else b"")
            pub.write(k[pub.m:added_end])
            assert pub.rails.startswith(before[1]) and pub.codes.startswith(before[0])
            sizes=dict(code_payload_write_B=(len(pub.codes)-len(before[0])),
                   page_line_write_B=LINE*len(line_set(len(before[1]),len(pub.rails))),
                   page_payload_write_B=len(pub.rails)-len(before[1]),page_reread_B=LINE if len(before[1])%LINE else 0,
                   basis_width_write_B=0 if hist else D*D*2+D,
                   global_raw_rails_write_B=512*int(pub.global_grid()!=before[2]))
            assert all(pub.history[-1][k]==vv for k,vv in sizes.items())
            assert pub.history[-1]["input_raw_K_B"]==pub.history[-1]["new_rows"]*256
            hist.append(sizes)
        record=RECEIPT["ends"][it]
        reports.append(physical_oracle(pub,q,k,v,src,writer,split,directed,qraw[it],record))
        print("offset",src["offset"],"verified",reports[-1]["math"], flush=True)
    result=dict(physical_sha256=hashval(evidence.read_bytes()),queries=reports,append_audit=hist,fixture=stress())
    output.write_text(json.dumps(result,sort_keys=True,indent=2)+"\n")


if __name__=="__main__":
    main()

