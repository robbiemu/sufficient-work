#!/usr/bin/env python3
"""Physically addressed replay of the phase-aligned signed projection row cells."""
import argparse
import heapq
import math
from pathlib import Path

from polytope import (
    CAL, D, IDENTITY, B_SHIFT, COEF_SHIFT, K_SHIFT, Q_SHIFT, RAIL_SHIFT,
    align, choice_caps, coded_payment, metrics, prior, prepared, ref, score_upper, wire,
)
from row_cells import CONFIG, PHASES, allocated, fitted_basis, signed_cell_support, training_queries
import numpy as np

PAGE_TYPE = np.dtype([("lo","<i2",D),("hi","<i2",D),("rho","<f2")])
assert PAGE_TYPE.itemsize == 514
MAX_BITS = 7
RAIL_SCALE = K_SHIFT+B_SHIFT-RAIL_SHIFT
RAIL_UNIT = 1 << RAIL_SCALE
INT64_LIMIT = 1 << 63
FLOAT_INT_LIMIT = 1 << 53
I16 = np.iinfo(np.int16)


class ReaderDomainError(ValueError):
    """No projected record or cap can be issued for an unsupported input."""


def require_domain(condition, message):
    if not condition:
        raise ReaderDomainError(message)


def peak_abs(integer):
    # Convert before taking absolute values or computing any budget.
    return max(abs(int(integer.min())), abs(int(integer.max())))


def row_l1(integer):
    return max(sum(abs(int(value)) for value in row) for row in integer)


def checked_lattice(values, shift, operation, *, rounded=False):
    limit = math.ldexp(1., 63-shift)
    require_domain(-limit < values.min() and values.max() < limit,
                   f"{operation} exceeds the signed int64 lattice or is nonfinite")
    scaled = np.ldexp(values, shift)
    if rounded:
        scaled = np.rint(scaled)
        require_domain(-float(INT64_LIMIT) < scaled.min()
                       and scaled.max() < float(INT64_LIMIT),
                       f"{operation} rounds outside the signed int64 lattice")
    require_domain(np.all(scaled == np.trunc(scaled)),
                   f"{operation} is off its fixed dyadic lattice")
    return scaled.astype(np.int64)


def checked_basis(basis):
    require_domain(basis.shape == (D,D) and basis.dtype.kind in "iu"
                   and I16.min <= int(basis.min()) and int(basis.max()) <= I16.max,
                   "basis must have 128 by 128 signed int16 lattice entries")
    return basis.astype("<i2")


def project_keys(decoded, basis):
    keys = checked_lattice(decoded, K_SHIFT, "native key")
    budget = peak_abs(keys)*row_l1(basis)
    require_domain(budget < FLOAT_INT_LIMIT,
                   "publication projection exceeds the exact binary64 integer budget")
    # The absolute dot budget bounds each product, partial sum, and result.
    projected = keys.astype(np.float64) @ basis.T.astype(np.float64)
    return projected.astype(np.int64)


def packed_radius(x,left,right,shift):
    # With int16 rails, all terms here are less than 2**43 in magnitude:
    # doubling a rail costs one bit, and the rail lattice adds 26 bits.
    top = np.abs((2*x)-((left+right)<<shift))
    bot = (right-left)<<shift
    require_domain(np.all(top <= bot), "published cell does not contain its key")
    coord = np.where(bot != 0,prior.up(top.astype(np.float64)/np.maximum(bot,1)),0.)
    radius2 = prior.pos_sum(prior.up(coord*coord))[1]
    upper = prior.up(np.sqrt(radius2.reshape(-1,wire.PAGE).max(axis=1)))
    packed = prior.outward_half(upper,True)
    require_domain(np.all(packed >= upper), "published radius is inward")
    return packed


def interval(codes, lo, hi, widths, max_bits):
    # Ordered int16 rails and widths in [0,7] imply a span < 2**16,
    # codes < 2**widths, and intermediate terms < 2**23.
    offset = max_bits-widths
    span = hi.astype(np.int64)-lo
    left = (lo.astype(np.int64)<<max_bits) + ((codes*span)<<offset)
    return left, left + (span<<offset)


def directed_extent(x):
    require_domain(I16.min*RAIL_UNIT <= int(x.min()) and int(x.max()) <= I16.max*RAIL_UNIT,
                   "publication projection exceeds the signed int16 page rails")
    z = x.reshape(-1,wire.PAGE,D)
    lo,hi = z.min(axis=1)//RAIL_UNIT, -((-z.max(axis=1))//RAIL_UNIT)
    return lo.astype("<i2"),hi.astype("<i2")


class Records:
    def __init__(self,basis,widths):
        self.basis_B = checked_basis(basis).tobytes()
        require_domain(widths.shape == (D,) and widths.dtype.kind in "iu"
                       and 0 <= int(widths.min()) and int(widths.max()) <= MAX_BITS,
                       "each projection cell width must be an integer in [0,7]")
        widths = widths.astype(np.int64)
        total = int(widths.sum())
        require_domain(total > 0 and total % 8 == 0,
                       "projection cell widths must have a positive byte-aligned sum")
        self.widths_B = widths.astype("u1").tobytes()
        self.widths = widths
        self.per_row = total//8
        self.bit_coords = np.repeat(np.arange(D),widths)
        self.active = np.flatnonzero(widths)
        self.starts = np.concatenate([[0],np.cumsum(widths)])[:-1][self.active]
        self.bit_ordinals = np.arange(total) - np.repeat(self.starts,widths[self.active])
        self.depth = int(widths.max())
        self.native_lo = None
        self.native_hi = None
        self.rails = bytearray()
        self.codes = bytearray()
        self.history = []
        self.m = 0

    def write(self, raw):
        count = len(raw)
        require_domain(raw.shape == (count,D) and raw.dtype.kind == "u"
                       and raw.dtype.itemsize == 2 and count > 0 and count % wire.PAGE == 0,
                       "publication needs complete pages of native BF16 words")
        basis = np.frombuffer(self.basis_B,dtype="<i2").reshape(D,D)
        decoded = prior.decode(raw)
        x = project_keys(decoded,basis)
        lo,hi = directed_extent(x)
        repeated_lo = np.repeat(lo.astype(np.int64),wire.PAGE,axis=0)
        repeated_hi = np.repeat(hi.astype(np.int64),wire.PAGE,axis=0)
        # The scaled span is < 2**42 and the numerator is < 2**49.
        width = (repeated_hi-repeated_lo)*RAIL_UNIT
        divisions = 1<<self.widths
        code = np.minimum((x-repeated_lo*RAIL_UNIT)*divisions // np.maximum(width,1),divisions-1)
        require_domain(np.all(code >= 0) and np.all(code < divisions),
                       "published cell index is out of range")
        left,right = interval(code,repeated_lo,repeated_hi,self.widths,self.depth)
        rho = packed_radius(x,left,right,RAIL_SCALE-self.depth)
        page = np.zeros(count//wire.PAGE,dtype=PAGE_TYPE)
        page["lo"],page["hi"],page["rho"] = lo,hi,rho
        bits = ((code[:,self.bit_coords]>>self.bit_ordinals) & 1).astype(np.uint8)
        packed = np.packbits(bits,axis=1,bitorder="little")
        assert packed.shape == (count,self.per_row)
        old_r = len(self.rails)
        old_global_bytes = self.global_grid() if self.native_lo is not None else b""
        new_lo,new_hi = decoded.min(axis=0),decoded.max(axis=0)
        self.native_lo = new_lo if self.native_lo is None else np.minimum(new_lo,self.native_lo)
        self.native_hi = new_hi if self.native_hi is None else np.maximum(new_hi,self.native_hi)
        self.rails.extend(page.tobytes())
        self.codes.extend(packed.tobytes())
        old_m,self.m = self.m,self.m+count
        rail_lines = align(len(self.rails))-(old_r//wire.LINE)*wire.LINE
        code_lines = len(packed.tobytes())
        assert code_lines % wire.LINE == 0
        self.history.append(dict(
            pool=self.m, new_rows=count, input_raw_K_B=count*wire.ROW,
            code_payload_write_B=code_lines, page_payload_write_B=page.nbytes,
            page_line_write_B=rail_lines, page_reread_B=wire.LINE if old_r%wire.LINE else 0,
            basis_width_write_B=len(self.basis_B)+len(self.widths_B) if old_m == 0 else 0,
            global_raw_rails_write_B=len(self.global_grid()) if self.global_grid() != old_global_bytes else 0))
        assert self.m*self.per_row == len(self.codes)

    def global_grid(self):
        native = np.stack([self.native_lo,self.native_hi]).astype(np.float32)
        return (native.view(np.uint32)>>16).astype("<u2").tobytes()


class Reader:
    def __init__(self, records,q):
        require_domain(q.ndim == 2 and q.shape[1] == D and len(q) > 0
                       and q.dtype == np.float64,
                       "query must be a nonempty matrix of decoded binary64 head words")
        require_domain(records.m > 0, "reader needs at least one complete published page")
        self.records = records
        self.pool = records.m
        self.fine = {}
        self.open_code_lines = set()
        self.open_pages = set()
        # The bank, width directory and packed raw global rails are read whole
        # and retained in this call. In the page stream, all coarse records are
        # checked before the exact funded pivot.
        self.bank_B = align(len(records.basis_B)+len(records.widths_B)+len(records.global_grid()))
        basis = np.frombuffer(records.basis_B,dtype="<i2").astype(np.int64).reshape(D,D)
        self.widths = np.frombuffer(records.widths_B,dtype="u1").astype(np.int64)
        assert int(self.widths.sum()) == 8*records.per_row
        q_fix = checked_lattice(q,Q_SHIFT,"query")
        q32 = q.astype(np.float32)
        require_domain(np.array_equal(q,q32) and not np.any(q32.view(np.uint32)&0xffff),
                       "query must contain decoded native BF16 words")
        decoded_basis = np.ldexp(basis.astype(np.float64),-B_SHIFT)
        try:
            proposal = np.linalg.solve(decoded_basis.T,q.T).T
        except np.linalg.LinAlgError as exc:
            raise ReaderDomainError("query coefficient solve failed") from exc
        self.coeff = checked_lattice(proposal,COEF_SHIFT,"query coefficient",rounded=True)
        reconstruction = peak_abs(self.coeff)*row_l1(basis.T)
        require_domain(reconstruction < INT64_LIMIT,
                       "query coefficient reconstruction exceeds the signed int64 dot budget")
        reconstructed = self.coeff @ basis
        require_domain(peak_abs(q_fix)+peak_abs(reconstructed) < INT64_LIMIT,
                       "query remainder subtraction exceeds the signed int64 budget")
        error = q_fix-reconstructed
        raw_rails = checked_lattice(
            prior.decode(np.frombuffer(records.global_grid(),dtype="<u2").reshape(2,D)),
            K_SHIFT,"native coordinate rails")
        native_lo,native_hi = raw_rails
        require_domain(row_l1(error)*peak_abs(raw_rails) < FLOAT_INT_LIMIT,
                       "signed native remainder bound exceeds the exact binary64 integer budget")
        num = choice_caps(native_lo[None],native_hi[None],error)[:,0]
        self.tiny = np.ldexp(num.astype(np.float64),-(Q_SHIFT+K_SHIFT))
        self.page = np.frombuffer(bytes(records.rails),dtype=PAGE_TYPE)
        self.page_B = align(len(records.rails))
        lo,hi,radius = self.page["lo"],self.page["hi"],self.page["rho"]
        require_domain(np.all(lo <= hi) and np.all(np.isfinite(radius)) and np.all(radius >= 0),
                       "page ranges and normalized radii must be finite and ordered")
        page_budget = row_l1(self.coeff)*max(peak_abs(lo),peak_abs(hi))
        require_domain(page_budget < FLOAT_INT_LIMIT,
                       "signed page cap exceeds the exact binary64 integer budget")
        # Every potential cell endpoint is inside its page rails scaled by
        # 2**depth. Two endpoints bound the midpoint numerator and their
        # difference bounds each term in the joint ball support calculation.
        require_domain((page_budget << (records.depth+1)) < FLOAT_INT_LIMIT,
                       "signed row midpoint or support exceeds the exact binary64 integer budget")
        page_num = choice_caps(lo,hi,self.coeff)
        self.pages = score_upper(prior.up(np.ldexp(page_num.astype(np.float64),
                                                  -(RAIL_SHIFT+COEF_SHIFT)) + self.tiny[:,None]))
        self.error = signed_cell_support(self.coeff,radius,lo,hi,self.widths,records.depth)

    def block(self,index):
        require_domain(0 <= index < self.pool//wire.LEAF, "row block address is out of range")
        if index in self.fine:
            return self.fine[index]
        r = self.records
        n = wire.LEAF * r.per_row
        start = n*index
        end = start+n
        self.open_code_lines.update(range(start // wire.LINE,(end-1)//wire.LINE+1))
        page_index = index//(wire.PAGE//wire.LEAF)
        self.open_pages.add(page_index)
        record = memoryview(r.codes)[start:end]
        bits = np.unpackbits(np.frombuffer(record,dtype="u1").reshape(wire.LEAF,r.per_row),
                             axis=1,bitorder="little")
        available = np.add.reduceat(bits.astype(np.int32)<<r.bit_ordinals,r.starts,axis=1)
        codes = np.zeros((wire.LEAF,D),dtype=np.int64)
        codes[:,r.active] = available
        page = self.page[page_index]
        left,right = interval(codes,page["lo"],page["hi"],self.widths,r.depth)
        n_upper = (np.maximum(self.coeff,0) @ right.T) + (np.minimum(self.coeff,0) @ left.T)
        mid_num = self.coeff @ (left+right).T
        exp = -(COEF_SHIFT+RAIL_SHIFT+r.depth)
        cell = prior.up(np.ldexp(n_upper.astype(np.float64),exp)+self.tiny[:,None])
        mixed = np.ldexp(mid_num.astype(np.float64),exp-1)
        plus = prior.up(prior.up(mixed+self.error[:,page_index,None])+self.tiny[:,None])
        logits = score_upper(np.minimum(cell,plus))
        upper = np.minimum(self.pages[:,page_index,None],logits)
        result = upper,tuple(int(j) for j in wire.BITS)
        self.fine[index] = result
        return result


def choose_pivot(keys,bounds):
    winner = []
    for head in range(len(keys.q)):
        queue = [(-float(cap),0,j) for j,cap in enumerate(bounds.pages[head])]
        heapq.heapify(queue)
        while queue and -queue[0][0] >= keys.best[head]:
            _,tier,j = heapq.heappop(queue)
            if tier == 0:
                blocks = wire.PAGE//wire.LEAF
                for b in range(j*blocks,(j+1)*blocks):
                    local,_ = bounds.block(b)
                    for i,cap in enumerate(local[head]):
                        if cap >= keys.best[head]:
                            heapq.heappush(queue,(-float(cap),1,b*wire.LEAF+i))
            else:
                keys.fetch(np.array([j],dtype=np.int64))
        selected = np.flatnonzero(keys.paid & (keys.hi[head] >= keys.best[head]))
        assert len(selected)
        if len(selected) > 1:
            keys.tie_rows += len(selected)
            original = prior.decode(keys.words[selected])
            dots = np.concatenate([b[0] for _,b in prior.exact_dots(keys.q[head:head+1],original)])
            selected = selected[[np.argmax(dots)]]
        winner.append(int(selected[0]))
    h = np.arange(len(keys.q))
    return keys.nominal[h,winner],keys.lo[h,winner],winner


def audit_exact_word_caps(decoded,q,cap,n):
    assert cap.shape == (len(q), n) and 0 < n <= len(decoded)
    denominator = 1 << 266
    count = 0
    maxima = [None]*len(q)
    winners = [None]*len(q)
    for start, dots in prior.exact_dots(q,decoded):
        for h, row in enumerate(dots):
            j = int(row.argmax())
            if maxima[h] is None or row[j] > maxima[h]:
                maxima[h],winners[h] = row[j],start+j
            for d, upper_float in zip(row,cap[h,start:min(n,start+len(row))]):
                u,v = float(upper_float).as_integer_ratio()
                if d > 0:
                    assert u >= 0
                    assert D*u*u*denominator*denominator >= d*d*v*v
                elif u < 0:
                    assert D*u*u*denominator*denominator <= d*d*v*v
                count += 1
    return count,winners


def coarse_grant_screen(sidecar,live,row_hi,tape,levels,lo,signed,split):
    """Offline terminal grant. Current-q whole-page bound acquisition is extra."""
    m = len(tape)
    block_min = tape.reshape(-1,wire.LEAF).min(axis=1)
    raw_caps = np.repeat(live[0],wire.PAGE,axis=1)
    grants_B = align(8*len(levels)*len(live[0][0]))
    fixed_B = sidecar.bank_B+sidecar.page_B+grants_B
    suffix_B = (lo.shape[1]-m)*wire.ROW
    limit = split["paid_K_B"]
    results = {}

    def once(slack):
        if slack in results:
            return results[slack]
        pages = live[0] if slack == 0. else prior.up(live[0]+slack)
        page_w = wire.upper_weights(pages,lo.max(axis=1))
        reached = np.any(prior.up(np.repeat(page_w,wire.PAGE//wire.LEAF,axis=1)/block_min) >=
                         wire.GRID[levels,None],axis=0)
        pivot_pages = np.any(pages >= lo.max(axis=1,keepdims=True),axis=0)
        reached |= np.repeat(pivot_pages,wire.PAGE//wire.LEAF)
        regional = raw_caps if slack == 0. else prior.up(raw_caps+slack)
        actual = np.minimum(regional,row_hi)
        upper = wire.upper_weights(actual,lo.max(axis=1))
        proposes = np.any(prior.up(upper/tape) >= wire.GRID[levels,None],axis=0)
        pivots = np.any(actual >= lo.max(axis=1,keepdims=True),axis=0)
        opens = proposes|pivots
        stride = sidecar.records.per_row*wire.LEAF
        assert stride%wire.LINE == 0
        code_B = stride*int(np.sum(reached))
        raw = fixed_B+code_B+suffix_B+wire.ROW*int(opens.sum())
        priced_signed = fixed_B+code_B+coded_payment(signed,opens,lo.shape[1]-m)
        results[slack] = dict(
            slack=slack,raw_K_B=raw,signed_address_K_B=priced_signed,
            funded_pivot_rows=int(pivots.sum()),bought_pool_rows=int(opens.sum()),
            code_blocks=int(reached.sum()),raw_budget_left_B=limit-raw,
            signed_budget_left_B=limit-priced_signed)
        return results[slack]

    points=[0.,.25,.5,1.,2.,3.,4.,6.,8.,12.,20.]
    for slack in points:
        once(slack)
    brackets = {}
    for field in ("raw_K_B","signed_address_K_B"):
        acceptable=[d for d in points if once(d)[field] < limit]
        if len(acceptable) == len(points):
            brackets[field]="still wins at 20 logits"
        elif not acceptable:
            brackets[field]="loses even at no slack"
        else:
            low=max(acceptable)
            high=min(d for d in points if d > low and once(d)[field] >= limit)
            while high-low > 1/1024:
                v=(low+high)/2
                if once(v)[field] < limit:
                    low=v
                else:
                    high=v
            brackets[field]=(low,high)
    return dict(hypothesis="free acquisition of exact current-query page maxima, known stops on matched tape",
                page_lookup_B=grants_B,results=[results[d] for d in sorted(results)],strict_K_split_slack=brackets)


def answer(pub, writer,q,k,v,src,native,split,directed):
    m,n = src["m"],src["n"]
    assert m == pub.m
    sidecar = Reader(pub,q)
    args = wire.RawKeys(q,k,m)
    shift,lower,winners = choose_pivot(args,sidecar)
    pivot_rows,pivot_blocks = int(args.paid[:m].sum()),len(sidecar.fine)
    seed = ref.seed_for(tuple(src[f] for f in IDENTITY),0)
    levels,entries,heavy,out,path,marks,vals,work = wire.sample_adaptively(
        args,sidecar,v,m,shift,lower,seed,writer.vmax)
    transcript = prior.transcript(entries,heavy)
    got = prior.sha(out.astype("<f4").tobytes())
    assert got == directed["output_sha256"]
    assert transcript == directed["transcript"] == split["transcript"]
    assert levels.tolist() == directed["stops"]

    decoded = prior.decode(k)
    actual = q @ decoded.T / np.sqrt(D)
    assert winners == actual.argmax(axis=1).tolist()
    assert np.array_equal(shift,actual.max(axis=1))
    tape = ref.ClockForest(ref.dyadic_roots(m),seed).complete(m)
    assert np.array_equal(marks[marks>0],tape[marks>0])
    assert prior.sha(tape.astype("<f8").tobytes()) == src["replicas"][0]["shared_mark_sha256"]
    true_weight = np.exp(actual - shift[:,None])
    true_entry = np.searchsorted(-wire.GRID,-(true_weight[:,:m]/tape),side="left")
    for h,l,ids,hot in path:
        expect = true_entry[h] <= l
        assert np.array_equal(ids,np.flatnonzero(expect))
        assert np.array_equal(hot,np.flatnonzero(expect & (true_weight[h,:m] >= wire.GRID[l])))

    # Dense-address observer after serving. Assert each actually bought
    # summary covers its possible row and independently reconstruct the
    # terminal proposal/paid masks using the cost-free complete tape.
    assess_reader = Reader(pub,q)
    blocks = [assess_reader.block(b)[0] for b in range(m//wire.LEAF)]
    row_hi = np.transpose(np.stack(blocks),(1,0,2)).reshape(len(q),m)
    lo,hi = prior.scores(q,decoded)
    live = wire.live_caps(writer,hi[:,:m])
    assert np.all(sidecar.pages >= live[0] - 6e-9)
    assert np.all(row_hi >= hi[:,:m] - 6e-9)
    exact_caps_checked,integer_winners = audit_exact_word_caps(decoded,q,row_hi,m)
    assert integer_winners == winners
    masks = np.frombuffer(bytes(writer.buckets),dtype=wire.RECORD)["members"]
    member = ((masks[:,None] & wire.BITS) != 0).reshape(-1,2,wire.LEAF)
    regional = np.where(member[None],row_hi.reshape(len(q),-1,1,wire.LEAF),-np.inf).max(-1).reshape(len(q),-1)
    key_plan = prior.SignedPlan.encode(k[:m])
    terminal = metrics((sidecar.pages,regional),live,tape,levels,lo,member,key_plan,split,
                       (PAGE_TYPE.itemsize,0,pub.per_row*wire.LEAF),sidecar.bank_B,row_hi,False)
    paid_idx = args.paid[:m]
    assert terminal["pivot_rows"] == pivot_rows
    assert terminal["reached_blocks"] == len(sidecar.fine)
    assert terminal["proposed_rows"] == int(np.count_nonzero(marks))
    assert terminal["bought_mask_sha256"] == prior.sha(paid_idx.tobytes())
    code_B = len(sidecar.open_code_lines)*wire.LINE
    assert terminal["sidecar_B"]["row_codes"] == code_B
    metadata = sidecar.page_B + sidecar.bank_B + code_B
    tie = args.tie_rows*wire.ROW
    raw_operand = (int(paid_idx.sum())+n-m)*wire.ROW
    signed = coded_payment(key_plan,paid_idx,n-m)
    return dict(offset=src["offset"], pool=m, suffix=n-m,
                bought_K_B=dict(raw=metadata+raw_operand+tie,signed_addresses=metadata+signed+tie,
                                matched_split=split["paid_K_B"],matched_signed=split["signed_K_B"]),
                query_ledger_B=dict(codes=code_B,pages=sidecar.page_B,basis_width_global=sidecar.bank_B,
                                    raw_exact_operand=raw_operand,signed_address_exact_operand=signed,ties=tie,
                                    common_V=(len(vals)+n-m)*wire.ROW,common_norm=wire.LINE),
                proof=dict(winners=winners,earned_stops=levels.tolist(),transcript=transcript,
                           fp32_word_sha256=got,checked_head_levels=len(path),marked_union=int(np.count_nonzero(marks)),
                           distinct_exact_pool_rows=int(paid_idx.sum()),rows_used_in_pivot=pivot_rows,
                           pivot_blocks=pivot_blocks,coarse_records=len(sidecar.pages[0]),
                           open_code_pages=len(sidecar.open_pages),open_code_blocks=len(sidecar.fine),
                           open_code_records=wire.LEAF*len(sidecar.fine),exact_integer_score_checks=exact_caps_checked),
                construction=pub.history.copy(), dimensions=D, row_code_bits=pub.per_row*8,
                page_and_code_retained_B=align(len(pub.rails)) + align(len(pub.codes)),
                basis_width_global_retained_B=sidecar.bank_B, raw_key_backing_retained_B=m*wire.ROW,
                page_payload_sha256=prior.sha(pub.rails),code_payload_sha256=prior.sha(pub.codes),
                hybrid_coarse_grant=coarse_grant_screen(sidecar,live,row_hi,tape,levels,lo,key_plan,split))


def train(root,method,bits):
    require_domain(0 < bits <= MAX_BITS*D and bits % 8 == 0,
                   "training needs a positive byte-aligned cell bit budget")
    basis = checked_basis(fitted_basis(root,method))
    fit = np.ldexp(basis.astype(np.float64),-B_SHIFT)
    phases = PHASES[method.rsplit("-",1)[-1]]
    train_q = training_queries(root,CAL,phases)
    scale = np.quantile(np.abs(np.linalg.solve(fit.T,train_q.T)),.85,axis=1)
    # The bit allocation uses only independent native keys and queries, too.
    with np.load(root/"ruler-65536"/"layer_17.npz",allow_pickle=False) as f:
        first = int(f["query_positions"][0])//wire.PAGE*wire.PAGE
        word = f["k"][:first,0]
    z = project_keys(prior.decode(word),basis)
    lo,hi = directed_extent(z)
    widths = allocated((hi.astype(np.int64)-lo).mean(axis=0),scale,bits)
    return basis,widths


def main():
    if not __debug__:
        raise SystemExit("The receipt replay requires assertions enabled")
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("--basis",default="external-ends")
    p.add_argument("--bits",default=256,type=int)
    a=p.parse_args()
    basis,widths=train(a.root,a.basis,a.bits)
    pub=Records(basis,widths)
    result=dict(capture_pin=prior.TEST_SHA,sources={f:prior.digest(Path(__file__).with_name(f))
                for f in ("polytope.py","row_cells.py","physical_rows.py")},
                config=prior.digest(CONFIG), calibration={name:prior.digest(a.root/name/"layer_17.npz") for name in CAL},
                basis=a.basis,known_phases=PHASES[a.basis.rsplit("-",1)[-1]],
                basis_sha256=prior.sha(pub.basis_B), packed_widths=widths.tolist(),ends=[])
    capture=a.root/"pg19-65536"/"layer_17.npz"
    for writer,q,k,v,src,native,split,directed,seals in prepared(capture):
        for seal in seals[len(pub.history):]:
            pub.write(k[pub.m:seal["pool"]])
        record=answer(pub,writer,q,k,v,src,native,split,directed)
        result["ends"].append(record)
        print(record["offset"],record["bought_K_B"],record["proof"],flush=True)
    prior.save_json(a.out,result)


if __name__ == "__main__":
    try:
        main()
    except ReaderDomainError as exc:
        raise SystemExit(f"ReaderDomainError: {exc}") from exc
