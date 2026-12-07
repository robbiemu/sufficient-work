"""One exact key scan and a rolling weighted-RMS guard on nested value records."""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor, as_completed
import gzip
from hashlib import sha256
from importlib.util import module_from_spec, spec_from_file_location
import json
from pathlib import Path
import sys

import numpy as np

TILE = WIDTH = 128
HEADS = 6
GROUPS = 2
ROW = WIDTH * 2
ETA = .049
TOLERANCE = .05
OFFSETS = (0,1,7,15,23,31,39,47,55,63)

ci = None
rounded_residual = None


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def modules(repo, work):
    global ci, rounded_residual
    packet = repo / "artifacts/kv-cache-reuse/growing-layer13"
    spec = spec_from_file_location("published_growing_reader", packet/"replay.py")
    growing = module_from_spec(spec)
    spec.loader.exec_module(growing)
    growing.setup(work)
    sys.path.insert(0,str(packet))
    import kv_cert_intervals
    from replay_kv_decoder_certificates import rounded_residual as residual
    ci, rounded_residual = kv_cert_intervals, residual
    return growing


def decode(rows):
    return (rows.astype("<u4") << 16).view("<f4").astype(float)


def add(lo, hi, outward):
    return np.maximum(0.,outward(lo + hi))


def positive_dot(weights, rows, outward, endpoint):
    return ci.positive_sum_bounds(np.maximum(0.,outward(weights*rows)))[endpoint]


def blend_margin(lo, upper, lower_energy, radii, centers, spectral):
    zl = ci.positive_sum_bounds(lo)[0]
    zu = ci.positive_sum_bounds(upper)[1]
    ql = positive_dot(lo, lower_energy, ci.down, 0)
    bf = positive_dot(upper, radii, ci.up, 1)
    mean = lo.mean(axis=-1, keepdims=True)
    spread = np.maximum(np.abs(ci.down(lo-mean)), np.abs(ci.up(upper-mean)))
    error = ci.norm_bounds(spread.reshape(-1,TILE))[1].reshape(zl.shape)
    bc = ci.up(ci.up(zu*centers) + ci.up(error*spectral))
    return zl, zu, ql, bf, bc


def weight_interval(query, keys, shift):
    score_lo, score_hi = ci.scores(query,keys)
    lo, hi = ci.exp_bounds(ci.down(score_lo-shift),ci.up(score_hi-shift))
    if not np.all(np.isfinite(hi)):
        raise ArithmeticError("unrepresentable tail-shifted weights")
    return lo,hi


def rolling(query, reader, tail_k, tail, tape):
    """Use a single packed key pass, with at most one sealed tile live."""
    import check_mass_formats as fmt

    pages = tape.pool//TILE
    n = tape.pool+len(tail)
    shift = ci.scores(query,tail_k)[1].max(axis=1,keepdims=True)
    tail_lo, tail_hi = weight_interval(query,tail_k,shift)
    zl, zh = ci.positive_sum_bounds(tail_lo)[0],ci.positive_sum_bounds(tail_hi)[1]
    tail_norm_lower, tail_norm_upper = ci.norm_bounds(tail)
    ql = positive_dot(tail_lo, np.maximum(0.,ci.down(tail_norm_lower**2)),ci.down,0)
    z = tail_lo.sum(axis=1)
    num = tail_lo @ tail
    bound = np.zeros_like(z)
    mass_gap = ci.positive_sum_bounds(np.maximum(0.,ci.up(tail_hi-tail_lo)))[1]
    cap = float(tail_norm_upper.max())
    rounding_scale = ci.up(zh*cap)
    weight_error = ci.up(mass_gap*cap)
    chosen = np.zeros(pages,dtype=bool)
    value_read = len(tail)*ROW+tape.directory_bytes
    certificate_read = ((tape.metadata_payload_bytes+127)//128)*128

    # Stream newest to oldest after the exact local suffix. The final
    # normalized output uses the same nominal weights as the checks.
    for tile in reversed(range(pages)):
        lead,widths = reader.peek(tile)
        bits = reader.reveal(tile,lead,widths,fmt.packed.REGIONS)
        wl, wu = weight_interval(query,decode(bits),shift)
        center, mean_r, spectral, energy, error = tape.get_fields(tile)
        tile_lo, tile_hi, tile_q, full_error, coarse_error = blend_margin(wl,wu,energy,error,mean_r,spectral)
        zl = add(zl,tile_lo,ci.down)
        zh = add(zh,tile_hi,ci.up)
        ql = add(ql,tile_q,ci.down)
        prefix_scale = np.maximum(0.,ci.down(root_lower(zl)*root_lower(ql)))
        allowed = np.maximum(0.,ci.down(ci.down(ETA)*prefix_scale))
        candidate = ci.up(bound + coarse_error)
        has_refinement = tape.suffix_bytes(tile)>0
        coarse = has_refinement and bool(np.all(candidate<=allowed))
        chosen[tile] = coarse
        bound = candidate if coarse else ci.up(bound + full_error)
        values = tape.decode(tile,coarse)
        tile_z = wl.sum(axis=1)
        point = wl @ values
        value_cap = float(ci.norm_bounds(values)[1].max())
        if coarse:
            point += tile_z[:,None]*center
            value_cap = float(ci.up(value_cap+ci.norm_bounds(center[None])[1][0]))
        num += point
        z += tile_z
        value_read += tape.prefix_bytes(tile)
        if not coarse:
            value_read += tape.suffix_bytes(tile)
        lost_weight = ci.positive_sum_bounds(np.maximum(0.,ci.up(wu-wl)))[1]
        weight_error = ci.up(weight_error+ci.up(lost_weight*value_cap))
        rounding_scale = ci.up(rounding_scale+ci.up(tile_hi*value_cap))
        cap = max(cap,value_cap)

    if not np.all(np.isfinite(z)) or np.any(zl<=0) or np.any(ql<=0):
        raise ArithmeticError("unusable normalizer")
    scale = np.maximum(0., ci.down(root_lower(zl)*root_lower(ql)))
    if np.any(scale<=0.) or not np.all(np.isfinite(scale)):
        raise ArithmeticError("unusable weighted energy")
    output = num/z[:,None]
    denom_error = np.maximum(ci.up(z-zl),ci.up(zh-z))
    magnitude = ci.up(rounding_scale + ci.up(zh*ci.norm_bounds(output)[1]))
    # Includes each score-weighted dot, 128-row sum, correction product and
    # add, and the final mixed-sign numerator accumulation. The positive
    # magnitude bound permits cancellation, not an error-free dot.
    float_error = ci.up(ci.up(ci._slack(8*n+8*WIDTH+4096)*magnitude) + 2.**-620*max(1.,cap))
    emission = ci.up(rounded_residual(num,z,output) + ci.up(denom_error*ci.norm_bounds(output)[1]))
    total = ci.up(ci.up(bound+weight_error) + ci.up(float_error+emission))
    upper = ci.up(total/scale)
    key_read = ROW*len(tail)+reader.fixed+reader.prefix+reader.suffix+reader.raw
    return output, upper, chosen, key_read, value_read, certificate_read


def root_lower(x):
    return np.maximum(0.,ci.down(np.sqrt(x)))


class CompleteWire:
    """Reference 4.9% coded stream, round-tripped at the append writer."""

    def __init__(self, keys, tail, tape, key_dir, key_pages):
        self.keys, self.tail, self.tape = keys, tail, tape
        self.pool = tape.pool
        self.key_dir, self.key_pages = key_dir,key_pages
        self.value_dir = ((32+8*(len(key_pages)+1)+127)//128)*128
        self.split = False

    @property
    def current_value_dir(self):
        return self.tape.directory_bytes if self.split else self.value_dir

    def begin(self):
        self.kread,self.vread = self.key_dir,self.current_value_dir

    def traffic(self):
        return self.kread,self.vread

    def charge_retry_directories(self):
        self.kread += 2*self.key_dir
        self.vread += self.current_value_dir

    def key(self,i,j):
        self.kread += ROW*(j-i) if i>=self.pool else int(self.key_pages[i//TILE])
        return self.keys[i:j]

    def value(self,i,j):
        if i>=self.pool:
            self.vread += ROW*(j-i)
            return self.tail[i-self.pool:j-self.pool]
        tile = i//TILE
        self.vread += (self.tape.prefix_bytes(tile)+self.tape.suffix_bytes(tile) if self.split
                       else self.tape.base_record_bytes(tile))
        return self.tape.decode(tile,False)


def trial(repo, work, captures, manifest, layer, out, offsets):
    growing = modules(repo,work)
    from growing_wire import seal_ledger
    import check_mass_formats as fmt
    import coded_value_stream as stream
    from split_values import SplitValues
    filename = f"layer_{layer:02d}.npz"
    capture = captures / manifest["id"] / filename
    assert digest(capture) == manifest["layer_file_sha256"][filename]
    with np.load(capture,allow_pickle=False) as file:
        q,k,v,positions = (file[name] for name in ("q","k","v","query_positions"))
    assert positions.tolist()==manifest["query_positions"]
    assert np.array_equal(positions,np.arange(positions[0],positions[-1]+1))
    for name,data in (("q",q),("k",k),("v",v)):
        assert sha256(data.tobytes(order="C")).hexdigest() == manifest["operand_sha256_le_u16"][str(layer)][name]
    seals = (positions+1-64)//TILE*TILE
    reached = set(offsets)
    for ix in np.flatnonzero(seals[1:]!=seals[:-1])+1:
        reached.update((int(ix-1),int(ix)))
    rows, unmeasured = [], 0
    for group in range(GROUPS):
        raw_k, raw_v = k[:,group],v[:,group]
        ks,vs,qs = decode(raw_k),decode(raw_v),decode(q[:,group*HEADS:(group+1)*HEADS])
        norm2 = np.sum(vs*vs,axis=-1)
        keys = fmt.DeflateCache()
        tape = SplitValues(ETA,compress=True)
        pool = 0
        base_value_bytes = 0
        for offset,pos in enumerate(positions):
            n,end = int(pos)+1,int(seals[offset])
            phase = "cold" if offset==0 else "seal" if end!=pool else "warm"
            if offset not in reached:
                assert phase=="warm"
                unmeasured += 2*ROW
                continue
            base_write = {"append_raw_pair_write":2*ROW} if offset else {}
            rolling_write = base_write.copy()
            if end!=pool:
                key_before = len(keys.stream)
                split_before = tape.prefix_payload_bytes+tape.suffix_payload_bytes
                fields_before = tape.metadata_payload_bytes
                keys.append(raw_k[pool:end])
                tape.append(raw_v[pool:end])
                kval = fmt.DeflateReader(keys)
                key_dir = kval.fixed
                key_pages = np.diff(kval.entries.astype("u8")>>16)
                assert key_dir + int(key_pages.sum()) == kval.exact_bytes
                for tile in range(pool//TILE,end//TILE):
                    hi,widths = kval.peek(tile)
                    actual = kval.reveal(tile,hi,widths,fmt.packed.REGIONS)
                    assert np.array_equal(actual,raw_k[tile*TILE:(tile+1)*TILE])
                    del hi,widths,actual
                del kval
                next_base = sum(tape.base_record_bytes(tile) for tile in range(end//TILE))
                directory = ((32+8*(end//TILE+1)+127)//128)*128
                base_write.update(seal_ledger(pool,end,key_before,len(keys.stream),key_dir,
                                              base_value_bytes,next_base,directory,0,n))
                rolling_write.update(seal_ledger(pool,end,key_before,len(keys.stream),key_dir,
                    split_before,tape.prefix_payload_bytes+tape.suffix_payload_bytes,
                    tape.directory_bytes,((tape.metadata_payload_bytes+127)//128-fields_before//128)*128,n))
                if fields_before%128:
                    rolling_write["seal_certificate_boundary_read"] = 128
                base_value_bytes = next_base
                pool = end
            assert 64<=n-pool<=191
            query = qs[offset]
            dense_scores = query @ ks[:n].T / np.sqrt(WIDTH)
            dense_w = np.exp(dense_scores-dense_scores.max(1,keepdims=True))
            dense_w /= dense_w.sum(1,keepdims=True)
            dense = dense_w@vs[:n]
            rms = np.sqrt(dense_w@norm2[:n])
            tail = vs[pool:n]
            wire = CompleteWire(ks[:n],tail,tape,key_dir,key_pages)
            base_out,base_bound,base_retry,base_extra = stream.decision(query,wire,n,ETA)
            base_k, base_v = wire.traffic()
            base_bill = dict(base_write,key_read=base_k-base_extra[0],value_read=base_v-base_extra[1],
                             fallback_read=sum(base_extra))
            baseline = growing.receipt_output(base_out,base_bound,dense,rms)
            baseline.update(bytes=sum(base_bill.values()),bill=base_bill,retry=base_retry,mask=None)

            key_read = key_dir+int(key_pages.sum())+ROW*(n-pool)
            read = tape.directory_bytes+ROW*(n-pool)+sum(tape.prefix_bytes(i)+tape.suffix_bytes(i) for i in range(pool//TILE))
            metadata_read = ((tape.metadata_payload_bytes+127)//128)*128
            reason = None
            try:
                output,upper,mask,billed_keys,read,metadata_read = rolling(
                    query,fmt.DeflateReader(keys),ks[pool:n],tail,tape)
                assert billed_keys==key_read
                if not np.all(np.isfinite(upper) & (upper<=TOLERANCE)):
                    raise ArithmeticError("the output gate requires the complete stream")
            except (ArithmeticError,ValueError) as error:
                # Exception path conservatively charges the entire possible
                # preceding attempt, then the actual complete split stream.
                reason = str(error)
                mask = np.zeros(pool//TILE,dtype=bool)
                wire.split = True
                output,upper,_,_ = stream.decision(query,wire,n,ETA)
            rolling_bill = dict(rolling_write,key_read=key_read,value_read=read,certificate_read=metadata_read,
                                fallback_read=sum(wire.traffic()) if reason else 0)
            selected = growing.receipt_output(output,upper,dense,rms)
            selected.update(bytes=sum(rolling_bill.values()),bill=rolling_bill,
                            retry=reason is not None,reason=reason,coarse_tiles=int(mask.sum()),
                            coarse_mask_hex=np.packbits(mask,bitorder="little").tobytes().hex())
            rows.append(dict(group=group,offset=offset,phase=phase,rows=n,sealed=pool,
                             complete=baseline, rolling=selected))
    receipt=dict(source=dict(id=manifest["id"],workload=manifest["workload"],layer=layer,
                    capture_sha256=digest(capture),manifest_sha256=digest(captures/manifest["id"]/"manifest.json"),
                    replay_sha256=digest(Path(__file__)),value_code_source_sha256=digest(Path(__file__).with_name("split_values.py"))),
                 rows=rows, unmeasured_append_B=unmeasured, offsets=list(offsets))
    path = out / f'{manifest["id"]}-L{layer:02d}.json.gz'
    path.write_bytes(gzip.compress((json.dumps(receipt,separators=(",",":"),allow_nan=False)+"\n").encode(),mtime=0))
    return manifest["id"], layer, sum(r["rolling"]["bytes"]-r["complete"]["bytes"] for r in rows)


def main():
    parser = ArgumentParser(description=__doc__)
    for field in ("repo","captures","out"):
        parser.add_argument(field,type=Path)
    parser.add_argument("--case",action="append")
    parser.add_argument("--layers",type=int,nargs="+",default=tuple(range(28)))
    parser.add_argument("--offsets",type=int,nargs="+",default=OFFSETS)
    parser.add_argument("--full",action="store_true")
    parser.add_argument("--jobs",type=int,default=5)
    args=parser.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    work = args.out / "working"
    work.mkdir(exist_ok=True)
    modules(args.repo,work)
    manifests=[json.loads(p.read_text()) for p in sorted(args.captures.glob("*/manifest.json"))]
    manifests=[m for m in manifests if args.case is None or m["id"] in args.case]
    assert manifests and (args.case is None or len(manifests)==len(args.case))
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        pending = []
        for manifest in manifests:
            offsets = tuple(range(len(manifest["query_positions"]))) if args.full else args.offsets
            for layer in args.layers:
                pending.append(pool.submit(trial,args.repo,work,args.captures,manifest,layer,args.out,offsets))
        for result in as_completed(pending):
            print(*result.result(),flush=True)


if __name__=="__main__":
    main()
