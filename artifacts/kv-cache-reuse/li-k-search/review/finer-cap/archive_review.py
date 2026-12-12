"""Independent C8F1/C8D1 framing, causal writer, exact cells and signed support."""
from __future__ import annotations

from contextlib import ExitStack
from hashlib import sha256
from pathlib import Path
import sys
import zlib

import numpy as np

HERE = Path(__file__).resolve().parent
SEARCH = HERE.parents[1]
SUBJECT = SEARCH / "finer-cap"
PRIOR = HERE.parent / "append-fine"
CAPTURE = SEARCH / "decode-workload" / "capture"
CAP_SHA = "8b16d2e291fb81ec6e10e9b795b9ab45882dd073ce3962b88758b3e58aff5913"
SUBJECT_SHA = "e66d0ae177b8f313cbeaca1b3b973dad5a7f79fe19c48e69c84343ad95c68e20"
EVIDENCE_SHA = "7d8341e04cd15fddbbf88f1e33fc0d5b1f5199b5e7467b1d79853ea41afa8225"
sys.path.insert(0, str(HERE.parent / "aggregate-mass"))
sys.path.insert(0, str(HERE.parent / "decode-workload"))
from arithmetic import decode, digest, grid, scalar_norms
from sources import LAYERS, POSITIONS, arrays, file_hash, manifest, read, write

D = 128
ROW = 2*D
ENDPOINT = 4*D
RAW = ENDPOINT + D*D
MAX_PAYLOAD = RAW+D
MAX_COUNT = ((1 << 32)-1)//D
I64 = (1 << 63)-1


class Invalid(ValueError):
    pass


def expect(condition, why):
    if not condition:
        raise Invalid(why)


def aligned(n):
    return D*((n+D-1)//D)


def padded(raw):
    return raw + bytes(-len(raw) % D)


def field(n, width, signed=False):
    return int(n).to_bytes(width, "little", signed=signed)


def number(b, start, length, signed=False):
    return int.from_bytes(b[start:start+length], "little", signed=signed)


def decoded_words(words, exponent):
    values = decode(words, exponent)
    expect(int(np.max(np.abs(values))) < 2**53, "frozen original-word bound")
    return values


def make_block(words):
    """Eight bisections of each nonconstant column. The equality at the top keeps every bit set."""
    assert words.shape == (D,D) and words.dtype.str == "<u2"
    exponent = grid(words)
    points = decoded_words(words, exponent)
    lo,hi = points.min(0),points.max(0)
    span = hi-lo
    code = np.zeros((D,D), dtype=np.uint8)
    remain = points-lo
    for _ in range(8):
        doubled = 2*remain
        upper_half = (doubled >= span) & (span > 0)
        code = (code << 1) | upper_half
        remain = doubled-np.where(upper_half,span,0)
    # Widen the code before incrementing 255. Both endpoints are closed.
    c64 = code.astype("i8")
    offset = 256*(points-lo)
    assert np.all(c64*span <= offset) and np.all(offset <= (c64+1)*span)
    assert np.all((c64 == 255) | (span == 0) | (offset < (c64+1)*span))
    assert np.all(c64[:,span == 0] == 0)
    columns = np.arange(D)
    ej = np.stack((words[(points == lo).argmax(0), columns],
                   words[(points == hi).argmax(0), columns])).astype("<u2")
    return ej.tobytes()+code.tobytes(), exponent


def upper_scores(canonical, q, exponent, levels=256):
    """Best full-box corner minus floor of the nonnegative weighted distance to it."""
    ep = np.frombuffer(canonical, "<u2", count=2*D).reshape(2,D)
    grid(ep)
    lo,hi = decoded_words(ep, exponent)
    span = hi-lo
    assert np.all(span >= 0)
    c = np.frombuffer(canonical, np.uint8, offset=ENDPOINT).reshape(D,D)
    assert not np.any(c[:,span == 0])
    c = c.astype(np.int64)//(256//levels)
    table = []
    for h in q:
        weight = [abs(int(t))*int(s) for t,s in zip(h,span,strict=True)]
        # The best endpoint and the greatest possible deficit are both evaluated in Python.
        corner = sum(int(t)*int(b if t>=0 else a) for t,a,b in zip(h,lo,hi,strict=True))
        native = (levels-1)*sum(weight) <= I64 and -I64 <= corner <= I64
        factors = np.asarray(weight, dtype=np.int64 if native else object)
        dist = np.where(h>=0,levels-1-c,c) @ factors
        # Object subtraction at this last step also admits complete cancellation.
        result = corner-dist.astype(object)//levels
        expect(all(-2**63 <= t <= I64 for t in result), "final dot does not fit")
        table.append(result.astype("<i8"))
    return np.stack(table,axis=1)


def rearrange(canonical):
    codes = np.frombuffer(canonical, np.uint8, offset=ENDPOINT).reshape(D,D)
    return canonical[:ENDPOINT]+codes.tobytes(order="F")


def frame_wire(index, exponent, layout, codec, payload, checksum):
    size = D+aligned(len(payload))
    front = (b"C8F1"+bytes([1,layout,codec,8])+field(D,2)*2+field(index,4)+
             field(exponent,2,True)+bytes(2)+field(len(payload),4)+field(RAW,4)+field(size,4)+checksum)
    assert len(front) == 64
    return padded(front)+padded(payload)


def strict_inflate(data, wanted):
    inflator = zlib.decompressobj()
    try:
        result = inflator.decompress(data, wanted+1)
    except zlib.error as e:
        raise Invalid("invalid compressed stream") from e
    expect(len(result) == wanted and inflator.eof and not inflator.unused_data and not inflator.unconsumed_tail,
           "compressed input or output length")
    return result


def invert_frame(raw, ordinal):
    expect(len(raw) >= 2*D and len(raw)%D == 0, "frame extent")
    expect(raw[:5] == b"C8F1\x01" and raw[7:12] == bytes((8,D,0,D,0)), "frame schema")
    layout,codec = raw[5:7]
    exp = number(raw,16,2,True)
    expect(layout <= 1 and codec <= 1 and number(raw,12,4) == ordinal, "selector or ordinal")
    length = number(raw,20,4)
    expect(-133 <= exp <= 127 and not any(raw[18:20]) and not any(raw[64:D]), "grid or fill")
    expect(number(raw,24,4) == RAW and 0 < length <= MAX_PAYLOAD, "payload lengths")
    expect(len(raw) == number(raw,28,4) == D+aligned(length) and not any(raw[D+length:]), "frame padding")
    data = raw[D:D+length]
    data = strict_inflate(data,RAW) if codec else data
    expect(len(data) == RAW, "uncompressed size")
    canonical = rearrange(data) if layout else data
    expect(sha256(canonical).digest() == raw[32:64], "canonical digest")
    return canonical, exp, layout, codec, length


def candidates(raw, ordinal, exponent):
    trials = []
    for axis,data in enumerate((raw,rearrange(raw))):
        for fmt,payload in enumerate((data,zlib.compress(data,9))):
            candidate = frame_wire(ordinal,exponent,axis,fmt,payload,sha256(raw).digest())
            assert invert_frame(candidate,ordinal) == (raw,exponent,axis,fmt,len(payload))
            trials.append((candidate,{"layout":axis,"encoding":fmt,"payload_B":len(payload),
                "frame_B":len(candidate),"frame_sha256":digest(candidate)}))
    chosen = min(trials,key=lambda t:(len(t[0]),t[1]["layout"],t[1]["encoding"]))
    return chosen[0],chosen[1],[t[1] for t in trials]


def descriptor(count, exponent, extent):
    return padded(b"C8D1"+bytes((1,8))+field(D,2)*2+field(exponent,2,True)+field(count,4)+
                  field(extent,8)+field(aligned(count*8),8))


def root_fields(b):
    expect(len(b) == D and b[:10] == b"C8D1\x01\x08\x80\0\x80\0" and not any(b[32:]), "root fields")
    e,count,total,ds = number(b,10,2,True),number(b,12,4),number(b,16,8),number(b,24,8)
    expect(-133 <= e <= 127 and count <= MAX_COUNT, "root ranges")
    expect(ds == aligned(8*count) and total%D == 0 and 2*D*count <= total <= count*(D+aligned(MAX_PAYLOAD)),
           "root sizes")
    expect(count > 0 or (e == 0 and total == 0), "empty root")
    return count,e,total,ds


def exact_read(stream, offset, length):
    stream.seek(offset)
    data = stream.read(length)
    expect(len(data) == length, "short read")
    return data


def exact_write(stream, offset, data):
    stream.seek(offset)
    got = stream.write(data)
    expect(got == len(data), "short write")
    return got


def obtain(home, count):
    root = (home/f"root-{count:03}.bin").read_bytes()
    n,prefix,extent,directory_B = root_fields(root)
    expect(n == count, "unexpected count")
    ends = (home/f"ends-{count:03}.bin").read_bytes()
    expect(len(ends) == directory_B and not any(ends[8*count:]), "directory bytes")
    blocks, exponents, selected = [], [], []
    state, decoded = sha256(root+ends), sha256()
    start = 0
    with (home/"frames.bin").open("rb",buffering=0) as body:
        for i in range(n):
            end = number(ends,8*i,8)
            expect(start < end <= extent and end%D == 0 and end-start <= D+aligned(MAX_PAYLOAD), "pointer")
            frame = exact_read(body,start,end-start)
            raw,e,layout,codec,size = invert_frame(frame,i)
            blocks.append(raw)
            exponents.append(e)
            selected.append((layout,codec,size,end-start))
            state.update(frame)
            decoded.update(raw)
            start = end
    expect(start == extent and (min(exponents) if exponents else 0) == prefix, "end or prefix grid")
    charges = {"fine_descriptor_B":len(root),"fine_directory_B":len(ends),"fine_frames_B":extent}
    account = {"source_bytes":charges,"cold_fine_B":sum(charges.values()),"count":count,"prefix_grid":prefix,
        "stored_prefix_sha256":state.hexdigest(),"canonical_blocks_sha256":decoded.hexdigest(),
        "retained_decoded_block_payload_B":RAW*count,"decoded_canonical_output_B":RAW*count,
        "descriptor_plus_directory_while_decoding_B":len(root)+len(ends),
        "largest_frame_B":max((v[3] for v in selected),default=0),
        "literal_frames":sum(v[1]==0 for v in selected),"coordinate_major_frames":sum(v[0] for v in selected),
        "zlib_payload_input_B":sum(v[2] for v in selected if v[1])}
    return blocks,account


def construct(src, home):
    original_rows, ends, events = 0, [], []
    canonical,body_hash = sha256(),sha256()
    prefix = None
    with ExitStack() as opened:
        def port(name):
            return opened.enter_context((home/name).open("w+b",buffering=0))
        key,value,root,dirs,body,norms = map(port,("ingress_K","ingress_V","root","ends","frames.bin","norms.bin"))
        assert exact_write(root,0,descriptor(0,0,0)) == D
        for i in range(127):
            due = (i+1)*D+64
            for source,f in ((src["key_words"],key),(src["value_words"],value)):
                exact_write(f,original_rows*ROW,source[original_rows:due].tobytes())
                assert f.seek(0,2) == due*ROW
            original_rows = due
            original = exact_read(key,i*D*ROW,D*ROW)
            val = exact_read(value,i*D*ROW,D*ROW)
            w = np.frombuffer(original,"<u2").reshape(D,D)
            v = np.frombuffer(val,"<u2").reshape(D,D)
            raw,e = make_block(w)
            canonical.update(raw)
            packet = scalar_norms(v)[0].astype("<u2").tobytes()
            norm_B = exact_write(norms,i*ROW,packet)
            frame,winner,trials = candidates(raw,i,e)
            current = exact_read(root,0,D)
            old_count,old_prefix,start,old_dir_B = root_fields(current)
            assert old_count == i and old_prefix == (prefix if i else 0) and body.tell() == start
            written = exact_write(body,start,frame)
            end = start+written
            body_hash.update(frame)
            page,slot = divmod(i,16)
            prior = exact_read(dirs,page*D,D) if slot else b""
            line = bytearray(prior or bytes(D))
            assert not any(line[8*slot:]) and old_dir_B == (page+int(slot>0))*D
            line[8*slot:8*(slot+1)] = field(end,8)
            dir_B = exact_write(dirs,page*D,line)
            prefix = min(e,prefix) if i else e
            desc = descriptor(i+1,prefix,end)
            published = exact_write(root,0,desc)
            ends.append(end)
            dir_wire = padded(b"".join(field(p,8) for p in ends))
            assert exact_read(dirs,0,len(dir_wire)) == dir_wire
            assert exact_read(root,0,D) == desc
            events.append({"seal":i+1,"first_row":i*D,"block_grid":e,"prefix_grid":prefix,
                "start_B":start,"end_B":end,"directory_extent_B":len(dir_wire),
                "canonical_sha256":digest(raw),"candidates":trials,"selected":winner,
                "two_deflate_input_B":2*RAW,"four_inverse_output_B":4*RAW,
                "four_inverse_payload_input_B":sum(t["payload_B"] for t in trials),
                "raw_original_K_block_sha256":digest(original),"immutable_norm_sha256":digest(packet),
                "frame_stream_sha256":body_hash.hexdigest(),"descriptor_sha256":digest(desc),
                "directory_sha256":digest(dir_wire),
                "writer":{"original_sealed_K_B":len(original),"frame_write_B":written,
                    "descriptor_prior_read_B":len(current),"descriptor_write_B":published,
                    "directory_prior_line_read_B":len(prior),"directory_line_write_B":dir_B},
                "norm":{"original_V_read_for_sealed_norms_B":len(val),"immutable_norm_writes_B":norm_B}})
            if i+1 in (1,15,16,17,31,126,127):
                (home/f"root-{i+1:03}.bin").write_bytes(desc)
                (home/f"ends-{i+1:03}.bin").write_bytes(dir_wire)
    return events


def verify_writer(home, layer, source):
    tag = f"{layer:02}"
    subject = SUBJECT/"results"
    expected = read(subject/f"writer-{tag}.json")
    assert expected["initial_descriptor_B"] == D
    assert expected["capture_layer_sha256"] == file_hash(CAPTURE/f"layer-{tag}.npz")
    events = construct(source,home)
    assert events == expected["events"]
    saved = subject/f"layer-{tag}"
    copies = ["frames.bin","norms.bin",*(f"{label}-{n:03}.bin" for n in (31,127) for label in ("root","ends"))]
    for name in copies:
        assert (saved/name).read_bytes() == (home/name).read_bytes(), name
    checks = {}
    for count in (1,15,16,17,31,126,127):
        _,bill = obtain(home,count)  # older directory, fully extended immutable body
        assert bill["source_bytes"]["fine_frames_B"] == events[count-1]["end_B"]
        if str(count) in expected["queried_views"]:
            assert bill == expected["queried_views"][str(count)]
        checks[str(count)] = bill
    # Map four packed 2-bit values to a byte and match the old independent native block hash.
    earlier = read(PRIOR/f"streams-{tag}.json")
    long_blocks,_ = obtain(home,127)
    for raw,prior in zip(long_blocks,earlier["events"],strict=True):
        c4 = np.frombuffer(raw,dtype=np.uint8,offset=ENDPOINT).reshape(-1,4) >> 4
        planes = []
        for part in (c4 >> 2,c4 & 3):
            packed = part[:,0] | part[:,1]<<2 | part[:,2]<<4 | part[:,3]<<6
            planes.append(packed.tobytes())
        assert digest(raw[:ENDPOINT]+b"".join(planes)) == prior["raw_fine_sha256"]
    opts = [e["selected"] for e in events]
    return {"seals":len(events),"native_candidate_roundtrips":4*len(events),"historical_four_bit_blocks_matched":len(long_blocks),
        "native_cells_checked":D*D*len(events),"native_endpoint_words_checked":2*D*len(events),
        "chosen_coordinate_major":sum(o["layout"] for o in opts),
        "chosen_compressed":sum(o["encoding"] for o in opts),"saved_prefixes":checks,
        "first_and_last_seal_available_rows":[D+64,127*D+64],
        "result_files":{n:file_hash(home/n) for n in copies},
        "one_index_build_at_each_query_pool_B":{str(g):D+sum(sum(e["writer"].values()) for e in events[:g])
                                               for g in (31,127)}}
