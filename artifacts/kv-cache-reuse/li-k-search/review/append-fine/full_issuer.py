"""Read all five paid full-K representations and reissue selective original V per method and criterion."""
import argparse
from contextlib import ExitStack
from hashlib import sha256
from math import gcd
from pathlib import Path
import struct
import sys
import tempfile
import zlib

import numpy as np

import streams
import wire
from charges import FULL, KINDS, control_cold
from ports_check import Rows
from streams import LAYERS, POSITIONS, PREVIOUS, native_capture, read, write
sys.path.insert(0,str(PREVIOUS))
from backing import descriptor, directory, fetch, prior
from arithmetic import ExpFloors, cheap_dot, decode, grid, ids_digest, issued, scalar_norms
from reader import caps, pass_test, stats


def stage_archives(home, original, saved, layouts):
    ends = []
    with original.open("rb",buffering=0) as keys, (home/"full_frames").open("wb",buffering=0) as frames:
        for j,b in enumerate(saved["blocks"]):
            data = wire.exact_read(keys,32768*j,32768)
            assert wire.sha(data) == b["original_words_sha256"]
            frame = layouts.publish(data,b["winner"]["id"])
            assert wire.sha(frame) == b["winner"]["frame_sha256"]
            assert wire.exact_write(frames,frames.tell(),frame) == b["winner"]["frame_B"]
            ends.append(frames.tell())
            assert ends[-1] == b["end_byte"]
            if j+1 in (31,32,127,128):
                (home/f"full_root-{j+1}").write_bytes(descriptor(ends))
                (home/f"full_ends-{j+1}").write_bytes(directory(ends))


def paid_append(home,n,g,layouts):
    desc = (home/f"full_root-{g}").read_bytes()
    pointers = (home/f"full_ends-{g}").read_bytes()
    extent = wire.num(desc,16,8)
    with (home/"full_frames").open("rb",buffering=0) as body, (home/"query_K").open("rb",buffering=0) as k:
        all_frames = wire.exact_read(body,0,extent)
        tail = wire.exact_read(k,32768*g,256*(n-128*g))
    payload, report = fetch(desc,pointers,all_frames,tail,layouts)
    assert len(payload)==256*n
    return bytes(payload),report["sources"]


def native_inverse(wire_data, literal, n):
    if literal:
        assert len(wire_data)==256*n
        return wire_data
    raw, packed = struct.unpack_from("<QQ",wire_data)
    assert raw == n*256 and len(wire_data)==128+wire.aligned(packed)
    assert not any(wire_data[16:128]) and not any(wire_data[128+packed:])
    stream = zlib.decompressobj()
    original = stream.decompress(wire_data[128:128+packed],raw+1)
    assert len(original)==raw and stream.eof and not stream.unconsumed_tail and not stream.unused_data
    return original


def prepare_prefix(home,n,saved,layouts):
    size = n*256
    with (home/"query_K").open("rb",buffering=0) as src:
        original = wire.exact_read(src,0,size)
    z = zlib.compress(original,9)
    wrapped = wire.filled(struct.pack("<QQ",size,len(z)),128) + wire.filled(z,wire.aligned(len(z)))
    literal = len(wrapped) >= size
    native = original if literal else wrapped
    assert wire.sha(native)==saved["native_prefix"]["stored_sha256"]
    assert (home/"whole_native").write_bytes(native)==len(native)==saved["native_prefix"]["selected_B"]
    # Reopen the original source independently for the separate seven-transform method.
    with (home/"query_K").open("rb",buffering=0) as src:
        original = wire.exact_read(src,0,size)
    winner = saved["whole_prefix_seven"]["winner"]
    frame = layouts.publish(original,winner["id"])
    assert wire.sha(frame) == winner["frame_sha256"] and len(frame)==winner["frame_B"]
    assert (home/"whole_seven").write_bytes(frame)==len(frame)
    return literal


def get_keys(home,n,method,layouts,literal):
    if method=="raw_K":
        with (home/"query_K").open("rb",buffering=0) as k:
            raw = wire.exact_read(k,0,n*256)
        return raw, {"raw_K_B":len(raw)}
    if method in ("append_complete_blocks","append_frozen_pool"):
        g = n//128 if method=="append_complete_blocks" else (n-64)//128
        return paid_append(home,n,g,layouts)
    if method=="whole_prefix_native":
        data = (home/"whole_native").read_bytes()
        return native_inverse(data,literal,n), {"selected_K_native_B":len(data)}
    assert method=="whole_prefix_seven"
    data = (home/"whole_seven").read_bytes()
    restored, _ = layouts.open_frame(data)
    return restored, {"selected_K_frame_B":len(data)}


def issue_full(home,raw,query,kind):
    n = len(raw)//256
    pool = 128*((n-64)//128)
    kv = np.frombuffer(raw,"<u2").reshape(n,128)
    kg, qg = grid(kv), grid(query)
    dot = cheap_dot(decode(kv,kg),decode(query,qg).T)
    calc = ExpFloors(kg+qg)
    lo, hi = caps(calc,dot.max(axis=0),dot)
    vp = Rows(home/"query_V",n,"V",[])
    tail = np.arange(pool,n)
    heads = []
    try:
        tail_values = vp[tail]
        if kind==KINDS[1]:
            norm = (home/f"full_norm-{pool}").read_bytes()
            assert len(norm)==2*pool
            tail_codes = scalar_norms(tail_values)[0]
            codes = np.r_[np.frombuffer(norm,"<u2"),tail_codes]
            weights = [0 if int(c)==65535 else (128+int(c)%128) << (int(c)//128) for c in codes]
            unit = max(1,gcd(*weights))
            coeff = np.array([v//unit for v in weights],dtype="i8")
        else:
            coeff, norm, unit = np.zeros(n,dtype="i8"), b"", 1
        for h in (0,1):
            ranked = np.lexsort((np.arange(pool),-dot[:pool,h]))
            opened = stats(tail,lo[:,h],coeff)
            u = sum(map(int,hi[:pool,h]))
            weighted = sum(int(x)*int(y) for x,y in zip(hi[:pool,h],coeff[:pool],strict=True))
            count = 0
            while not pass_test(kind,opened,u,weighted):
                addr = int(ranked[count])
                count += 1
                upper = int(hi[addr,h])
                u -= upper
                weighted -= upper*int(coeff[addr])
                opened.add(lo[addr,h],coeff[addr])
            ordered = np.r_[ranked[:count],tail]
            words = issued(vp[ordered],lo[ordered,h])
            heads.append({"pool_retained":count,"order":ids_digest(ordered),"FP32_sha256":wire.sha(words.tobytes()),
                          "retained_floor":opened.a,"rounding_allowance":opened.err,"unopened_upper":u,
                          "retained_norm":opened.s*unit,"retained_norm2":opened.s2*unit**2,
                          "rounding_norm":opened.es*unit,"unopened_norm_upper":weighted*unit})
        return {"selected_original_V_B":vp.read_B,"norm_B":len(norm)}, ids_digest(sorted(vp.cache)), heads
    finally:
        vp.file.close()
        ExpFloors.factor.cache_clear()


def run(layer):
    native = native_capture(layer)
    bb = read(PREVIOUS/f"backing-{layer:02}.json")
    dd = read(PREVIOUS/f"decisions-{layer:02}.json")
    out = []
    with tempfile.TemporaryDirectory() as temp:
        home = Path(temp)
        enc = prior.Layouts(home)
        (home/"writer_K").write_bytes(native["key_words"].tobytes())
        stage_archives(home,home/"writer_K",bb,enc)
        for pool in (31*128,127*128):
            norms = scalar_norms(native["value_words"][:pool])[0].tobytes()
            (home/f"full_norm-{pool}").write_bytes(norms)
            assert wire.sha(norms)==bb["fine_snapshots"][pool//128-1]["norm_wire_sha256"]
        for j,pos in enumerate(POSITIONS):
            n=pos+1
            for label,field in (("K","key_words"),("V","value_words")):
                (home/f"query_{label}").write_bytes(native[field][:n].tobytes())
            literal = prepare_prefix(home,n,bb["calls"][j],enc)
            query = native["query_words"][j].copy()
            for kind in KINDS:
                target = dd["calls"][j]["controls"][kind]["full"]
                five = control_cold(bb,dd,j,kind)
                for mode in FULL:
                    raw,kbill = get_keys(home,n,mode,enc,literal)
                    assert wire.sha(raw)==bb["calls"][j]["whole_prefix_seven"]["original_words_sha256"]
                    vbill,paid,heads = issue_full(home,raw,query,kind)
                    assert paid==target["V_IDs"]
                    assert {**kbill,**vbill}==five[mode]
                    for got, hist in zip(heads,target["heads"],strict=True):
                        assert all(hist[k]==v for k,v in got.items()), (layer,pos,kind,mode)
                    out.append({"position":pos,"criterion":kind,"method":mode,"bill":five[mode],"paid_V":paid,
                                "paid_K_words":wire.sha(raw),"heads":heads})
            print(f"Full K, layer {layer}, position {pos}: five representations times two criteria", flush=True)
    return {"layer":layer,"capture":streams.CAP_DIGEST,"calls":out}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("layer",type=int,choices=LAYERS)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    write(a.output,run(a.layer))
