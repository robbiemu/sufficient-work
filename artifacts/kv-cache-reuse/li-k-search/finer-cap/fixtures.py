"""Synthetic precision, immutable wire, first-gate and causal seal-boundary fixtures."""
import argparse
from pathlib import Path
import tempfile
import zlib

import numpy as np

from archive8 import (DIM, ENDPOINTS, RAW, CellBlock, Writer, choose, frame_bytes,
                      parse_root, read_view, restore_frame, root_bytes, seal8)
from reader8 import cold8, supports
from run_native import audit_append, support_audit
from upstream8 import (END, FRAME, KINDS, LEAF, LINE, ROW, FormatError, aligned, digest,
                       gate, p, save, screen)


def bf(a):
    data = np.asarray(a,dtype="<f4").view("<u4")
    assert not np.any(data & 65535)
    return (data >> 16).astype("<u2")


def changed(frame, index, value):
    fields = list(FRAME.unpack_from(frame))
    fields[index] = value
    return FRAME.pack(*fields)+frame[FRAME.size:]


def standard_fixture():
    numbers = np.zeros((LEAF,DIM),dtype=np.int64)
    numbers[:,1] = np.resize([0,1,2,3,4],LEAF)
    numbers[:,2] = np.resize([2,1,0,-1,-2],LEAF)
    numbers[:,3] = 3
    words = bf(numbers)
    words[0,0] = 0x8000
    block, grid = seal8(words)
    keys = p.integers(words,grid)
    q = np.zeros((2,DIM),dtype=np.int64)
    q[0,1:4],q[1,1:4] = [3,-2,1],[-3,2,-1]
    qwords = bf(q)
    codes = np.frombuffer(block.codes,dtype=np.uint8).reshape(LEAF,DIM)
    assert codes[:5,1].tolist() == [0,64,128,192,255]
    assert codes[:5,2].tolist() == [255,192,128,64,0]
    assert not codes[:,[0,3]].any()
    ep = np.frombuffer(block.endpoints,dtype="<u2").reshape(2,DIM)
    assert ep[:,0].tolist() == [0x8000,0x8000]
    mx,mn = keys.max(axis=0),keys.min(axis=0)
    hi,promoted = supports(block,q,grid)
    assert not promoted
    for i in range(LEAF):
        for h in range(2):
            s = sum(256*int(mn[d])*int(q[h,d])+int(q[h,d])*int(mx[d]-mn[d])*
                    (int(codes[i,d])+int(q[h,d]>0)) for d in range(DIM))
            assert int(hi[i,h]) == -(-s//256) and hi[i,h] >= keys[i] @ q[h]
    return words, block, grid, qwords, {"first_five_codes_increasing":codes[:5,1].tolist(),
        "first_five_codes_decreasing":codes[:5,2].tolist(),"signed_zero_endpoint_words":ep[:,0].tolist(),
        "true_dots_first_five":(keys[:5] @ q.T).tolist(),"support_first_five":hi[:5].tolist()}


def precision():
    raw = np.zeros((LEAF,DIM),dtype=np.float32)
    raw[1:,0],raw[0,1] = 2**30,1
    block,g = seal8(bf(raw))
    assert g == 0
    queries = np.zeros((2,DIM),dtype=np.int64)
    queries[:,0] = [2**29,-2**29]
    hi,promoted = supports(block,queries,g)
    assert promoted and hi[1:].min() >= -(1<<59) and hi[1:,0].max() == 1<<59
    for row in (0,1):
        for h in (0,1):
            c = block.codes[row*DIM]
            num = (c + int(queries[h,0] > 0))*int(queries[h,0])*(1<<30)
            assert hi[row,h] == -(-num//256)
    fails = []
    for name, word in (("infinity",0x7f80),("nan",0x7fc1)):
        source = np.zeros((LEAF,DIM),dtype="<u2")
        source[0,0] = word
        try:
            seal8(source)
        except ValueError:
            fails.append(name)
        else:
            raise AssertionError(name)
    source[0,0],source[1,0] = 1,0x7f7f
    try:
        seal8(source)
    except AssertionError:
        fails.append("finite_mixed_smallest_subnormal_largest_normal")
    else:
        raise AssertionError("missing native-grid width guard")
    return {"promoted_256_cell_numerator":promoted,"positive_endpoint_exact_dot":int(hi[1,0]),
            "rejected_inputs":fails}


def fixtures():
    words,block,g,qwords,out = standard_fixture()
    rng = np.random.default_rng(26601)
    random = CellBlock(rng.bytes(ENDPOINTS),rng.bytes(LEAF*DIM))
    zero,_ = seal8(np.zeros_like(words))
    opt = []
    for label,w in (("synthetic_native",block),("incompressible_bytes",random),("zero",zero)):
        frame, rec = choose(w,0,g)
        assert restore_frame(frame,0)[0] == w
        assert len(rec["candidates"]) == 4
        opt.append({"fixture":label,"selected":rec["selected"],"candidates":rec["candidates"]})
    assert opt[1]["selected"]["encoding"] == 0 and opt[2]["selected"]["layout"] == 0
    raw = block.canonical()
    compressed = zlib.compress(raw,9)
    checksum = bytes.fromhex(digest(raw))
    def frame(payload):
        return frame_bytes(0,g,0,1,payload,checksum)
    good = frame(compressed)
    assert restore_frame(good,0)[0] == block and zlib.decompress(compressed+b"\0") == raw
    bad = {"unknown_layout":changed(good,2,2),"unknown_encoding":changed(good,3,2),
           "wrong_cell_width":changed(good,4,4),"wrong_ordinal":changed(good,7,1),
           "wrong_raw_width":changed(good,11,RAW+1),"wrong_grid":changed(good,8,128),
           "wrong_header_padding":good[:FRAME.size]+b"x"+good[FRAME.size+1:],
           "wrong_payload_padding":good[:-1]+b"x","truncated_frame":good[:-1],
           "truncated_zlib":frame(compressed[:-1]),"unused_zero_in_payload":frame(compressed+b"\0"),
           "joined_zlib":frame(compressed+zlib.compress(b"")),"too_much_output":frame(zlib.compress(raw+b"x")),
           "bad_checksum":changed(good,13,bytes(32))}
    rejected = []
    for name,candidate in bad.items():
        try:
            restore_frame(candidate,0)
        except FormatError:
            rejected.append(name)
        else:
            raise AssertionError(name)
    boundary, attempts = {}, []
    with tempfile.TemporaryDirectory(prefix="uint8-caps-fixture-") as tmp:
        work = Path(tmp)
        w = Writer(work/"idx")
        (work/"norms.bin").write_bytes(b"")
        events, previous = [], digest(b"")
        for count in range(18):
            if count:
                events.append(w.append(block,g,LEAF*ROW))
                previous = audit_append(w,events,block,previous)
                with (work/"norms.bin").open("ab") as file:
                    file.write(p.low_grid_words(words))
            if count in (0,1,15,16,17):
                blocks,view = read_view(w.root,w.ends,w.body,count)
                assert blocks == [block]*count
                boundary[count] = {"sources":view["source_bytes"],"prefix_grid":view["prefix_grid"],
                    "prior_directory_line_read_B":events[-1]["writer"]["directory_prior_line_read_B"] if count else None}
            if count in (16,17):
                n = 64+17*LEAF-int(count==16)
                tail = n-count*LEAF
                assert (n-64)//LEAF == count
                native = np.resize(words,(n,DIM))
                for name in ("K","V"):
                    (work/name).write_bytes(native.tobytes())
                result = []
                for kind in KINDS:
                    a,info,orders,geom,bounds,lists,_ = cold8(kind,0,n,qwords,w,work)
                    assert a["opening"]["initial_V"] == tail
                    assert set(range(count*LEAF,n)) <= set(lists[0]) and set(range(count*LEAF,n)) <= set(lists[1])
                    result.append((a,info,orders,geom,bounds))
                for a,info,orders,geom,bounds in result:
                    support_audit(native,qwords,geom,bounds)
                    screen.observe(native,native,qwords,geom,[(info,orders)],(work/"norms.bin").read_bytes(),count*LEAF)
                    assert all(gate(h,a["criterion"]) for h in a["heads"])
                    attempts.append({"criterion":a["criterion"],"n":n,"blocks":count,"mandatory_tail":tail,
                        "cold_B":a["cold_B"],"head_checkpoints":[h["additional_K_probes"] for h in a["heads"]],
                        "output_word_sha256":[h["FP32_sha256"] for h in a["heads"]]})
        assert boundary[16]["sources"]["fine_directory_B"] == LINE
        assert boundary[17]["sources"]["fine_directory_B"] == 2*LINE and boundary[17]["prior_directory_line_read_B"] == 0
        root,dirs,body = (f.read_bytes() for f in (w.root,w.ends,w.body))
        c,grid,extent,_ = parse_root(root)
        size = events[0]["end_B"]
        malformed = {"root_padding":(root[:-1]+b"x",dirs,body),"dir_padding":(root,dirs[:-1]+b"x",body),
            "zero_start":(root,END.pack(0)+dirs[8:],body),"unaligned_end":(root,END.pack(size-1)+dirs[8:],body),
            "body_truncated":(root,dirs,body[:-1]),"wrong_last_end":(root,dirs[:128]+END.pack(extent-LINE)+dirs[136:],body),
            "incorrect_prefix_grid":(root_bytes(c,grid-1,extent),dirs,body),
            "swapped_frames":(root,dirs,body[size:2*size]+body[:size]+body[2*size:])}
        for name,(r,d,b) in malformed.items():
            w.root.write_bytes(r)
            w.ends.write_bytes(d)
            w.body.write_bytes(b)
            try:
                read_view(w.root,w.ends,w.body,c)
            except FormatError:
                rejected.append(name)
            else:
                raise AssertionError(name)
    return {"integer_support":out,"precision":precision(),"codec_candidates":opt,
            "malformed_rejections":rejected,"seal_boundaries":boundary,"causal_cold_checks":attempts}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    args = parser.parse_args()
    save(args.output,fixtures())
