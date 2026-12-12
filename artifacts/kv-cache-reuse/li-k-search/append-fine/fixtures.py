"""Replay format boundaries, bytewise inverses, finite guard and an eight-decision synthetic call."""
import argparse
from pathlib import Path
import tempfile
import zlib

import numpy as np

from experiment import SideStores, close_reader, index_audit
from fine_archive import (END, FRAME, RAW, ROOT, FineWriter, FormatError, canonical, choose, frame_bytes,
                          layouts, read_view, restore_frame, root_bytes)
from frozen import ARMS, Block, KINDS, LEAF, LINE, aligned, digest, p, save, screen, seal


def field(frame, index, value):
    fields = list(FRAME.unpack_from(frame))
    fields[index] = value
    return FRAME.pack(*fields) + frame[FRAME.size:]


def fixtures():
    source = np.zeros((LEAF,128), dtype="<u2")
    source[::2,1:], source[1::2,1:] = 0x3f80, 0xbf80
    source[0,0] = 0x8000
    block, g = seal(source)
    assert np.frombuffer(block.endpoints,"<u2").reshape(2,128)[:,0].tolist() == [32768,32768]
    zeros, _ = seal(np.zeros_like(source))
    rng = np.random.default_rng(1791)
    random = Block(rng.bytes(512),rng.bytes(4096),rng.bytes(4096))
    choices = []
    for label,x in (("signed_zero_endpoint",block),("all_zero",zeros),("incompressible_fine_bytes",random)):
        candidate, record = choose(x,0,g)
        assert restore_frame(candidate,0)[0] == x
        keys = [(r["frame_B"],r["layout"],r["encoding"]) for r in record["candidates"]]
        chosen = record["selected"]
        assert min(keys) == (chosen["frame_B"],chosen["layout"],chosen["encoding"])
        choices.append({"fixture":label,"record":record})
    assert choices[-1]["record"]["selected"]["encoding"] == 0
    assert choices[1]["record"]["selected"]["layout"] == 0
    both = layouts(block)
    sumbytes = bytes.fromhex(digest(canonical(block)))
    zipped = zlib.compress(both[1],9)
    normal = frame_bytes(0,g,1,1,zipped,sumbytes)
    assert restore_frame(normal,0)[0] == block
    cases = {"unknown_layout":field(normal,2,2), "unknown_encoding":field(normal,3,2),
             "wrong_ordinal":field(normal,7,1), "wrong_rows":field(normal,5,127),
             "wrong_raw_extent":field(normal,11,RAW-1), "wrong_frame_extent":field(normal,12,len(normal)+LINE),
             "wrong_grid":field(normal,8,-134), "frame_unknown_version":field(normal,1,2),
             "header_padding":normal[:FRAME.size]+b"X"+normal[FRAME.size+1:],
             "payload_padding":normal[:-1]+b"X", "extra_frame_line":normal+bytes(LINE),
             "literal_corruption":frame_bytes(0,g,0,0,both[0][:-1]+bytes([both[0][-1]^1]),sumbytes),
             "truncated_zlib":frame_bytes(0,g,1,1,zipped[:-1],sumbytes),
             "trailing_zero_as_payload":frame_bytes(0,g,1,1,zipped+b"\0",sumbytes),
             "concatenated_zlib_stream":frame_bytes(0,g,1,1,zipped+zlib.compress(b""),sumbytes),
             "zlib_extra_output":frame_bytes(0,g,1,1,zlib.compress(both[1]+b"X"),sumbytes)}
    assert zlib.decompress(zipped+b"\0") == both[1]
    rejected = []
    for label,candidate in cases.items():
        try:
            restore_frame(candidate,0)
        except FormatError:
            rejected.append(label)
        else:
            raise AssertionError(label)
    with tempfile.TemporaryDirectory(prefix="fine-boundary-") as tmp:
        temp = Path(tmp)
        writer = FineWriter(temp/"index")
        events = []
        previous = digest(b"")
        boundary = {}
        for count in range(18):
            if count:
                events.append(writer.append(block,g,32768))
                previous = index_audit(writer,events,previous,block)
            if count in (0,1,15,16,17):
                view, rec = read_view(writer.root, writer.ends, writer.body, count)
                assert view.blocks == [block]*count
                boundary[count] = {"sources":rec["sources"],"grid":rec["prefix_grid"],
                                   "prior_directory_line_read_B":events[-1]["writer"]["directory_prior_line_read_B"] if count else None}
        assert boundary[16]["sources"]["fine_directory_B"] == LINE
        assert boundary[17]["sources"]["fine_directory_B"] == 2*LINE and boundary[17]["prior_directory_line_read_B"] == 0
        root, ends, body = (f.read_bytes() for f in (writer.root,writer.ends,writer.body))
        count,grid,extent,dlen = 17,g,len(body),len(ends)
        pointer = lambda n: END.pack(n)+ends[8:]
        root_fields = list(ROOT.unpack_from(root))
        root_fields[-1] = dlen-LINE
        malformed = {"zero_first_end":(root,pointer(0),body),"unaligned_first_end":(root,pointer(1),body),
                     "directory_bad_padding":(root,ends[:-1]+b"X",body),
                     "directory_truncated":(root,ends[:-LINE],body),"body_truncated":(root,ends,body[:-1]),
                     "wrong_final_end":(root,ends[:128]+END.pack(extent-LINE)+ends[136:],body),
                     "descriptor_bad_padding":(root[:-1]+b"x",ends,body),
                     "wrong_directory_extent":(aligned(ROOT.pack(*root_fields)),ends,body),
                     "descriptor_min_grid_mismatch":(root_bytes(count,g-1,extent),ends,body)}
        widths = [e["selected"]["frame_B"] for e in events]
        assert widths[0] == widths[1]
        w = widths[0]
        malformed["swapped_frames"] = (root,ends,body[w:2*w]+body[:w]+body[2*w:])
        for label,(r,d,b) in malformed.items():
            writer.root.write_bytes(r)
            writer.ends.write_bytes(d)
            writer.body.write_bytes(b)
            try:
                read_view(writer.root,writer.ends,writer.body,count)
            except FormatError:
                rejected.append(label)
            else:
                raise AssertionError(label)
        small = FineWriter(temp/"small")
        small.append(block,g,32768)
        side = SideStores(temp)
        mean,radius = p.block_summary(source,block,16)
        side.append(0,source,mean,radius)
        native = np.vstack((source,source[:64]))
        query = np.zeros((2,128),dtype="<u2")
        query[0,1],query[1,2]=0x3f80,0xbf80
        (temp/"K").write_bytes(native.tobytes())
        (temp/"V").write_bytes(native.tobytes())
        outputs = []
        kernel = screen.Kernel()
        for kind in KINDS:
            for method in (*ARMS,"fine_eager"):
                rec,_,orders,_ = close_reader(method,kind,0,192,query,small,side,temp,kernel)
                assert rec["status"] == "issued"
                outputs.append({"method":method,"criterion":kind,"cold_B":rec["cold_B"],
                                "FP32_sha256":[digest(words.tobytes()) for _,words in orders]})
    extreme = np.zeros((128,128),dtype="<u2")
    extreme[0,0],extreme[1,0] = 1,0x7f7f
    try:
        seal(extreme)
    except AssertionError:
        finite = "frozen integer conversion refused the mixed smallest subnormal and largest finite BF16"
    else:
        raise AssertionError("expected finite-width guard")
    return {"candidates":choices,"directory_boundary":boundary,"malformed_rejected":rejected,
            "zlib_overstatement":{"actual_payload_B":len(zipped),"overstated_payload_B":len(zipped)+1,
            "equal_aligned_extents":len(normal)==len(cases["trailing_zero_as_payload"]),
            "ordinary_zlib_decompress_ignored_extra_byte":True},
            "prior_finite_width_boundary":finite,"synthetic_complete_reader":outputs}


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    save(args.output,fixtures())
