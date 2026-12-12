"""Independent format and finite-input fixtures, with the sealed implementation as a second target."""
import argparse
from hashlib import sha256, shake_256
from io import BytesIO
from pathlib import Path
import sys
import tempfile
import zlib

import numpy as np

import wire
from streams import HERE, SUBJECT, read_page_update, write
from arithmetic import block_writer, decode, grid
sys.path.insert(0,str(SUBJECT))
import fine_archive as author
from frozen import seal as frozen_seal


def changed(data, at, value):
    return data[:at]+value+data[at+len(value):]


def required_rejection(function, *args):
    try:
        function(*args)
    except (ValueError, OverflowError, AssertionError):
        return True
    raise AssertionError("malformed case accepted by "+function.__name__)


def source_fixture():
    words = np.zeros((128,128),dtype="<u2")
    words[0,0] = 0x8000
    words[::2,1:] = 0x3f80
    words[1::2,1:] = 0xbf80
    e = grid(words)
    blk = block_writer(words,decode(words,e))
    raw = blk.endpoint+blk.hiwire+blk.lowire
    assert np.frombuffer(raw[:512],"<u2").reshape(2,128)[:,0].tolist() == [0x8000,0x8000]
    ar, author_grid = frozen_seal(words)
    assert author_grid==e and ar.endpoints+ar.high+ar.low==raw
    return raw,e,ar


def interp_frame(raw,seq,e):
    block = author.Block(raw[:512],raw[512:4608],raw[4608:])
    ours, choice, variants = wire.candidates(raw,seq,e)
    theirs, info = author.choose(block,seq,e)
    assert ours==theirs
    for got, other in zip(variants,info["candidates"],strict=True):
        assert (got["layout"],got["codec"],got["payload_B"],got["frame_B"],got["sha256"]) == (
            other["layout"],other["encoding"],other["payload_B"],other["frame_B"],other["frame_sha256"])
    return ours,choice,variants


def strict_artifact_view(root,ends,body,count):
    # Additional artifact-mode limits from the sealed 32-bit LP01 row count and the advertised AFF1 payload cap.
    # The frozen acquire() works on a bounded logical stream. These checks also require complete metadata files.
    assert len(root)==128
    n,g,extent,dirsize=wire.root_fields(root)
    assert n==count and n*128 < 2**32 and len(ends)==dirsize and extent<=n*(128+wire.aligned(8704+128))
    prev=0
    for j in range(n):
        end=wire.num(ends,j*8,8)
        assert prev < end <= extent and end-prev <= 128+wire.aligned(8704+128)
        assert wire.num(body,prev+20,4) <= 8704+128
        prev=end
    return wire.acquire(BytesIO(root),BytesIO(ends),BytesIO(body),count)


def wire_tests():
    raw,e,source = source_fixture()
    random = shake_256(b"independent-AFF1-literal-20261212").digest(wire.RAW)
    random_frame,random_choice,_ = interp_frame(random,0,e)
    assert (random_choice["layout"],random_choice["codec"]) == (0,0)
    zeros,zero_choice,zero_trials=interp_frame(bytes(wire.RAW),0,127)
    ties=[v["layout"] for v in zero_trials if v["frame_B"]==len(zeros)]
    assert len(ties)>=2 and (zero_choice["layout"],zero_choice["codec"])==(0,1)
    nibbles = wire.to_nibbles(raw)
    assert nibbles[:512]==raw[:512] and wire.unpack_nibbles(nibbles)==raw
    # Explicitly cover all 16 codes at all four offsets in a packed group.
    wanted = (np.arange(4*128*128,dtype="i4").reshape(-1,4)+np.arange(4)[:,None,None]).reshape(4,-1,4)
    for shift in range(4):
        codes=(wanted[shift][:4096]%16).astype("u1")
        high=sum(((codes[:,j]>>2)<<(2*j)) for j in range(4))
        low=sum(((codes[:,j]&3)<<(2*j)) for j in range(4))
        alt=raw[:512]+(((codes[:,::2]|(codes[:,1::2]<<4))).tobytes())
        canonical=raw[:512]+high.tobytes()+low.tobytes()
        assert wire.to_nibbles(canonical)==alt and wire.unpack_nibbles(alt)==canonical
    packed = zlib.compress(nibbles,9)
    digest=sha256(raw).digest()
    make = lambda p:wire.compose_frame(0,e,1,1,p,digest)
    ok=make(packed)
    assert wire.inverse(ok,0)==(raw,e) and author.restore_frame(ok,0)[:2]==(source,e)
    malformed = {
        "unknown_layout":changed(ok,5,b"\x03"), "unknown_encoding":changed(ok,6,b"\x02"),
        "header_flags":changed(ok,7,b"\x01"), "ordinal":changed(ok,12,wire.uint(1,4)),
        "reserved_word":changed(ok,18,wire.uint(1,2)), "declared_length_zero":changed(ok,20,bytes(4)),
        "wrong_uncompressed_extent":changed(ok,24,wire.uint(8703,4)),
        "oversized_frame_declaration":changed(ok,28,wire.uint(len(ok)+128,4)),
        "frame_checksum":changed(ok,32,bytes([ok[32]^1])),
        "wrong_grid":changed(ok,16,wire.sint(-134,2)), "header_pad":changed(ok,127,b"\x01"),
        "body_padding":ok[:-1]+b"\x01", "trailing_frame_line":ok+bytes(128), "incomplete_zlib":make(packed[:-1]),
        "unused_input":make(packed+b"\0"), "concatenated_second_stream":make(packed+zlib.compress(b"")),
        "extra_decoded_byte":make(zlib.compress(nibbles+b"X")), "short_decoded_stream":make(zlib.compress(nibbles[:-1])),
        "literal_truncated":wire.compose_frame(0,e,0,0,raw[:-1],digest),
        "literal_bad_digest":changed(random_frame,128,bytes([random_frame[128]^1]))}
    for _,bad in malformed.items():
        required_rejection(wire.inverse,bad,0)
        required_rejection(author.restore_frame,bad,0)
    assert zlib.decompress(packed+b"\0")==nibbles and zlib.decompress(packed+zlib.compress(b""))==nibbles
    assert len(ok)==len(malformed["unused_input"])
    return raw,e,{"original_signed_zero_endpoint_word":32768, "synthetic_raw_fallback":random_choice,
        "two_minimum_zero_layouts":ties,"zero_frame_selected":zero_choice,
        "all_four_code_offsets_exhausted":True,"strict_frame_rejections":list(malformed),
        "padding_reclassification":{"good_B":len(packed),"bad_B":len(packed)+1,"both_frame_B":len(ok),
                                    "ordinary_zlib_returns_same_bytes":True,
                                    "good_sha256":wire.sha(ok),"malformed_sha256":wire.sha(malformed["unused_input"])}}


def directory_tests(raw,e):
    frames=BytesIO()
    directory=BytesIO()
    ends=[]
    snapshots={}
    initial=wire.root_wire(0,0,0)
    snapshots[0]=(initial,b"",0)
    for j in range(17):
        f,choice,_=interp_frame(raw,j,e)
        assert len(f)==256
        written=wire.exact_write(frames,256*j,f)
        end=frames.tell()
        before, updated=read_page_update(directory,j,16,wire.uint(end,8))
        ends.append(end)
        root=wire.root_wire(j+1,e,end)
        if j+1 in (1,15,16,17):
            snapshots[j+1]=(root,directory.getvalue(), before)
        assert updated==128 and written==256 and before==(128 if j%16 else 0)
    with tempfile.TemporaryDirectory() as temp:
        t=Path(temp)
        def subject(r,d,b,n):
            paths=[t/"root",t/"ends",t/"body"]
            for path,data in zip(paths,(r,d,b),strict=True):
                path.write_bytes(data)
            return author.read_view(*paths,n)
        body=frames.getvalue()
        views={}
        for n,(root,pointers,read_B) in snapshots.items():
            view,info=strict_artifact_view(root,pointers,body,n)
            theirs,rec=subject(root,pointers,body,n)
            assert view.header==theirs.header and len(view.blocks)==len(theirs.blocks)==n
            assert info["canonical_sha256"]==rec["legacy_planes_sha256"] and info["cold_B"]==rec["cold_fine_B"]
            assert all(b.endpoints+b.high+b.low==raw for b in view.blocks)
            views[str(n)]={"fine_read_B":info["cold_B"],"body_read_B":info["sources"]["frames_B"],
                           "directory_B":len(pointers),"last_prior_directory_read_B":read_B,
                           "entire_final_file_B":len(body),"last_incremental_writer_B":32768+256+128*3+read_B if n else 128}
        root,ptr,_=snapshots[17]
        n=17
        corrupt={
            "descriptor_extra_byte":(root+b"\0",ptr,body,n),"directory_extra_byte":(root,ptr+b"\0",body,n),
            "nonzero_directory_pad":(root,ptr[:-1]+b"\01",body,n),
            "short_pointer_page":(root,ptr[:-128],body,n),"short_selected_body":(root,ptr,body[:-1],n),
            "empty_descriptor_wrong_grid":(wire.root_wire(0,1,0),b"",b"",0),
            "unused_count":(root,ptr,body,n-1),"wrong_minimum_grid":(wire.root_wire(n,e-1,len(body)),ptr,body,n),
            "zero_first_pointer":(root,changed(ptr,0,bytes(8)),body,n),
            "nonmonotone_pointer":(root,changed(ptr,8,ptr[:8]),body,n),
            "nonaligned_pointer":(root,changed(ptr,0,wire.uint(257,8)),body,n),
            "unreachable_final_extent":(wire.root_wire(n,e,len(body)+128),ptr,body+bytes(128),n),
            "forward_frame_swap":(root,ptr,body[256:512]+body[:256]+body[512:],n),
            "unknown_pointer_width":(changed(root,5,b"\x04"),ptr,body,n),
            "invalid_global_extent":(changed(root,16,wire.uint(len(body)-1,8)),ptr,body,n),
            "oversized_root_count":(wire.root_wire(2**25,0,256*(2**25)),b"",b"",2**25)}
        for _,(r,d,b,count) in corrupt.items():
            required_rejection(strict_artifact_view,r,d,b,count)
            required_rejection(subject,r,d,b,count)
        # Ordinary structural checksum is over the canonical payload. The registered context trusts the writer metadata.
        frame=body[:256]
        alternative=changed(frame,16,wire.sint(e-1,2))
        v1,_=strict_artifact_view(wire.root_wire(1,e,256),wire.directory([256]),frame,1)
        v2,_=strict_artifact_view(wire.root_wire(1,e-1,256),wire.directory([256]),alternative,1)
        a1,_=subject(wire.root_wire(1,e,256),wire.directory([256]),frame,1)
        a2,_=subject(wire.root_wire(1,e-1,256),wire.directory([256]),alternative,1)
        assert v1.blocks==v2.blocks and a1.blocks==a2.blocks and a1.header!=a2.header and v1.header!=v2.header
    return {"historical_prefix_in_final_frame_file":views,"strict_file_directory_rejections":list(corrupt),
       "checksum_scope":{"canonical_payload_equal":True,"original_grid":e,"other_consistent_grid":e-1,
                         "legacy_headers_differ":True,"native_checks_bind_stored_grid_to_original_K":True}}


def run():
    raw,e,tests=wire_tests()
    narrow=np.zeros((128,128),dtype="<u2")
    narrow[0,0],narrow[1,0]=1,0x7f7f
    required_rejection(frozen_seal,narrow)
    k=[int(x) for x in narrow[:2,0]]
    return {"frame":tests,"directory":directory_tests(raw,e),"unsupported_native_grid_fixture":{"source_words":k,
            "frozen_seal_rejects":True},"scope":"The archive is a lossless representation of registered fine cells and extrema."}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    write(a.output,run())
