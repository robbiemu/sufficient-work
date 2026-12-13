"""Exercise the append writer on separate seekable streams and test the boundaries of its stored metadata."""
import argparse
from contextlib import ExitStack
from pathlib import Path
import struct
import sys
import tempfile

import numpy as np

from sources import HERE, LAYERS, SUBJECT, arrays, file_hash, manifest, read, sha, write
from backing import candidates, descriptor, directory, fetch, prior


def put(stream, offset, value):
    stream.seek(offset)
    assert stream.write(value)==len(value)
    return len(value)


def get(stream, offset, size):
    stream.seek(offset)
    result=stream.read(size)
    assert len(result)==size
    return result


def write_frames(work, enc, layer, m):
    a=arrays(m,layer)
    expected=read(HERE/f"backing-{layer:02}.json")
    keys=a["key_words"]
    orig=work/f"layer-{layer}-keys"
    orig.write_bytes(keys.tobytes())
    traces=[]
    with ExitStack() as stack:
        source=stack.enter_context(orig.open("rb"))
        root,ptr,frames=[stack.enter_context((work/f"layer-{layer}-{lbl}").open("w+b",buffering=0)) for lbl in ("root","ptr","frames")]
        initial=put(root,0,descriptor([]))
        running=initial
        event_counts={}
        for j in range(128):
            header=get(root,0,128)
            assert header[:8]==b"ABK1\x01\x08\x80\x00"
            count,extent,extent_ptr=struct.unpack_from("<QQQ",header,8)
            assert count==j and extent_ptr==128*((count+15)//16)
            raw=get(source,count*32768,32768)
            frame,variants=candidates(enc,raw)
            assert variants["winner"]==expected["blocks"][j]["winner"]
            size=put(frames,extent,frame)
            end=extent+size
            line,slot=divmod(count,16)
            previous=0
            if slot:
                directory_line=bytearray(get(ptr,line*128,128))
                previous=128
            else:
                directory_line=bytearray(128)
            assert directory_line[8*slot:]==bytes(128-8*slot)
            directory_line[8*slot:8*(slot+1)]=end.to_bytes(8,"little")
            line_write=put(ptr,line*128,directory_line)
            next_header=header[:8]+struct.pack("<QQQ",count+1,end,(line+1)*128)+bytes(96)
            head_write=put(root,0,next_header)
            ledger={"original_K_refetch_B":len(raw),"frame_write_B":size,"descriptor_prior_read_B":len(header),
                    "descriptor_write_B":head_write,"directory_prior_line_read_B":previous,"directory_line_write_B":line_write}
            assert ledger==expected["blocks"][j]["writer"]
            for field,v in ledger.items():
                event_counts[field]=event_counts.get(field,0)+v
            running+=sum(ledger.values())
            assert end==expected["blocks"][j]["end_byte"]
            assert sha(next_header)==expected["blocks"][j]["descriptor_sha256"]
            if (count+1) in (1,15,16,17,31,32,127,128):
                # The following cold observer uses separate read calls and is excluded from the writer trace.
                dd=get(root,0,128)
                dp=get(ptr,0,(line+1)*128)
                ds=get(frames,0,end)
                after=count+1
                cold,rec=fetch(dd,dp,ds,b"",enc)
                assert cold==keys[:128*after].tobytes()
                assert sha(dp)==expected["blocks"][j]["directory_sha256"]
                calculated=32768*after+end+128*(4*after+1-(after+15)//16)
                assert running==calculated
                traces.append({"after_seal":after,"running_writer_B":running,"root_B":128,"extent_B":end,
                    "directory_B":len(dp),"last_update":ledger,"cold_K_B_without_tail":rec["cold_K_B"],
                    "paid_root_sha256":sha(dd),"paid_directory_sha256":sha(dp),"frame_stream_sha256":sha(ds)})
    return {"layer":layer,"initial_root_B":initial,"writer_B":running,"event_totals":event_counts,"checkpoints":traces}


def edges(layout):
    # The author module is used only as the fixture target. The all-native serialization/decoder above is independent.
    sys.path.insert(0,str(SUBJECT))
    import archives
    source=np.zeros((128,128),dtype="<u2")
    source[0,:8]=[0,32768,1,32769,16256,49024,32639,65407]
    raw=source.tobytes()
    frame,choices=candidates(layout,raw)
    picked=choices["winner"]
    equal=[r["id"] for r in choices["candidates"] if r["frame_B"]==picked["frame_B"]]
    assert len(equal)>1 and picked["id"]==min(equal)
    data=frame*17
    ends=[(j+1)*len(frame) for j in range(17)]
    good,rec=fetch(descriptor(ends),directory(ends),data,raw[:512],layout)
    assert good==raw*17+raw[:512]
    assert len(directory(ends[:16]))==128 and len(directory(ends))==256
    mut=[]
    def failure(name,desc,ptr,body):
        try:
            fetch(desc,ptr,body,b"",layout)
        except (AssertionError,ValueError):
            mut.append(name)
        else:
            raise AssertionError(name)
    d,p=descriptor(ends),directory(ends)
    failure("wrong pointer width",d[:5]+b"\x04"+d[6:],p,data)
    failure("descriptor nonzero fill",d[:-1]+b"\x01",p,data)
    failure("directory nonzero fill",d,p[:-1]+b"\x01",data)
    failure("overlapping block end",d,p[:8]+p[:8]+p[16:],data)
    failure("frame extent not aligned",d,(len(frame)-1).to_bytes(8,"little")+p[8:],data)
    failure("announced frame extent differs from paid extent",d,p,data[:-128])
    failure("trailing unreferenced frame line",d[:16]+(len(data)+128).to_bytes(8,"little")+d[24:],p,data+bytes(128))
    # A valid stream followed by one extra declared DEFLATE payload byte has unchanged decoded words.
    # The production parser validates frame alignment/zero padding/output size, but zlib.decompress
    # accepts unused payload bytes. A strict independent parser rejects this noncanonical encoding.
    altered=bytearray(frame)
    c=int.from_bytes(altered[24:32],"little")
    assert 128+c<len(altered)
    altered[24:32]=(c+1).to_bytes(8,"little")
    altered[128+c]=0xa5
    altered=bytes(altered)
    assert archives.layouts.restore(altered)==raw
    single=archives.BlockArchive()
    single.append(source)
    assert bytes(single.body)==frame
    single.body[:]=altered
    got,_=single.read(1,source[:0])
    assert got.tobytes()==raw
    try:
        layout.open_frame(altered)
    except AssertionError:
        strict=True
    else:
        strict=False
    assert strict
    return {"minimum_tied_ids":equal,"selected_id":picked["id"],"confirmed_original_signed_zero_words":int((source==32768).sum()),
            "strict_decoder_rejections":mut,"published_valid_frame_sha256":sha(frame),"original_word_sha256":sha(raw),
            "noncanonical_payload":{"original_payload_B":c,"altered_payload_B":c+1,"unchanged_frame_B":len(frame),
                 "altered_frame_sha256":sha(altered),"author_append_decoder_returned_same_words":True,
                 "strict_independent_decoder_rejected_unused_byte":strict},
            "directory_16_blocks_B":len(directory(ends[:16])),"directory_17_blocks_B":len(directory(ends)),
            "synthetic_17_block_two_row_tail_cold_B":rec["cold_K_B"]}


def run(digest):
    m=manifest(digest)
    with tempfile.TemporaryDirectory(prefix="append-archive-physical-review-") as tmp:
        w=Path(tmp)
        layouts=prior.Layouts(w)
        limits=edges(layouts)
        streams=[write_frames(w,layouts,l,m) for l in LAYERS]
    return {"capture_manifest_sha256":digest,"registered_policy_sha256":file_hash(SUBJECT/"policy.sha256"),
            "new_frame_wire_boundaries":limits,"file_backed_writer_by_layer":streams}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("manifest_sha256")
    p.add_argument("--output",type=Path,default=HERE/"directories.json")
    a=p.parse_args()
    write(a.output,run(a.manifest_sha256))
