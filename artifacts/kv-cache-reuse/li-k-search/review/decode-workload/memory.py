"""Repeat the twelve registered allocator samples on the measured production codec, observing the exact arrays."""
import argparse
import gc
from pathlib import Path
import sys
import tracemalloc

from sources import HERE, LAYERS, SUBJECT, arrays, file_hash, manifest, read, sha, write
sys.path.insert(0,str(SUBJECT))
from archives import choose, layouts


def measure(fn,val):
    gc.collect()
    tracemalloc.start()
    try:
        result=fn(val)
        active,peak=tracemalloc.get_traced_memory()
    finally:
        tracemalloc.stop()
    return result,{"live_at_return_B":active,"peak_B":peak}


def run(digest):
    m=manifest(digest)
    actual=read(SUBJECT/"codec-memory.json")
    assert actual["manifest_sha256"]==digest and actual["source_sha256"]==file_hash(SUBJECT/"codec_memory.py")
    found={(r["layer"],r["sample"]):r for r in actual["samples"]}
    assert len(found)==12
    out=[]
    for layer in LAYERS:
        src=arrays(m,layer)["key_words"]
        back=read(HERE/f"backing-{layer:02}.json")
        for label,start,end,id0 in (("first_block",0,128,0),("last_frozen_pool_block",16128,16256,126),
                ("additional_complete_block",16256,16384,127),("final_whole_prefix",0,16400,None)):
            claimed=found[layer,label]
            w=src[start:end]
            pair,enc=measure(choose,w)
            frame,report=pair
            validated,dec=measure(layouts.restore,frame)
            expected=back["blocks"][id0] if id0 is not None else back["calls"][-1]["whole_prefix_seven"]
            assert validated==w.tobytes() and report["winner"]==expected["winner"]==claimed["winner"]
            assert sha(frame)==expected["winner"]["frame_sha256"] and claimed["start"]==start and claimed["end"]==end
            assert claimed["capture_layer_sha256"]==back["layer_sha256"] and claimed["raw_K_and_preexisting_inputs_excluded"]
            assert enc["peak_B"] >= 8*w.nbytes and dec["peak_B"]>=w.nbytes
            out.append({"layer":layer,"sample":label,"winner":report["winner"]["codec"],"input_B":w.nbytes,
                        "encode_all_and_invert_all":enc,"decode_winner":dec,
                        "author_encode_peak_B":claimed["choose_all_seven_with_inverse"]["peak_B"],
                        "author_decode_peak_B":claimed["decode_one_selected_frame"]["peak_B"],
                        "encode_peak_delta_B":enc["peak_B"]-claimed["choose_all_seven_with_inverse"]["peak_B"],
                        "decode_peak_delta_B":dec["peak_B"]-claimed["decode_one_selected_frame"]["peak_B"]})
    return {"capture_sha256":digest,"author_profile_sha256":file_hash(SUBJECT/"codec-memory.json"),
            "implementation":"repeat of the instrumented author codec; inspected independently generated winner frames",
            "samples":out}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("manifest_sha256")
    p.add_argument("--output",type=Path,default=HERE/"memory.json")
    a=p.parse_args()
    write(a.output,run(a.manifest_sha256))
