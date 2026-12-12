"""Repeat the author's measured allocations and separately trace the independent adapter on the deposited bytes."""
import argparse
import gc
from pathlib import Path
import subprocess
import sys
import tempfile
import tracemalloc

import wire
from streams import HERE, LAYERS, SUBJECT, file_hash, read, write


def run(layer):
    prefix = SUBJECT/"results"
    tag = f"{layer:02}"
    with tempfile.TemporaryDirectory() as tmp:
        target = Path(tmp)
        # Same call order and measured sections as the original instrumented operator, in a fresh interpreter.
        subprocess.run([sys.executable,"-B",str(SUBJECT/"experiment.py"),"--layer",str(layer),"--output",str(target)],check=True)
        fixed = [f"receipt-{tag}.json",f"writer-{tag}.json"]
        fixed += [str(p.relative_to(prefix)) for p in sorted((prefix/f"layer-{tag}").glob("*.bin"))]
        stable = {f:file_hash(target/f) for f in fixed}
        assert all(sha==file_hash(prefix/f) for f,sha in stable.items())
        observed = read(target/f"allocations-{tag}.json")
        base = read(prefix/f"allocations-{tag}.json")
    assert set(observed)==set(base) and len(observed)==10
    samples = {}
    for name, orig in base.items():
        v = observed[name]
        samples[name] = {"deposited":orig,"repeated":v,
                         "repeat_minus_deposited_peak_B":v["traced_peak_B"]-orig["traced_peak_B"]}
    independent = {}
    for g in (31,127):
        folder = prefix/f"layer-{tag}"
        files = [folder/f"root-{g:03}.bin",folder/f"ends-{g:03}.bin",folder/"frames.bin"]
        gc.collect()
        tracemalloc.start()
        try:
            view, details = wire.read_paths(files, g)
            live, peak = tracemalloc.get_traced_memory()
        finally:
            tracemalloc.stop()
        assert len(view.header)+sum(len(x.endpoints)+len(x.high)+len(x.low) for x in view.blocks)==details["canonical_B"]
        independent[str(g)] = {"traced_live_B":live,"traced_peak_B":peak,"canonical_payload_B":details["canonical_B"],
            "traced_peak_minus_returned_canonical_payload_B":peak-details["canonical_B"],
            "largest_frame_B":details["max_frame_B"], "directory_and_descriptor_B":128+wire.aligned(8*g)}
    return {"layer":layer,"all_deterministic_author_replay_file_digests":stable,"repeated_registered_sections":samples,
            "separate_independent_decoder":independent}


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("layer",type=int,choices=LAYERS)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    write(a.output,run(a.layer))
