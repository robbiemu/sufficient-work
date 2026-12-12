"""Re-measure the frozen spectral writer temporary allocations, separate from the independent writer."""
from pathlib import Path
import argparse
import json
import sys
import tracemalloc

import numpy as np


ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"aggregate-mass"))
from moment import block_summary
from progressive import seal


def series(path):
    rows=[]
    for layer in (0,13,27):
        with np.load(path/f"layer-{layer:02}.npz",allow_pickle=False) as z:
            words=z["key_words"]
        # Same 127 blocks are sealed by the last query. The native buffer is prepaid.
        peak={4:0,16:0}
        for i in range(127):
            original=words[128*i:128*(i+1)].copy()
            block,_=seal(original)
            for b in (4,16):
                tracemalloc.start()
                block_summary(original,block,b)
                _,maximum=tracemalloc.get_traced_memory()
                tracemalloc.stop()
                peak[b]=max(peak[b],maximum)
        rows.append({"layer":layer,"warm_input_block_B":32768,"max_traced_bytes":peak})
    return rows


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir",type=Path,default=Path(__file__).resolve().parent)
    args=parser.parse_args()
    for tag,folder in (("alice","native-screen/capture"),("code","aggregate-native/capture")):
        rows=series(ROOT/folder)
        print(tag,[r["max_traced_bytes"] for r in rows],flush=True)
        (args.output_dir/f"{tag}-writer-workspace.json").write_text(json.dumps(rows,indent=2,sort_keys=True)+"\n")
