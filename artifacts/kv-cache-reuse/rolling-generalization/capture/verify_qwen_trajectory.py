"""Replay one entire new Qwen2.5 history through the original repository implementation."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import sys

import mlx.core as mx
import numpy as np


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("root",type=Path)
    ap.add_argument("repo",type=Path)
    ap.add_argument("case")
    args=ap.parse_args()
    sys.path.insert(0,str(args.repo/"scripts"))
    import capture_kv_fresh_continuations as original
    import capture_kv_decoder_traces as modelcode
    mx.set_default_device(mx.gpu)
    mx.set_cache_limit(2*1024**3)
    source=args.root/"raw/qwen2"/args.case
    row=json.loads((source/"manifest.json").read_text())
    assert row["pre_eos_call_count"]==row["requested_generated"]
    ids=np.load(args.root/"inputs/qwen2"/args.case/"prefill.npy",allow_pickle=False)
    model=modelcode.QwenAttentionInputs(args.root/"models/qwen2")
    original.CAPTURE_LAYERS=tuple(range(modelcode.LAYERS))
    original.QUERY_OFFSETS=tuple(range(row["requested_generated"]))
    generated,terminal,traces=original.greedy(mx,model,ids)
    assert not terminal and generated==row["generated_ids"]
    arrays=0
    for layer,actual in traces.items():
        with np.load(source/f"layer_{layer:02d}.npz",allow_pickle=False) as stored:
            assert np.array_equal(stored["query_positions"],np.arange(len(ids),len(ids)+len(generated)))
            for name,a in zip(("q","k","v"),actual):
                assert np.array_equal(stored[name],a),(layer,name)
                arrays+=1
    result=dict(case=row["id"],model_revision=row["revision"],decode_calls=len(generated),layers=len(traces),
                compared_complete_arrays=arrays,generated_ids_and_all_operands_bit_identical=True,
                input_manifest_sha256=row["frozen_inputs_sha256"],
                history_manifest_sha256=sha256((source/"manifest.json").read_bytes()).hexdigest(),
                source_sha256={Path(m.__file__).name:sha256(Path(m.__file__).read_bytes()).hexdigest()
                               for m in (modelcode,original)})
    out=args.root/f"qwen2-{args.case}-trajectory-replay.json"
    out.write_text(json.dumps(result,sort_keys=True,indent=2)+"\n")
    print(json.dumps(result),flush=True)


if __name__=="__main__":
    main()

