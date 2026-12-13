"""Apply exactly the frozen aggregate reader to an explicitly pinned equal-schema panel."""
import argparse
import json
from pathlib import Path

import numpy as np

import run
import adaptive_closure
import all_keys
import progressive
import replay


def save(path,obj):
    temp=path.with_suffix(".tmp")
    temp.write_text(json.dumps(obj,indent=2,sort_keys=True,allow_nan=False)+"\n")
    temp.replace(path)


def validate(capture,expected,layer):
    path=capture/"manifest.json"
    if len(expected)!=64 or any(x not in "0123456789abcdef" for x in expected) or replay.sha(path)!=expected:
        raise ValueError("explicit lowercase capture manifest SHA-256 mismatch")
    m=json.loads(path.read_text())
    expected_model={"model":"Qwen/Qwen3-0.6B","revision":"c1899de289a04d12100db370d81485cdf75e47ca",
                    "head_dimension":128,"native_group_size":2,"kv_group":0,"query_heads":[0,1],
                    "layers":[0,13,27],"dtype":"bfloat16"}
    if any(m[k]!=v for k,v in expected_model.items()):
        raise ValueError("capture outside the frozen model and geometry")
    arrays,source_hash=replay.load(capture,layer)
    for name,shape in (("key_words",(16386,128)),("value_words",(16386,128)),("query_words",(4,2,128))):
        if arrays[name].shape!=shape or arrays[name].dtype!=np.dtype("<u2"):
            raise ValueError(f"invalid native BF16 representation for {name}")
    if arrays["query_positions"].dtype!=np.dtype("<u4") or arrays["query_positions"].shape!=(4,):
        raise ValueError("invalid selected query positions")
    return source_hash


def baselines(capture,expected,source_hash,layer,directory):
    directory.mkdir(parents=True,exist_ok=True)
    for label,program in (("progressive",progressive),("adaptive",adaptive_closure),("allkeys",all_keys)):
        path=directory/f"{label}-{layer:02}.json"
        script_hash=replay.sha(Path(program.__file__))
        if not path.exists():
            save(path,{"capture_manifest_sha256":expected,"script_sha256":script_hash,"result":program.run(capture,layer)})
        b=json.loads(path.read_text())
        if (b.get("capture_manifest_sha256",b.get("manifest_sha256")),b["script_sha256"],b["result"]["source_sha256"])!=(
                expected,script_hash,source_hash):
            raise ValueError(f"baseline mismatches the requested capture or frozen source: {path}")
        if [c["rows"] for c in b["result"]["calls"]]!=[4097,4098,16385,16386]:
            raise ValueError(f"incorrect baseline call geometry: {path}")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--capture",required=True,type=Path)
    p.add_argument("--manifest-sha256",required=True)
    p.add_argument("--layer",required=True,type=int,choices=(0,13,27))
    p.add_argument("--output-dir",required=True,type=Path)
    p.add_argument("--baseline-dir",type=Path,help="pinned frozen comparator receipts, generated if absent")
    p.add_argument("--suite",choices=("primary","sensitivity","both"),default="primary")
    a=p.parse_args()
    directory=a.baseline_dir or a.output_dir/"baselines"
    previous=replay.MANIFEST
    replay.MANIFEST=a.manifest_sha256
    try:
        source_hash=validate(a.capture,a.manifest_sha256,a.layer)
        baselines(a.capture,a.manifest_sha256,source_hash,a.layer,directory)
        a.output_dir.mkdir(parents=True,exist_ok=True)
        if a.suite in ("primary","both"):
            save(a.output_dir/f"receipt-{a.layer:02}.json",run.run(a.layer,a.capture,directory))
        if a.suite in ("sensitivity","both"):
            import incremental
            save(a.output_dir/f"incremental-{a.layer:02}.json",incremental.run_layer(a.layer,a.capture,directory))
    finally:
        replay.MANIFEST=previous


if __name__=="__main__":
    main()
