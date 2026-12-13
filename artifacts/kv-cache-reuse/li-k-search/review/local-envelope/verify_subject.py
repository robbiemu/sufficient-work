"""Bind a completed independent panel.py replay to the sealed development packet."""
import argparse
from pathlib import Path
import json
import platform
import subprocess
import sys
import zlib

import numpy as np

from common import CAPTURE, HERE, MANIFEST, SUBJECT, digest, dumps, read_layer

ROOT=HERE.parents[4]
FREEZE="a79271a295b9403acc59cd997cd276d9bc1685dbccdea1d606b7d910ebc396d5"
PACKET="7fe9fe7eb1d49d7241b3e92183a404f7a026b4801c43844666be140b32c2b66e"


def manifest(path,expected):
    assert digest(path.read_bytes())==expected
    result={}
    for line in path.read_text().splitlines():
        required,name=line.split("  ",1)
        f=(ROOT/name).resolve()
        assert f.is_relative_to(ROOT) and digest(f.read_bytes())==required
        result[name]=required
    return result


def normalized(x):
    return digest(json.dumps(x,sort_keys=True,separators=(",",":"),allow_nan=False).encode())


def run(work):
    code=manifest(SUBJECT/"frozen-panel.sha256",FREEZE)
    full=manifest(SUBJECT/"SHA256SUMS",PACKET)
    boundary=subprocess.run([sys.executable,"-B",str(SUBJECT/"boundary.py")],check=True,capture_output=True).stdout
    assert boundary==(SUBJECT/"boundary.json").read_bytes()
    capture=json.loads((CAPTURE/"manifest.json").read_text())
    assert capture["query_heads"]==[0,1] and capture["kv_group"]==0
    assert capture["layers"]==[0,13,27] and capture["native_group_size"]==2 and capture["head_dimension"]==128
    results=[]
    for layer in (0,13,27):
        arrays=read_layer(layer)
        assert arrays["key_words"].shape==arrays["value_words"].shape==(16386,128)
        assert arrays["query_words"].shape==(4,2,128)
        for name in ("screen","closure","progressive","packing","adaptive","allkeys"):
            tag=f"{layer:02}"
            filename=f"{name}-{tag}.json";path=work/filename
            report=json.loads(path.read_text())
            assert report["capture_manifest_sha256"]==MANIFEST
            assert report["protocol_sha256"]==digest((SUBJECT/"panel-protocol.md").read_bytes())
            for script,h in report["source_sha256"].items():
                assert h==code[(SUBJECT/script).relative_to(ROOT).as_posix()]
            generic=report["result"]
            canonical_path=SUBJECT/("packing.json" if name=="packing" else filename)
            content=json.loads(canonical_path.read_text())
            if name=="packing":
                canonical=next(z for z in content["layers"] if z["layer"]==layer)
                prior="progressive_receipt_sha256"
                assert generic[prior]==digest((work/f"progressive-{tag}.json").read_bytes())
                assert canonical[prior]==digest((SUBJECT/f"progressive-{tag}.json").read_bytes())
                generic={k:v for k,v in generic.items() if k!=prior}
                canonical={k:v for k,v in canonical.items() if k!=prior}
            else:
                canonical=content["layer_result" if name=="screen" else "result"]
            assert canonical==generic
            results.append({"layer":layer,"implementation":name,"normalized_measurement_sha256":normalized(generic),
                            "generic_wrapper_sha256":digest(path.read_bytes()),
                            "canonical_wrapper_sha256":digest(canonical_path.read_bytes())})
    return {"subject_SHA256SUMS":PACKET,"subject_file_count":len(full),
            "frozen_panel_sha256":FREEZE,"frozen_dependency_count":len(code),"capture_manifest_sha256":MANIFEST,
            "capture_file_sha256":{k:v["file_sha256"] for k,v in capture["captures"].items()},
            "model":capture["model"],"model_revision":capture["revision"],"source_boundary_receipt_sha256":digest(boundary),
            "python":platform.python_version(),"numpy":np.__version__,"zlib":zlib.ZLIB_RUNTIME_VERSION,"results":results}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("generic_outputs",type=Path);p.add_argument("output",type=Path)
    a=p.parse_args();dumps(a.output,run(a.generic_outputs))
