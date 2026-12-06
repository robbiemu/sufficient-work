"""Execute one frozen architecture profile on every associated decoder trace."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import json
import sys

import stacked


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("panel",type=Path)
    p.add_argument("--manifest",required=True)
    p.add_argument("--profile",required=True,choices=("0/0","0/1","27/0","27/1"))
    p.add_argument("--prices")
    p.add_argument("--audit",action="store_true")
    p.add_argument("--alt")
    p.add_argument("--exact-files",action="store_true")
    p.add_argument("--reuse-moments",action="store_true")
    p.add_argument("--methods")
    p.add_argument("--batch-orders",action="store_true")
    p.add_argument("--workload",choices=("pg19","ruler"))
    p.add_argument("--freeze",default="frozen.json")
    a=p.parse_args()
    layer,group=map(int,a.profile.split("/"))
    freeze=json.loads((Path(__file__).resolve().parent/a.freeze).read_text())
    source_pin=Path(__file__).resolve().parent/"code-pin.json"
    pinned=json.loads(source_pin.read_text())
    for name,digest in pinned.items():
        src=source_pin.with_name(name)
        assert sha256(src.read_bytes()).hexdigest()==digest
    manifest=(a.panel/"manifest.json").read_bytes()
    assert sha256(manifest).hexdigest()==a.manifest
    holdout=json.loads(manifest)
    index_layer=holdout["layers"].index(layer)
    count=len(holdout["primary_offsets"])
    stride=len(holdout["layers"])*2*count
    slots=(0,count//2) if a.audit else range(count)
    indices=[p*stride+(index_layer*2+group)*count+i
             for p,row in enumerate(holdout["prompts"]) if a.workload is None or row["workload"]==a.workload
             for i in slots]
    reg,direct,last=freeze["layout"][a.profile]
    if a.alt:
        reg,direct,last=a.alt.split(",")
    sys.argv=[str(stacked.__file__),str(a.panel),"--manifest-sha256",a.manifest,"--layer",str(layer),
              "--reg",reg,"--direct",str(direct),"--last",str(last),"--indices",",".join(map(str,indices)),"--trace"]
    if a.prices:
        sys.argv += ["--prices",a.prices]
    if a.batch_orders:
        sys.argv.append("--batch-orders")
    if a.exact_files:
        sys.argv.append("--exact-files")
    if a.reuse_moments:
        sys.argv.append("--reuse-moments")
    if a.audit:
        methods=(freeze["gate"][a.profile],"F_zero_0_0_50_0_0_1")
        sys.argv.append("--audit")
        if not a.methods:
            a.methods=",".join(methods)
    if a.methods:
        sys.argv += ["--methods",a.methods]
    stacked.main()


if __name__=="__main__":
    main()
