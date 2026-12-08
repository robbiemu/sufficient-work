"""Describe exact greedy token repetition and official stop positions in the captured histories."""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import groupby
import json
from pathlib import Path


def longest_periodic_suffix(tokens,maximum_period=128):
    options=[]
    for period in range(1,min(maximum_period,len(tokens)//2)+1):
        i=len(tokens)-1
        while i>=period and tokens[i]==tokens[i-period]:
            i-=1
        length=len(tokens)-1-i+period
        if length>=2*period:
            options.append((length,-period))
    length,negative_period=max(options,default=(0,0))
    return dict(length=length,period=-negative_period if length else None)


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("root",type=Path)
    ap.add_argument("--partial",action="store_true")
    args=ap.parse_args()
    reports=[]
    for f in sorted((args.root/"raw").glob("*/*/manifest.json")):
        row=json.loads(f.read_text())
        ids=row["generated_ids"]
        reports.append(dict(case=row["id"],manifest_sha256=sha256(f.read_bytes()).hexdigest(),
                            count=len(ids),distinct_generated_ids=len(set(ids)),
                            longest_identical_token_run=max(sum(1 for _ in values) for _,values in groupby(ids)),
                            longest_periodic_suffix=longest_periodic_suffix(ids),
                            first_eos_offset=row["first_eos_offset"],pre_eos_count=row["pre_eos_call_count"]))
    assert args.partial or len(reports)==18
    report=dict(cases=reports,
                periodic_suffix_definition="Largest suffix with identical IDs one period apart throughout, period 1 through 128, at least two full periods. Ties take the smallest period.",
                count=len(reports),cases_with_eos=sum(r["first_eos_offset"] is not None for r in reports))
    if args.partial:
        print(json.dumps(report))
    else:
        (args.root/"generation-diagnostics.json").write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
        print("generation-diagnostics.json",len(reports))


if __name__=="__main__":
    main()

