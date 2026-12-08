"""Full-address boundary and alternate finite-seed probes of the native field sampler."""
import argparse
import hashlib
import importlib.util
import json
from pathlib import Path

import numpy as np

import finite_field_review as reference


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("packet",type=Path)
    ap.add_argument("out",type=Path)
    args=ap.parse_args()
    assert __debug__
    spec=importlib.util.spec_from_file_location("native_field",args.packet/"gf32.py")
    mod=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    npages=1 << 18
    digest=hashlib.sha256()
    seeds=[bytes(48),bytes(range(48)),bytes([255])*48,reference.SEED]
    pages=[0,1,2,509,npages-2,npages-1]
    for seed in seeds:
        for page in pages:
            expected=reference.digit_table(seed,14,page*(1<<14))
            actual=mod.digits(page,seed).reshape(-1)
            assert np.array_equal(actual,expected)
            digest.update(expected.tobytes())
    invalid=[-1,npages]
    for page in invalid:
        try:
            mod.digits(page,reference.SEED)
        except AssertionError:
            pass
        else:
            raise AssertionError("address domain accepted an invalid page")
    result=dict(max_address=(1<<32)-1,checked_pages=pages,compared_values=len(seeds)*len(pages)*(1<<14),
                ordered_digit_sha256=digest.hexdigest(),rejected_pages=invalid)
    with args.out.open("x") as f:
        json.dump(result,f,indent=2)
        f.write("\n")
    print(json.dumps(result))


if __name__=="__main__":
    main()
