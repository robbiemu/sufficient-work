"""Test a single outward root and separately bought keys on frozen 1% row grants."""
from fractions import Fraction as F
import importlib.util
import json
from pathlib import Path
import sys

import numpy as np


def main():
    source, original, repo, archive, out = map(Path,sys.argv[1:])
    modspec = importlib.util.spec_from_file_location("aggregate",source)
    mod = importlib.util.module_from_spec(modspec)
    modspec.loader.exec_module(mod)
    real_cut = mod.cut_order
    def cut_order(score,m,width):
        if width == 1:
            yield from (entry for entry in real_cut(score,m,width) if entry[0]==.01)
    mod.cut_order = cut_order
    original_run = mod.run_cut
    def run_cut(q,k,v,ids,m,n,seed,vmax,issuer,shadow):
        # The ranked addresses and root are external grants, as in the policy under review.
        # No omitted individual weight enters the cap; both endpoints of the subtraction
        # are computed from their separately identified sources.
        root = mod.iv.positive_sum_bounds(shadow[1])[1]
        inflation = F(27,100_000) if m==65024 else F(112,1_000_000)
        upper_root = np.array([mod.gate.float_up(F(float(r))*(1+inflation)) for r in root])
        bought_ids = np.r_[ids,np.arange(m,n)]
        exact_bought = mod.p.prior.decode(k[bought_ids])
        bought_weights = mod.iv.exp_bounds(*mod.iv.scores(q,exact_bought))[0]
        bought_lo = mod.iv.positive_sum_bounds(bought_weights)[0]
        remaining = np.maximum(0.,mod.iv.up(upper_root-bought_lo))
        def root_only(upper,lo,omitted):
            return remaining.copy(),remaining.copy(),upper_root.copy()
        mod.replacement_measure = root_only
        entry = original_run(q,k,v,ids,m,n,seed,vmax,issuer,shadow)
        entry["root_only_relative_inflation"] = float(inflation)
        return entry
    mod.run_cut=run_cut
    sys.argv = [str(source),str(repo),str(archive),str(out)]
    mod.main()
    original = json.loads(original.read_bytes())["results"]
    result = json.loads(out.read_bytes())["results"]
    for before,after in zip(original,result,strict=True):
        a=next(c for c in before["cases"] if c["width"]==1 and c["target"]==.01)
        b,=after["cases"]
        assert not b["dense_completion"]
        assert all(a[key]==b[key] for key in ("key_raw_B","regions","exact_V_B","aggregate_root_table_B"))
        assert np.all(np.array(b["root_subtracted_cap"]) > np.array(a["root_subtracted_cap"]))
        for h in a["head_checks"]:
            assert all(a["head_checks"][h][key]==b["head_checks"][h][key]
                       for key in ("FP32_words_sha256","stop","missed_count","missed_HT"))
        print(after["offset"],b["root_only_relative_inflation"],[x["stop"] for x in b["head_checks"].values()])


if __name__=="__main__":
    assert __debug__
    main()
