"""Freeze one arithmetic route per model from the two prior development layers."""
import argparse
from pathlib import Path
import json

from replay import MODELS, layout, read, source_files


def select(root, model):
    build = read(root/"build.json")[1]
    sums = {"compact":0,"repair":0}
    solve = {name:0 for name in sums}
    limited = full = 0
    pilots = []
    gram = None
    for i,_,groups in layout(model,"dev"):
        data, receipt = read(root/f"pilot-{model}-{i}.json.gz")
        assert (data["model"],data["layer"]) == (model,i)
        source_files(data["source"],build)
        pilots.append(receipt)
        assert set(data["rows"]) == set(groups)
        for row in data["rows"].values():
            assert "cap" not in row and len(row["trials"]) == 2
            for trial in row["trials"]:
                for name in sums:
                    sums[name] += trial[name]["total"]
                    solve[name] += trial[name]["solve"]
                limited += trial["one"]
                full += trial["full"]
        if i == 0:
            gram = data["gram"]["pairs"]
    route = min(sums,key=lambda k:(sums[k],k))
    assert len(gram) == 2
    ratios = [x["gram_apply"]/x["factored"] for x in gram]
    # Stop to add an equally strong comparator if a fully materialized
    # Gram looks competitive even with free formation across a bank.
    if min(ratios) <= 1:
        raise ArithmeticError(f"{model} expanded Gram needs a full comparison: {ratios}")
    return dict(route=route,pilot=pilots,sum_ns=sums,solve_ns=solve,
                clipped_16x_ns=limited,full_16x_ns=full,gram=gram)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("receipts",type=Path)
    parser.add_argument("out",type=Path)
    args=parser.parse_args()
    choices = {model:select(args.receipts,model) for model in MODELS}
    with args.out.open("x") as file:
        print(json.dumps(choices,sort_keys=True,indent=2), file=file)
    for model, data in choices.items():
        print(model, data["route"], data["sum_ns"],
              [round(x["gram_apply"]/x["factored"],3) for x in data["gram"]])
