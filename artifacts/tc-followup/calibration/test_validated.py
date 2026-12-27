"""Regression for missing trial receipts and partial numerical arrays."""
from copy import deepcopy
from pathlib import Path
import runpy
from test_brackets import must_reject
import validated as v


def main():
    here=Path(__file__).resolve().parent
    sample=runpy.run_path(str(here.parent/"reviews"/"interval"/"check.py"))["sample"]
    for a,b in [((25,0),(7,24)),((256,0),(1,0)),((1,0),(256,0))]:
        _,meta,gram=sample(a,b)
        cases=v.job.es.check(meta)
        trials=v.job.cases(meta,gram)
        v.schema(trials,cases)
        for value in (None,{},[None]*6,trials[:-1]):
            must_reject(lambda:v.schema(value,cases))
        for index in range(6):
            fail=deepcopy(trials)
            fail[index]=None
            must_reject(lambda:v.schema(fail,cases))
        for key in ("losses","ratios","equal"):
            fail=deepcopy(trials)
            fail[4]["numeric"][key].pop()
            must_reject(lambda:v.schema(fail,cases))
        print("passed schema and 13 malformed cases at prices",[z["numeric"]["price"] for z in trials])


if __name__=="__main__":
    main()
