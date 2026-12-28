"""Small boundary checks for the driver used in the fixed-header sweep."""
from copy import deepcopy
from fractions import Fraction as F
from pathlib import Path
import runpy
import brackets as job
import interval as c

HERE=Path(__file__).resolve().parent


def must_reject(f):
    try:
        f()
    except AssertionError:
        return
    raise RuntimeError("altered fields passed")


def main():
    audit=runpy.run_path(str(HERE.parent/"reviews"/"interval"/"check.py"))
    sample=audit["sample"]
    target,meta,gram=sample((32,0),(32,0))
    case=meta["tests"][0]
    q,x=[0]*128,[0]*128
    q[0]=1
    x[0]=x[32]=7
    x[96]=1
    trial=dict(price=c.UNIT//2,Q=[3,q],X=[0,x])
    result=job.verify(gram,case,trial)
    audit["compare_direct"](target,case,trial,result)
    assert F(result["upper"])==F(2861,16384) and result["resolved"]=="yes" and result["eta"] is None
    print("upper without dual",result)
    for scale in (0,112,200):
        _,meta,gram=sample((32,0),(32,0),scale)
        saved=job.cases(meta,gram)
        job.cases(meta,gram,saved)
        job.cases(meta,gram,saved,exact_only=True)
        decisions=[z["cert"]["resolved"] for z in saved]
        print("binary power",scale,decisions)
        assert decisions==(["unavailable"]*6 if scale==200 else ["yes"]*6)
    _,meta,gram=sample((25,0),(7,24))
    saved=job.cases(meta,gram)
    for field in ("price","relative","rank","evaluations","losses","equal"):
        change=deepcopy(saved)
        if field in ("losses","equal"):
            change[0]["numeric"][field][0]=-3
        else:
            change[0]["numeric"][field]=-3
        must_reject(lambda:job.cases(meta,gram,change))
    change=deepcopy(saved)
    change[0]["cert"]["upper"]="-3"
    must_reject(lambda:job.cases(meta,gram,change,exact_only=True))
    meta2=deepcopy(meta)
    meta2["tests"][0].update(word=0)
    must_reject(lambda:job.cases(meta2,gram))
    print("six altered numeric fields, one bound and one header rejected")
    if (HERE/"lattice-gram"/"gram-00.json.gz").is_file():
        data,a=job.transport.load(HERE/"clipping"/"layer-00.json.gz")
        exact,_=job.transport.load(HERE/"lattice-gram"/"gram-00.json.gz")
        assert a==exact["pin"]
        for k in ("k_proj","down_proj"):
            saved=job.cases(data["rows"][k]["lattice"],exact["data"][k])
            assert all(z["cert"]["tight"] for z in saved)
            print(k,[z["cert"]["resolved"] for z in saved])


if __name__=="__main__":
    main()
