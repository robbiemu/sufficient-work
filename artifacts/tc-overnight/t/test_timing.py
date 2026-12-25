"""Standalone receipt replay with synthetic clocks and planned interruptions."""
from copy import deepcopy
import json
import tempfile
from pathlib import Path
from unittest.mock import patch

import night_deploy as live
import timing
from selection import setup, file, read, digest, HERE
from test_deploy import strict_mock


def fixture(draws,rot,i,name):
    ref = read(file("audit",i))
    task = draws["audit"][i]
    pilot = draws["pilots"][task]
    h,f=([r[2] for r in ref[k]["rows"]] for k in ("head","full"))
    with strict_mock(h,f):
        r=live.run(None,None,pilot,name)
    valid=live.validate(r,ref,pilot)
    requested,calls,_=timing.plan(name,pilot,h,r["using"]=="head")
    for k in requested:
        r["queries"][k]=dict(wall=1.,count=1,norm2=ref[k]["query"]["norm2"])
    for seq,(k,ids) in zip(r["log"],calls,strict=True):
        for j,b in enumerate(seq["blocks"]):
            b.update(wall=0.5,audit=0.01,scored=ids[j*4:j*4+4])
    meta=dict(ref["run"],rotation=rot,first=0,through=8,setup_s=2.,
              driver=digest(HERE/"night_deploy.py"),extra=digest(HERE/"night_extra.py"))
    r.update(subject=task,idx=i,panel=digest(file("audit",i)),run=meta,validation=valid,
             decision_s=40.,encode_s=1.,elapsed_s=41.,select_ids_s=0.01,check_s=0.05,peak_kib=2500000)
    return r


def test(root):
    d=setup()
    for rot in range(3):
        for i in range(8):
            assert timing.schedule(rot,i)==live.turn(i,rot)
            for method in live.METHODS:
                if rot==2 and i>=3:
                    break
                r=fixture(d,rot,i,method)
                timing.path(rot,i,method).write_text(json.dumps(r))
    out=timing.study()
    assert out["rotations"]==[0,1] and out["receipts"]==114 and out["setup_total_s"]==6.
    for name in live.METHODS:
        agg=out["methods"][name]
        assert agg["n"]==16 and agg["elapsed"]==16*41
        assert agg["comparison"]["full"]["total_ratio"]==1.
    p=timing.path(0,0,"uniform")
    base=timing.read(p)
    def variants():
        for k,v in (("panel","abc"),("elapsed_s",40.5),("gate",None)):
            z=deepcopy(base)
            z[k]=v
            yield z
        for k,v in (("validation","same_order"),("run","driver"),("queries","full"),
                    ("physical","head"),("head",next(iter(base["head"])))):
            z=deepcopy(base)
            z[k][v]=None
            yield z
        z=deepcopy(base)
        z["log"][0]["blocks"][0]["scored"].reverse()
        yield z
    failed=0
    for z in variants():
        p.write_text(json.dumps(z))
        try:
            timing.study()
        except (AssertionError,TypeError):
            failed+=1
        else:
            raise AssertionError("changed receipt accepted")
    print("114 synthetic timing records, two full rotations, 18 partial records excluded from pairs")
    print(failed,"invalid receipts rejected")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    with tempfile.TemporaryDirectory() as tmp, patch.object(timing,"TIMING",Path(tmp)):
        test(Path(tmp))
