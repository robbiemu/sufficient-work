"""Exercise all supplemental report parsers on the small dense review fixture."""
from contextlib import redirect_stdout
from copy import deepcopy
import io
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from unittest.mock import patch

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"reviews"/"four"))

import check as fixture
import torch
import four_report as four
import layer_report as layers
import mix_report as mix
import night_mixture as experiment
import provenance


def run():
    torch.set_num_threads(1)
    torch.set_num_interop_threads(1)
    torch.manual_seed(20261224)
    with (TemporaryDirectory() as tmp,patch.object(fixture.data,"PAD",0),
          patch.object(fixture.data,"LIMIT",5)):
        root=Path(tmp).resolve()
        rows=fixture.fixture()
        m=fixture.Tiny().eval().requires_grad_(False)
        independent=fixture.dense(m,rows)
        with redirect_stdout(io.StringIO()):
            p,q=fixture.stage(root,m,rows,independent,fixture.layers)
        meta=dict(threads=1,guard_sha256="test",data_sha256="test",
                  num_params=2130,torch="test",transformers="test")
        p["run"].update(meta)
        q["run"].update(meta)
        # The tiny driver skips the pinned model loader and runs on macOS or Linux.
        q["peak_kib"]=1024
        result=provenance.provenance(0,p)
        assert result["earlier"]==43
        stats=layers.profile(p)
        assert stats["same_head"] and stats["same_full"] and len(stats["solo"])==26
        checked=dict(task=p["subject"],sha256=q["canonical"],seconds=dict(combined=5.))
        z=four.trial(q,p,0,checked)
        for k in four.CONTROLS:
            assert four.summarize([z],k)["trace"]["n"]==1
        print("Four controls, two schedules, 26 group checks and original query pins passed")
        with (patch.object(experiment,"poll"),patch.object(experiment,"encode",lambda x,*a:x)):
            name=p["subject"]
            a=experiment.subject(m,dict(panels={name:rows}),None,p["run"],name)
        mr=dict(p["run"],driver=mix.digest(HERE/"night_mixture.py"),
                scorer=mix.digest(HERE/"night_score.py"),decisions=mix.digest(HERE/"mixture.py"))
        a.update(peak_kib=1024,stage="final",idx=0,pos=0,run=mr)
        a=json.loads(json.dumps(a))
        item=mix.trial(a,p,"final",0,name,0)
        assert item["valid"] and mix.summary([item])["probes"]==9
        print("Two endpoint batches and direct signed-square ranks agree")
        for tag in ("primary","supplement","mixture"):
            try:
                if tag=="primary":
                    bad=deepcopy(p)
                    bad["full"]["samples"][4]["components"][0][0][4]+=1000
                    provenance.provenance(0,bad)
                if tag=="supplement":
                    bad=deepcopy(q)
                    bad["parts"][4][6][3]+=2
                    four.trial(bad,p,0,checked)
                if tag=="mixture":
                    bad=deepcopy(a)
                    bad["ids"].reverse()
                    mix.trial(bad,p,"final",0,name,0)
            except AssertionError:
                pass
            else:
                raise AssertionError(tag+" corruption undetected")
        print("Three corrupted records rejected")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    run()
