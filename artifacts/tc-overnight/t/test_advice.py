"""Exercise only synthetic completed private journals. No model or system changes."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from night_advice import advise

with TemporaryDirectory() as temp:
    root=Path(temp).resolve()
    key="7"*64
    f=root/("chunks-"+key)
    f.mkdir(mode=0o700)
    rec=dict(stage="final",idx=3,chunks=dict(key=key),retention=dict(kept=True,bytes=32*17))
    expected=set()
    for i in range(16):
        folder=f/("slice-"+str(i))
        folder.mkdir()
        (f/f"full-{i:02d}").write_text(json.dumps(dict(area=folder.name)))
        for name in ["factors","others.npz"]:
            path=folder/name
            path.write_bytes(bytes([i])*17)
            expected.add(path)
    before={p:p.read_bytes() for p in expected}
    seen=[]
    advise(rec,root,lambda x:seen.append(Path(x.name)))
    assert len(seen)==32 and set(seen)==expected
    assert all(p.read_bytes()==b for p,b in before.items())
    for item in ("../partial", "slice-0", "unregistered",str(root)):
        (f/"full-15").write_text(json.dumps(dict(area=item)))
        try:
            advise(rec,root,lambda x:seen.append(Path(x.name)))
        except AssertionError:
            assert len(seen)==32
        else:
            raise RuntimeError("accepted malformed input")
    advise(dict(rec,retention=dict(kept=False)),root,lambda x:seen.append(Path(x.name)))
    assert len(seen)==32
    print("32 exact paths, 4 refusals, unchanged contents and a skipped tape")
