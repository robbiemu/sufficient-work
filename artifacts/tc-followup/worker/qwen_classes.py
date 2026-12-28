"""Check equality partitions of cropped inputs, labels and measured vectors."""
from hashlib import sha256
import json
from pathlib import Path

from recover_qwen import setup, nd, PANEL, poll
from repeated import classes, positive, rays


def main():
    _,rows,_,_=setup()
    data=json.loads(PANEL.read_bytes())["panels"]
    result=[]
    for j,(subject,x) in enumerate(rows.items()):
        poll()
        z,g,digest=rays.read(Path(f"receipts/qwen/final-{j:02}.json.gz"))
        assert z["idx"]==j and z["subject"]==subject
        raw=data[subject][4:]+data[subject][:4]
        source=[(r["question"].strip(),*(c.strip() for c in r["choices"])) for r in raw]
        uncut=classes([(*v,r["answer"]) for v,r in zip(source,raw)])
        prompts=classes([t[0] for t in x])
        labelled=classes([(tuple(t[0]),t[1]) for t in x])
        head=classes(positive(g[0])[0])
        full=classes(positive(g.sum(0))[0])
        assert full==head==labelled
        record=dict(idx=j,sha256=digest,source_prompts=len(classes(source)),
                    source_labelled=len(uncut),retained_prompts=len(prompts),
                    retained_labelled=len(labelled),cropped=sum(t[2]>nd.LIMIT for t in x),
                    repeated=[a for a in labelled if len(a)>1])
        result.append(record)
        if len(labelled)<68:
            print(j,record["source_prompts"],len(uncut),len(prompts),len(labelled))
    path=Path("receipts/qwen-classes.json")
    wire=(json.dumps(result,sort_keys=True,separators=(",",":"))+"\n").encode()
    with path.open("xb") as f:
        f.write(wire)
    print("input checks",len(result),sha256(wire).hexdigest())


if __name__=="__main__":
    assert __debug__
    main()
