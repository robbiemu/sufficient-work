"""Export only numerical summaries of a rejected development run. No model calls."""
from hashlib import sha256
from pathlib import Path
import json
import sys


def digest(p):
    return sha256(p.read_bytes()).hexdigest()


def export(path, number):
    assert path.resolve() == path.absolute() and path.parent==Path("partial")
    assert path.name.startswith("chunks-") and len(path.name)==71
    meta = {}
    for k in ("head","full"):
        for x in ["query"]+[f"{j:02d}" for j in range(16)]:
            name = k+"-"+x
            pointer = json.loads((path/name).read_bytes())
            obj = path/pointer["area"]/"index"
            assert obj.resolve().parent.parent==path.resolve()
            assert digest(obj)==pointer["sha256"]
            idx = json.loads(obj.read_bytes())
            assert idx["name"] == name and path.name == "chunks-"+idx["key"]
            # The index contains timings, scores, shapes and checksums only.
            meta[name] = dict(info=idx["info"],seconds=idx["seconds"],index_sha256=digest(obj))
    ref = Path("receipt")/f"development-{number:02d}.json"
    r = dict(segments=meta,reference=digest(ref),key=path.name[7:],code=digest(Path(__file__)))
    compare(r,ref)
    with (Path("receipt")/f"rejected-{number:02d}.json").open("x") as f:
        json.dump(r,f,sort_keys=True,separators=(",",":"),allow_nan=False)
        f.write("\n")


def compare(item,path):
    assert item["reference"]==digest(path) and item["code"]==digest(Path(__file__))
    ref = json.loads(path.read_bytes())
    segments = item["segments"]
    def delta(x,y):
        return sum(a!=b for a,b in zip(x,y,strict=True)),max(abs(a-b) for a,b in zip(x,y,strict=True))
    scores = {}
    print(ref["subject"],len(segments),"saved score stages")
    for mode in ("full","head"):
        scores[mode] = [v[2] for j in range(16) for v in segments[f"{mode}-{j:02d}"]["info"]["rows"]]
        a = [v[2] for v in ref[mode]["rows"]]
        rank = sorted(range(64),key=lambda i:(-scores[mode][i],i))
        print(mode,"differences, max",delta(a,scores[mode]),"same order",rank==ref[mode]["order"])
    folded = [v for j in range(16) for v in segments[f"full-{j:02d}"]["info"]["folded"]]
    assert folded!=scores["head"]
    print("folded vs direct differences, max",delta(folded,scores["head"]))
    print("saved segment s",f'{sum(x["seconds"] for x in segments.values()):.6f}')


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    if len(sys.argv)==3:
        export(Path(sys.argv[1]),int(sys.argv[2]))
    else:
        t = Path(__file__).resolve().parent
        a = json.loads((t/"cpu-control.json").read_bytes())
        assert a["meta"]["driver"]==digest(t/"check_cpu.py")
        ref = t/"panels/development-01.json"
        assert a["meta"]["reference"]==digest(ref)
        reference = json.loads(ref.read_bytes())["head"]
        for v in a["trials"]:
            assert v["same_query"] and v["norm2"]==reference["query"]["norm2"]
            assert v["same_rows"] and v["rows"]==reference["rows"][:4]
            print("CPU",v["cpu"],"5 matches")
        for p in sorted(t.glob("rejected-*.json")):
            compare(json.loads(p.read_bytes()),t/"panels"/p.name.replace("rejected","development"))
