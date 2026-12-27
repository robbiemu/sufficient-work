"""Tokenize four additional public evaluation panels. Store no prompts with the receipts."""
from hashlib import sha256
import json
from pathlib import Path
from time import perf_counter

from night_guard import poll
import get_extra as get
import prepare
from transfer_inputs import record as prior

ROOT = Path("inputs/prospective")
OUTPUT = Path("receipts/fresh-inputs.json")
KINDS = {"bool":"google/boolq", "math":"openai/gsm8k", "extract":"rajpurkar/squad",
         "same":"nyu-mll/glue"}


def raw(kind):
    assert kind == "fresh"
    z = Path(__file__).with_name("fresh.json").read_bytes()
    assert sha256(z).hexdigest() == "66d099fe38b06315e361aeeb0576bba83c5af65442daf4bba01c98cda969a806"
    pins = json.loads(z)
    assert set(pins) == set(KINDS.values())
    for k, repo in KINDS.items():
        parts = pins[repo]
        for f, (n, digest) in parts["files"].items():
            split = f.split("/")[-1].split("-")[0]
            assert split in ("train", "validation", "test")
            url = "https://huggingface.co/datasets/"+repo+"/resolve/"+parts["revision"]+"/"+f
            yield ROOT/k/(split+".parquet"), url, n, digest


def make(kind, r, tok):
    if kind == "math":
        if "####" not in r["answer"]:
            return
        fields = [r["question"]]
        text = r["answer"].rsplit("####", 1)[1]
        literals = ["Question:", "\nAnswer:"]
    elif kind == "same":
        if r["label"] not in (0,1):
            return
        fields = [r["sentence1"], r["sentence2"]]
        text = "yes" if r["label"] else "no"
        literals = ["A:", "\nB:", "\nSame meaning:"]
    else:
        if kind == "bool":
            if r["answer"] not in (True,False):
                return
            text = "yes" if r["answer"] else "no"
        else:
            if not r["answers"]["text"]:
                return
            text = r["answers"]["text"][0]
        fields = [r["passage" if kind=="bool" else "context"], r["question"]]
        literals = ["Passage:", "\nQuestion:", "\nAnswer:"]
    if not all(s and s.strip() for s in fields+[text]):
        return
    parts = [tok(" "+s.strip()) for s in fields]
    marks = [tok(s) for s in literals]
    cue = marks.pop()
    reply = tok(" "+text.strip())
    n = sum(map(len, parts+marks+[cue]))
    if not reply or any(not seq for seq in parts):
        return
    for _ in range(max(0, n-48)):
        parts[max(range(len(parts)), key=lambda j:len(parts[j]))].pop()
    seq = sum([x+y for x,y in zip(marks,parts)],[])+cue
    assert 1 <= len(seq) <= 48
    return dict(prefix=seq,response=reply[:12]),n,len(reply)


def record(kind):
    raw = (ROOT/(kind+".json")).read_bytes()
    assert sha256(raw).hexdigest() == json.loads(OUTPUT.read_bytes())["panels"][kind]["sha256"]
    rows = json.loads(raw)
    assert len(rows)==68
    return rows


def main():
    t = perf_counter()
    poll(force=True)
    prepare.verify()
    get.items = raw
    files = get.ensure("fresh", True)
    from tokenizers import Tokenizer
    import pyarrow as pa
    import pyarrow.parquet as pq
    pa.set_cpu_count(1)
    pa.set_io_thread_count(1)
    tokenizer = Tokenizer.from_file("inputs/checkpoint/tokenizer.json")
    tokenizer.no_padding()
    tokenizer.no_truncation()
    seen = set()
    for k, entry in json.loads(Path("receipts/prepared.json").read_bytes()).items():
        if isinstance(entry, dict) and "sha256" in entry:
            b = Path("inputs", k+".json").read_bytes()
            assert sha256(b).hexdigest() == entry["sha256"]
            seen.update(tuple(r["prefix"]) for r in json.loads(b))
    for key in json.loads(Path("receipts/transfer-inputs.json").read_bytes())["panels"]:
        seen.update(tuple(r["prefix"]) for r in prior(key))
    assert len(seen)==3400
    panels = {}
    for kind in KINDS:
        rows, meta, counts = [], [], {}
        for split, n in [("train",64), ("test" if kind=="math" else "validation",4)]:
            poll(force=True)
            table = pq.ParquetFile(ROOT/kind/(split+".parquet")).read(use_threads=False)
            def order(i):
                return sha256(f"tc-final-depth-v1|{kind}|{split}|{i}".encode("ascii")).digest()
            chosen = bad = repeat = 0
            for i in sorted(range(table.num_rows), key=order):
                poll()
                src, = table.slice(i, 1).to_pylist()
                item = make(kind, src, lambda s: tokenizer.encode(s, add_special_tokens=False).ids)
                if not item:
                    bad += 1
                    continue
                example, length, y = item
                key = tuple(example["prefix"])
                if key in seen:
                    repeat += 1
                    continue
                seen.add(key)
                meta.append([i, len(key), length-len(key), min(12,y), max(0,y-12)])
                rows.append(example)
                chosen += 1
                if chosen == n:
                    break
            assert chosen == n
            counts[split] = dict(chosen=chosen, invalid=bad, repeat=repeat, total=table.num_rows)
        data = json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
        path = ROOT/(kind+".json")
        if not path.exists():
            with path.open("xb") as f:
                f.write(data)
        assert path.read_bytes()==data
        panels[kind] = dict(counts=counts, rows=meta, sha256=sha256(data).hexdigest(),
                            distinct=len({tuple(z["response"]) for z in rows}))
        print(kind, panels[kind]["distinct"], counts, flush=True)
    assert len(seen)==3672
    obj = dict(files=files, panels=panels, elapsed=perf_counter()-t)
    with OUTPUT.open("x") as f:
        json.dump(obj, f, sort_keys=True, separators=(",", ":"))
        f.write("\n")
    print(OUTPUT.name, sha256(OUTPUT.read_bytes()).hexdigest())


if __name__ == "__main__":
    assert __debug__
    main()
