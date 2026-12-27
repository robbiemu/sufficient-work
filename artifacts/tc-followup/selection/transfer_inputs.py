"""Prepare a prospective bank before loading either model. Inputs stay private."""
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
from time import perf_counter

from get_extra import ensure
from night_guard import poll
from prepare import verify, digest

DATA = {"common": "commonsense_qa/data", "quartz": "quartz/data",
        "wiki": "wikitext/wikitext-2-raw-v1", "program": "mbpp/full"}
FOLDER = Path("inputs/other")
RECEIPT = Path("receipts/transfer-inputs.json")


def parse(kind, r, ids):
    if kind == "wiki":
        tokens = ids(r["text"].strip())
        if len(tokens) < 60:
            return
        return {"prefix": tokens[:48], "response": tokens[48:60]}, (48, len(tokens)-48)
    if kind == "program":
        core, reply = r["text"], r["code"]
        begin, end = "Task:", "\nCode:"
    else:
        core, choices, label = r["question"], r["choices"], r["answerKey"]
        if not choices or label not in choices["label"] or choices["label"].count(label) != 1:
            return
        reply = choices["text"][choices["label"].index(label)]
        begin, end = "Question:", "\nAnswer:"
    if not core or not reply or not core.strip() or not reply.strip():
        return
    a, b = ids(begin), ids(end)
    x = ids(" "+core.strip())
    y = ids(" "+reply.strip())
    if not x or not y:
        return
    cap = 48-len(a)-len(b)
    assert cap >= 1
    return {"prefix": a+x[:cap]+b, "response": y[:12]}, (len(a+x+b), len(y))


def record(key):
    p = FOLDER / (key+".json")
    data = p.read_bytes()
    assert sha256(data).hexdigest() == json.loads(RECEIPT.read_bytes())["panels"][key]["sha256"]
    items = json.loads(data)
    assert len(items) == 68
    return items


def main():
    poll(force=True)
    t = perf_counter()
    verify()
    pins = ensure("transfer")
    from tokenizers import Tokenizer
    import pyarrow as pa
    import pyarrow.parquet as pq
    pa.set_cpu_count(1)
    pa.set_io_thread_count(1)
    tok = Tokenizer.from_file("inputs/larger/tokenizer.json")
    tok.no_padding()
    tok.no_truncation()

    def ids(s):
        return tok.encode(s, add_special_tokens=False).ids

    previous = json.loads(Path("receipts/prepared.json").read_bytes())
    seen = set()
    for key, entry in previous.items():
        if not isinstance(entry, dict) or "sha256" not in entry:
            continue
        buf = Path("inputs", key+".json").read_bytes()
        assert sha256(buf).hexdigest() == entry["sha256"]
        for row in json.loads(buf):
            seen.add(tuple(row["prefix"]))
    assert len(seen) == 2312
    FOLDER.mkdir(exist_ok=True)
    receipt = {"files": pins, "panels": {}, "pools": {},
               "script": sha256(Path(__file__).read_bytes()).hexdigest()}
    for kind, sub in DATA.items():
        rows, kept = [[] for _ in range(4)], [[] for _ in range(4)]
        for split, count in (("train", 64), ("validation", 4)):
            poll()
            source, = Path("inputs", sub).glob(split+"-*.parquet")
            table = pq.ParquetFile(source).read(use_threads=False)
            order = iter(sorted(range(table.num_rows), key=lambda i:
                digest(f"sufficient-work-transfer-v1|{kind}|{split}|{i}")))
            tally = Counter()
            for j in range(4):
                for _ in range(count):
                    for i in order:
                        poll()
                        r = table.slice(i, 1).to_pylist()[0]
                        result = parse(kind, r, ids)
                        if not result:
                            tally["unusable"] += 1
                            continue
                        row, (x, y) = result
                        prefix = tuple(row["prefix"])
                        if prefix in seen:
                            tally["collision"] += 1
                            continue
                        seen.add(prefix)
                        n = len(row["response"])
                        assert 0 < len(prefix) <= 48 and 0 < n <= 12
                        rows[j].append(row)
                        kept[j].append(dict(index=i, prefix=len(prefix), response=n,
                                            prefix_cut=x-len(prefix), response_cut=y-n))
                        tally["chosen"] += 1
                        break
                    else:
                        raise ValueError("exhausted "+kind+" "+split)
            receipt["pools"][kind+"-"+split] = dict(total=table.num_rows, **tally)
            print(kind, split, dict(tally), flush=True)
        for j, panel in enumerate(rows):
            key = f"{kind}{j}"
            assert len(panel) == 68
            raw = json.dumps(panel, separators=(",", ":"), sort_keys=True).encode()
            dest = FOLDER / (key+".json")
            if not dest.exists():
                with dest.open("xb") as f:
                    f.write(raw)
            assert dest.read_bytes() == raw
            receipt["panels"][key] = dict(rows=kept[j], sha256=sha256(raw).hexdigest())
    assert len(seen) == 3400
    receipt["elapsed"] = perf_counter()-t
    with RECEIPT.open("x") as f:
        json.dump(receipt, f, separators=(",", ":"), sort_keys=True)
        f.write("\n")
    print("prepared", sha256(RECEIPT.read_bytes()).hexdigest(), receipt["elapsed"], flush=True)


if __name__ == "__main__":
    assert __debug__
    main()
