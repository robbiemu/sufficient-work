"""Private worker only. Produce tokenized panels and a separate non-text selection receipt."""
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import time

from night_guard import poll


SOURCES = {"dev": "sciq/data", "easy": "ai2_arc/ARC-Easy",
           "challenge": "ai2_arc/ARC-Challenge", "openbook": "openbookqa/main",
           "hellaswag": "hellaswag/data"}


def digest(s):
    return sha256(s.encode("utf-8")).hexdigest()


def extract(kind, row):
    if kind == "dev":
        options = [row["correct_answer"]] + [row[f"distractor{i}"] for i in range(1, 4)]
        stem, key = row["question"], 0
    elif kind == "hellaswag":
        stem, options, key = row["ctx"], row["endings"], int(row["label"])
    else:
        stem = row["question_stem"] if kind == "openbook" else row["question"]
        options, labels = row["choices"]["text"], row["choices"]["label"]
        if len(set(labels)) != 4 or row["answerKey"] not in labels:
            return
        key = labels.index(row["answerKey"])
    if len(options) != 4 or key not in range(4) or not all([stem, *options]):
        return
    stem = stem.strip()
    options = [s.strip() for s in options]
    if not stem or not all(options) or len(set(options)) != 4:
        return
    return stem, options, key


def fit(parts, count):
    lengths = [len(p) for p in parts]
    assert count >= 5 and min(lengths) > 0
    kept = [1]*5
    todo = min(count, sum(lengths))-5
    while todo > 0:
        for k in (0, 1, 0, 2, 0, 3, 0, 4):
            if todo and kept[k] < lengths[k]:
                kept[k] += 1
                todo -= 1
    return [p[:j] for p, j in zip(parts, kept, strict=True)], sum(lengths)-sum(kept)


def encode(tok, prompt, letter):
    stem, options, key = prompt
    shift = (key-letter) % 4
    choices = options[shift:]+options[:shift]
    assert choices[letter] == options[key]

    def ids(s):
        return tok.encode(s, add_special_tokens=False).ids

    labels = [ids("Q:")] + [ids(f"\n{s}.") for s in "ABCD"]
    cue = ids("\nAnswer:")
    text = [ids(" "+x) for x in (stem, *choices)]
    kept, lost = fit(text, 48 - sum(map(len, labels))-len(cue))
    prefix = [t for mark, p in zip(labels, kept, strict=True) for t in mark+p]+cue
    y = ids(" "+"ABCD"[letter])
    assert len(y) == 1 and 1 <= len(prefix) <= 48
    answer = text[letter+1]
    return dict(prefix=prefix, letter=y, text=answer[:6]), dict(
        n=len(prefix), truncated=lost, label=letter, answer_tokens=len(answer),
        cropped_choice_tie=(len({tuple(s) for s in kept[1:]}) < 4))


def verify():
    checks = json.loads(Path("receipts/public-files.json").read_bytes())
    for name, (size, hexdigest) in checks.items():
        p = Path(name)
        assert p.is_file() and not p.is_symlink() and p.stat().st_size == size
        h = sha256()
        with p.open("rb") as f:
            while block := f.read(1 << 20):
                h.update(block)
                poll()
        assert h.hexdigest() == hexdigest
    assert len(checks) == 15


def make():
    poll(force=True)
    start = time.perf_counter()
    verify()
    from tokenizers import Tokenizer
    import pyarrow as pa
    import pyarrow.parquet as pq
    pa.set_cpu_count(1)
    pa.set_io_thread_count(1)
    tok = Tokenizer.from_file("inputs/checkpoint/tokenizer.json")
    report = {}
    seen_prefix = set()
    seen_prompt = set()
    for kind, dirname in SOURCES.items():
        panels = [[] for _ in range(2 if kind == "dev" else 8)]
        info = [[] for _ in panels]
        for split, n in (("train", 64), ("validation", 4)):
            poll()
            p, = Path("inputs", dirname).glob(split+"-*.parquet")
            dataset = pq.ParquetFile(p).read(use_threads=False)
            total = dataset.num_rows
            order = iter(sorted(range(total), key=lambda i:
                                digest(f"sufficient-work-v1|{kind}|{split}|{i}")))
            tally = Counter()
            for j, panel in enumerate(panels):
                for idx in range(n):
                    for i in order:
                        poll()
                        row = dataset.slice(i, 1).to_pylist()[0]
                        prompt = extract(kind, row)
                        if prompt is None:
                            tally["unusable"] += 1
                            continue
                        full = (prompt[0], tuple(sorted(prompt[1])))
                        if full in seen_prompt:
                            tally["duplicate"] += 1
                            continue
                        rec, meta = encode(tok, prompt, (idx+j) % 4)
                        key = tuple(rec["prefix"])
                        if key in seen_prefix:
                            tally["collision"] += 1
                            continue
                        seen_prefix.add(key)
                        seen_prompt.add(full)
                        tally["chosen"] += 1
                        info[j].append(dict(index=i, **meta))
                        panel.append(rec)
                        break
                    else:
                        raise RuntimeError(f"exhausted {kind} {split} at {j} {idx}")
            report[f"{kind}-{split}"] = dict(total=total, **tally)
            print(kind, split, dict(tally), flush=True)
        for j, (panel, rows) in enumerate(zip(panels, info, strict=True)):
            assert len(panel) == 68
            for group in (rows[:64], rows[64:]):
                assert Counter(z["label"] for z in group) == {a: len(group)//4 for a in range(4)}
            content = json.dumps(panel, separators=(",", ":"), sort_keys=True)
            name = f"{kind}{j}"
            dest = Path("inputs", name+".json")
            if dest.exists():
                assert dest.read_text() == content
            else:
                with dest.open("x") as f:
                    f.write(content)
            report[name] = dict(sha256=digest(content), rows=rows)
    report["elapsed_s"] = time.perf_counter()-start
    with Path("receipts/prepared.json").open("x") as f:
        json.dump(report, f, separators=(",", ":"), sort_keys=True)
        f.write("\n")
    print(len(seen_prefix), "distinct prefixes", round(report["elapsed_s"], 4))


if __name__ == "__main__":
    assert __debug__
    make()
