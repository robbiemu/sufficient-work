"""Guarded worker replay using local pinned inputs. Emit counts and row positions only."""
import argparse
from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys


SOURCES = {"dev": "sciq/data", "easy": "ai2_arc/ARC-Easy", "challenge": "ai2_arc/ARC-Challenge",
           "openbook": "openbookqa/main", "hellaswag": "hellaswag/data"}


def extract(kind, row):
    if kind == "dev":
        stem = row["question"]
        choices = [row["correct_answer"], *(row["distractor"+str(i)] for i in (1, 2, 3))]
        key = 0
    elif kind == "hellaswag":
        stem, choices, key = row["ctx"], row["endings"], int(row["label"])
    else:
        stem = row["question_stem" if kind == "openbook" else "question"]
        choices, letters = row["choices"]["text"], row["choices"]["label"]
        if len(set(letters)) != 4 or row["answerKey"] not in letters:
            return None
        key = letters.index(row["answerKey"])
    stem, choices = stem.strip(), [s.strip() for s in choices]
    if not stem or len(choices) != 4 or len(set(choices)) != 4 or not all(choices) or key not in range(4):
        return None
    return stem, choices, key


def encode(tokenize, words, label, markers, cue):
    stem, choices, correct = words
    original_answer = tokenize(" " + choices[correct])
    displayed = [choices[(correct - label + j) % 4] for j in range(4)]
    fields = [tokenize(" " + s) for s in [stem, *displayed]]
    assert fields[label+1] == original_answer and all(fields)
    size = 48 - sum(map(len, markers)) - len(cue)
    # Assign every token after the first a turn on the common eight-slot cycle.
    # Sorting once gives the prefix assigned by skipping exhausted fields.
    turns = ((0, 2, 4, 6), (1,), (3,), (5,), (7,))
    offered = []
    for i, seq in enumerate(fields):
        for t in range(len(seq)-1):
            cycle, pos = divmod(t, len(turns[i]))
            offered.append((8*cycle+turns[i][pos], i))
    added = Counter(i for _, i in sorted(offered)[:size-5])
    kept = [s[:1+added[i]] for i, s in enumerate(fields)]
    prefix = [x for i in range(5) for x in markers[i]+kept[i]] + cue
    letter = tokenize(" " + "ABCD"[label])
    assert len(letter) == 1 and len(prefix) <= 48
    return (dict(prefix=prefix, letter=letter, text=original_answer[:6]),
            dict(n=len(prefix), truncated=sum(map(len, fields))-sum(map(len, kept)),
                 answer_tokens=len(original_answer), label=label,
                 cropped_choice_tie=len(set(tuple(s) for s in kept[1:])) < 4))


def prepare(ft, meta):
    from tokenizers import Tokenizer
    import pyarrow as pa
    import pyarrow.parquet as pq
    from night_guard import poll

    pa.set_cpu_count(1)
    pa.set_io_thread_count(1)
    tokenizer = Tokenizer.from_file("inputs/checkpoint/tokenizer.json")

    def tokenize(s):
        return tokenizer.encode(s, add_special_tokens=False).ids

    markers = [tokenize("Q:")] + [tokenize("\n"+c+".") for c in "ABCD"]
    cue = tokenize("\nAnswer:")
    prompts, prefixes = set(), set()
    examples = {}
    pairs = 0
    for kind, source in SOURCES.items():
        n = 2 if kind == "dev" else 8
        private = [ft.panel(kind+str(i)) for i in range(n)]
        for split, slots in (("train", range(64)), ("validation", range(64, 68))):
            raw, = Path("inputs", source).glob(split+"-*.parquet")
            source_data = pq.read_table(raw, use_threads=False)
            count = source_data.num_rows
            index = iter(sorted(range(count), key=lambda j:
                                sha256(f"sufficient-work-v1|{kind}|{split}|{j}".encode()).digest()))
            tally = Counter()
            for panel in range(n):
                tag = kind+str(panel)
                for pos in slots:
                    poll()
                    label = (panel+pos) % 4
                    while True:
                        j = next(index)
                        row = extract(kind, source_data.slice(j, 1).to_pylist()[0])
                        if row is None:
                            tally["unusable"] += 1
                            continue
                        identity = (row[0], tuple(sorted(row[1])))
                        if identity in prompts:
                            tally["duplicate"] += 1
                            continue
                        tokens, report = encode(tokenize, row, label, markers, cue)
                        prefix = tuple(tokens["prefix"])
                        if prefix in prefixes:
                            tally["collision"] += 1
                            continue
                        prefixes.add(prefix)
                        prompts.add(identity)
                        tally["chosen"] += 1
                        break
                    assert tokens == private[panel][pos], (tag, pos, "tokens")
                    assert dict(index=j, **report) == meta[tag]["rows"][pos], (tag, pos, "metadata")
                    for loss, width in (("text", 6), ("letter", 1)):
                        ids, ix, labels = ft.inputs(tokens, loss)
                        answers = tokens[loss]
                        seq = tokens["prefix"] + answers[:-1]
                        assert ids[0].tolist() == seq + [0]*(47+width-len(seq))
                        assert ix.tolist() == list(range(len(prefix)-1, len(prefix)-1+width))
                        assert labels.tolist() == answers + [-100]*(width-len(answers))
                        pairs += 1
                    short = tag == "openbook0" and len(prefix) < 48 and 1 < len(tokens["text"]) < 6
                    long = tag == "hellaswag0" and report["cropped_choice_tie"] and len(tokens["text"]) == 6
                    if short or long:
                        examples.setdefault(tag, (pos, tokens))
            assert dict(total=count, **tally) == meta[f"{kind}-{split}"]
    assert set(examples) == {"openbook0", "hellaswag0"}
    print("raw replay", len(prompts), "unique uncut prompts,", len(prefixes),
          "unique retained prefixes,", pairs, "scorer input/label/position triples")
    return examples


def causal(ft, model, examples, gram_dir):
    torch = ft.torch
    trials = padded = losses = 0
    worst = 0.
    with torch.inference_mode():
        for tag, (row, inputs) in examples.items():
            for loss in ("letter", "text"):
                ids, positions, answers = ft.inputs(inputs, loss)
                active = int((answers != -100).sum())
                end = int(positions[active-1])
                h = model.gpt_neox(input_ids=ids, use_cache=False).last_hidden_state
                emb = model.gpt_neox.embed_in(ids)
                second = model.gpt_neox(inputs_embeds=emb, use_cache=False).last_hidden_state
                assert torch.equal(h, second), (tag, row, loss, "ID/embedding path")
                logits = model.lm_head(h[0].index_select(0, positions))
                ce = ft.F.cross_entropy(logits, answers, ignore_index=-100, reduction="mean")
                with gzip.open(gram_dir / f"{tag}-{loss}.json.gz", "rt") as stream:
                    reference = json.load(stream)["losses"][row]
                assert float(ce) == reference, (tag, row, loss, "archived loss")
                token_losses = -torch.log_softmax(logits[:active], dim=-1)[torch.arange(active), answers[:active]]
                token_error = abs(float(token_losses.double().mean()) - reference)
                assert token_error <= 2e-6 * max(1., abs(reference))
                worst = max(worst, token_error)
                mask = (torch.arange(ids.shape[1]) <= end).long().unsqueeze(0)
                masked = model.gpt_neox(input_ids=ids, attention_mask=mask, use_cache=False).last_hidden_state
                assert torch.equal(masked[:, :end+1], h[:, :end+1]), (tag, row, loss, "explicit mask")
                padded += int(end+1 < ids.shape[1])
                for boundary in sorted({int(positions[0]), end}):
                    if boundary + 1 == ids.shape[1]:
                        continue
                    changed = ids.clone()
                    changed[:, boundary+1:] = (ids[:, boundary+1:] + 17) % model.config.vocab_size
                    other = model.gpt_neox(input_ids=changed, use_cache=False).last_hidden_state
                    assert torch.equal(h[:, :boundary+1], other[:, :boundary+1]), (tag, row, loss, "causality")
                    assert not torch.equal(h[:, boundary+1:], other[:, boundary+1:]), (tag, row, loss, "control")
                    trials += 1
                losses += 1
                print("forward", tag, row, loss, "prefix/targets", len(inputs["prefix"]), active)
    print("forward replay", losses, "matching archived losses,", padded, "right-padded rows,",
          trials, "suffix perturbations, max absolute mean-loss error", format(worst, ".3g"))
    assert trials >= 4 and padded >= 2


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--collector-dir", type=Path, required=True)
    p.add_argument("--grams", type=Path, default=Path("receipts/selection"))
    args = p.parse_args()
    for name, digest in (("features.py", "6b64f038075002bb65a0b6d67236053383ccd75d44ff36f8f867126ed9633a75"),
                         ("prepare.py", "cf9f156828c4d325d6cc795d3999e103e8711cf58376ee7448afa7adf2d939f4")):
        assert sha256((args.collector_dir/name).read_bytes()).hexdigest() == digest
    sys.path.insert(0, str(args.collector_dir.resolve()))
    from night_guard import poll
    poll(force=True)
    import features as ft
    raw = Path("receipts/prepared.json").read_bytes()
    assert sha256(raw).hexdigest() == "f83eccb5b953818ded582f0e698d56992ef40f9c9a26c27ca461fde8e51c28e4"
    assert sha256(Path("receipts/public-files.json").read_bytes()).hexdigest() == (
        "b19912071293db8c5d65160302516b5e6bdc5686a83f7b32adee9bf68ad4ecd9")
    model = ft.checkpoint()
    examples = prepare(ft, json.loads(raw))
    poll(force=True)
    causal(ft, model, examples, args.grams)
    poll(force=True)
    print("PASS independent public-row preparation and causal forward controls")


if __name__ == "__main__":
    assert __debug__
    main()
