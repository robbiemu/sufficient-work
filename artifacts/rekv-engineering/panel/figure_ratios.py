"""Check the paper's matched timing figure. Pass --write to regenerate its rows."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
from statistics import median

from verify import check_layer_agreement, read_receipt, verify


HERE = Path(__file__).resolve().parent
PAPER = HERE.parents[2] / "drafts/rekv-certified-compact-attention.tex"
BEGIN = "% BEGIN MATCHED RATIOS\n"
END = "% END MATCHED RATIOS\n"


def load_cases():
    protocol = json.loads((HERE / "protocol.json").read_bytes())
    raw = (HERE / "pins/manifest.json").read_bytes()
    if sha256(raw).hexdigest() != protocol["capture_manifest_sha256"]:
        raise ValueError("unexpected capture manifest")
    manifest = json.loads(raw)

    def read(name):
        path = HERE / "results" / f"heldout-{name}.jsonl.gz"
        receipt = read_receipt(path)
        verify(path, manifest, protocol, name == "layers", receipt=receipt)
        return receipt[1]

    groups, layers = read("groups"), read("layers")
    check_layer_agreement(groups, layers, protocol["kv_groups"])

    def key(row):
        return row["prompt"], row["layer"], row["offset"]

    by_group = {(key(g), g["group"]): g for g in groups}
    return [(by_group[key(layer), 0], by_group[key(layer), 1], layer)
            for layer in sorted(layers, key=key)]


def ratio(row, mode, control):
    times = row["latency"][mode]
    return median(f / c for f, c in zip(times["fixed"]["wall_us"], times[control]["wall_us"]))


def figure_rows(cases):
    rows = []
    for i, case in enumerate(cases):
        prompt, layer, offset = (case[2][k] for k in ("prompt", "layer", "offset"))
        if i % 4 == 0:
            rows.append(f"  % {prompt}")
        if (layer, offset) != [(0, 0), (0, 36), (27, 0), (27, 36)][i % 4]:
            raise ValueError(f"unexpected case order at {prompt}")
        values = [ratio(r, mode, "packed_fused")
                  for mode in ("warm", "after_scrub") for r in case]
        args = "".join("{" + format(r, ".6f") + "}" for r in values)
        rows.append(f"  \\matchedcase{{{i}}}" + args)
    return "\n".join(rows) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    cases = load_cases()
    for control in ("packed_fused", "split_raw"):
        for mode in ("warm", "after_scrub"):
            triples = [tuple(ratio(r, mode, control) for r in case) for case in cases]
            groups = sum((a < 1) + (b < 1) for a, b, _ in triples)
            layers = sum(c < 1 for _, _, c in triples)
            reversals = sum(min(a, b) > 1 > c for a, b, c in triples)
            print(f"{control} {mode}: {groups}/64 isolated wins, {layers}/32 joint wins, "
                  f"{reversals}/32 losses on both isolated groups reversed")
    source = PAPER.read_text(encoding="utf-8")
    before, tail = source.split(BEGIN)
    existing, after = tail.split(END)
    generated = figure_rows(cases)
    if generated != existing:
        if not args.write:
            raise SystemExit("Figure differs from archived timings. Regenerate with --write.")
        PAPER.write_text(before + BEGIN + generated + END + after, encoding="utf-8")
    print("Matched figure is up to date.")


if __name__ == "__main__":
    main()
