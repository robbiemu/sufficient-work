"""Development-only aggregate check against all explicit pairwise factor contractions."""
from pathlib import Path
from time import perf_counter
import argparse
import resource

import torch

from night_data import prepare, load_model, encode, digest, dump
from night_guard import poll
from night_score import evaluate
from night_direction import Tape


def main():
    p = argparse.ArgumentParser()
    p.add_argument("output", type=Path)
    p.add_argument("--subject", default="machine_learning")
    a = p.parse_args()
    root, data, draws, code, meta = prepare("data/panels.json", "scripts/draws.json")
    assert a.subject in draws["development"]
    rows = encode(data["panels"][a.subject][4:12], code, meta["label_ids"])
    meta.update(subject=a.subject, driver=digest(__file__),
                scorer=digest(Path(__file__).with_name("night_score.py")),
                tape=digest(Path(__file__).with_name("night_direction.py")))
    model = load_model(root, meta)
    poll(force=True)
    with Tape(24) as tape:
        start = perf_counter()
        batch = [evaluate(model, rows[i:i+4], True)[0] for i in (0, 4)]
        grams = []
        for b in batch:
            tape.store(b)
            for j in range(4):
                q = b.one(j)
                parts = torch.cat([x.parts(q) for x in batch], 0)
                grams.append(torch.cat([parts[:, :4].sum(1, keepdim=True), parts[:, 4:]], 1))
                del q
        del batch, b
        grams = torch.stack(grams, 1).permute(2, 0, 1)
        pre = perf_counter()
        left, right = [0, 1, 3], [0, 2, 4]
        masks = torch.zeros(3, 8, dtype=torch.float64)
        masks[0, :] = 1/8
        masks[1, left] = masks[2, right] = 1/3
        result = tape.finish(model, left, right)
        actual = torch.tensor(result["parts"], dtype=torch.float64)
        expected = masks @ grams @ masks.T
        delta = (actual-expected).abs()
        err = (delta / expected.abs().clamp(min=1e-7)).max().item()
        assert torch.allclose(actual, expected, rtol=3e-8, atol=5e-8)
        meta.update(result=result, pair_parts=grams.tolist(), left=left, right=right,
                    max_abs=delta.max().item(), max_scaled=err, preliminary_s=pre-start,
                    peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        print(a.subject, "error", err, "centered, raw", result["centered"], result["raw"])
        print("timing", meta["preliminary_s"], result["finish_s"], "peak KiB", meta["peak_kib"])
    dump(a.output, meta)
    print(digest(a.output))


if __name__ == "__main__":
    main()
