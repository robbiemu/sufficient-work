"""Compare the emitted bits to the original paid estimator, run separately after issuance."""
import argparse
import importlib.util
import json
from pathlib import Path
import numpy as np


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for n in ("reader", "producer", "archive", "tested_receipt", "output"):
        ap.add_argument(n, type=Path)
    args = ap.parse_args()
    spec = importlib.util.spec_from_file_location("paid", args.reader)
    p = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(p)
    tested = json.loads(args.tested_receipt.read_bytes())
    assert p.prior.digest(args.archive) == tested["versions"][args.archive.name]
    assert p.prior.digest(args.reader) == tested["versions"][args.reader.name]
    assert p.prior.digest(args.producer) == tested["versions"][args.producer.name]
    rows = p.prior.read_json_gz(p.REPO / p.prior.INDEX / "rows/smollm3/pg19-65536/layer_17.json.gz")["rows"]
    with np.load(args.archive, allow_pickle=False) as z:
        q = p.prior.decode(z["q"][[0, -1], :4])
        k, v = z["k"][:, 0].copy(), z["v"][:, 0].copy()
        stages = np.unique((z["query_positions"] + 1 - 64) // p.PAGE * p.PAGE).tolist()
    writer = p.Writer(p.load_producer(args.producer))
    outputs = []
    for end in stages:
        writer.advance(k, v, end)
        for t, row in enumerate(rows):
            m, n = row["m"], row["n"]
            if m != end:
                continue
            keys = p.Keys(p.Reader(writer, q[t]), k[m:n])
            shift, shift_lo, _ = keys.pivot()
            seed = p.ref.seed_for(tuple(row[key] for key in ("model", "workload", "nominal", "layer", "group", "position")), 0)
            levels, first, heavy, out, path, _, _, _ = p.adaptive(keys, v[:n], seed, shift, shift_lo, writer.vmax)
            fp32 = out.astype("<f4")
            groupsha = p.prior.sha(fp32.tobytes())
            actual = tested["queries"][t]
            assert levels.tolist() == actual["stops"]
            assert p.prior.transcript(first, heavy) == actual["transcript"]
            assert groupsha == actual["output_sha256"]
            assert [h.tobytes().hex() for h in fp32] == actual["output_words_little_endian_hex"]
            outputs.append(dict(offset=row["offset"], matches_all_words=fp32.size, executed_levels=len(path), fp32_sha256=groupsha))
    p.prior.save_json(args.output, dict(compared_against=p.prior.digest(args.tested_receipt), source_sha256=p.prior.digest(Path(__file__)), endpoints=outputs))


if __name__ == "__main__":
    main()
