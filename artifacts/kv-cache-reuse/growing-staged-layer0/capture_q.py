"""Regenerate layer-0 Q with pinned weights and the captured one-token call schedule."""
import argparse
import gzip
import json
from pathlib import Path
import sys

from screen import input_case, setup
import numpy as np


def main(args):
    planes, gf = setup(args.repo)
    sys.path.insert(0, str(args.repo / "artifacts/kv-cache-reuse/generalization"))
    import mlx.core as mx
    from capture import native_inputs, native_words
    from capture_kv_decoder_traces import CHECKPOINT_SHA256, QwenAttentionInputs
    from prepare_kv_decoder_prompts import verify_files

    verify_files(args.checkpoint, CHECKPOINT_SHA256)
    assert mx.is_available(mx.gpu)
    capture_receipt = json.loads(gzip.decompress(
        (args.repo / "artifacts/kv-cache-reuse/growing-layer0/evidence.json.gz").read_bytes()))
    assert mx.device_info()["device_name"] == capture_receipt["native_capture"]["holdout"]["device"]
    mx.set_default_device(mx.gpu)
    model = QwenAttentionInputs(args.checkpoint)
    output = dict(checkpoint_sha256=CHECKPOINT_SHA256, device=mx.device_info()["device_name"], cases={})
    archive = "archive:ruler-niah_multikey_1-seed-40-24576"
    args.output.mkdir(exist_ok=True)
    for name in [archive, *args.cases]:
        tokens, pre, post, v, schedule, prefill, query, hashes = input_case(
            args.repo, args.inputs, args.archives, name, gf)
        assert hashes == capture_receipt["results"][name]["input_file_sha256"]
        cos, sin = model.rotary_factors(len(tokens))
        regenerated = []
        expected = list(range(prefill, len(tokens)))
        assert expected == [start for start, stop, phase in schedule if phase == "decode" and stop == start + 1]
        for position in expected:
            visible = slice(position, position+1)
            embed = model.weights["model.embed_tokens.weight"][mx.array(tokens[visible], dtype=mx.int32)]
            operands = native_inputs(model, embed, "model.layers.0.", cos[visible], sin[visible])
            qwords, prewords, kwords, vwords = native_words(*operands)
            np.testing.assert_array_equal(prewords[0], pre[position])
            np.testing.assert_array_equal(kwords[0], post[position])
            np.testing.assert_array_equal(vwords[0], v[position])
            if query:
                np.testing.assert_array_equal(qwords[0], query[position])
            regenerated.append(qwords[0])
        regenerated = np.asarray(regenerated)
        path = args.output / (name.replace(":", "-") + "-q.npz")
        np.savez(path, positions=np.asarray(expected, dtype="<u4"), q=regenerated)
        output["cases"][name] = dict(calls=len(expected), archived_native_q_verified=bool(query),
                                     q_sha256_le_u16=gf.digest(regenerated),
                                     serialized_sha256=gf.hash_path(path), input_sha256=hashes)
        print(name, output["cases"][name], flush=True)
    (args.output / "queries.json").write_text(json.dumps(output, sort_keys=True, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("repo", "inputs", "archives", "checkpoint", "output"):
        p.add_argument(name, type=Path)
    p.add_argument("cases", nargs="+")
    main(p.parse_args())
