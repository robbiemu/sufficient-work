"""Independently enclose selected BF16 returns on the live full-model path."""

import argparse
import json
from pathlib import Path

import numpy as np
import torch
from torch.nn.attention import SDPBackend, sdpa_kernel

from decode import BACKEND, DecoderStep, load_model, prefill, read_tokens, sha_file
from dense import checked_dense


LAYERS = (0, 8, 13, 27)


def words(tensor):
    return tensor.cpu().contiguous().view(torch.int16).numpy().view(np.uint16)


def probe(layer, size):
    actual_step = layer.step
    saved = torch.empty((size, 12, 1, 128), device="cuda", dtype=torch.bfloat16)

    def record(q, k, v, position, graphed):
        saved.copy_(q)
        return actual_step(q, k, v, position, graphed)

    layer.step = record
    return saved


def audit_one(decoder, arm, batch, args):
    begin = args.prefix - args.warmup
    stop = args.prefix + 129
    model, cache, tokens = decoder
    runner = DecoderStep(model, cache, stop, arm, False, None, "raw_split")
    queries = {index: probe(runner.layers[index], batch) for index in LAYERS}
    groups = {(index, g): (runner.layers[index].groups[g], queries[index][g // 2, (g % 2)*6:(g % 2+1)*6, 0])
              for index in LAYERS for g in range(2 * batch)}
    next_boundary = args.prefix + 1
    audit_rows = {key: {(next_boundary + group.promotion_delay - 1),
                        next_boundary + group.promotion_delay,
                        next_boundary + group.promotion_delay + 1}
                  for key, (group, _) in groups.items()}
    positions = torch.arange(begin, stop, dtype=torch.int64, device="cuda")
    model.config._attn_implementation = BACKEND
    replay = runner.capture(tokens[:, begin:begin+1], positions[0], begin)
    for i, row in enumerate(range(begin, stop)):
        replay(tokens[:, row:row+1].contiguous(), positions[i])
        n = row + 1
        for (layer, group_index), (group, query) in groups.items():
            if n not in audit_rows[layer, group_index]:
                continue
            if group.cursor.item() != n:
                raise ArithmeticError("protected cache cursor differs from the actual decoder step")
            _, upper = checked_dense(*map(words, (query, group.k[:n], group.v[:n], group.out)))
            pressures = group.pressure.cpu().numpy()
            if not np.all((0 <= upper) & (upper <= pressures) & (pressures <= 0.04999999701976776)):
                raise ArithmeticError("directed audit exceeds the device certificate")
            print(json.dumps({"arm": arm, "layer": layer, "group_index": group_index, "rows": n,
                              "promote_delay": group.promotion_delay,
                              "restored": int((group.selected >= 0).sum()),
                              "fallback_heads": int(group.need.sum()),
                              "upper": upper.tolist(), "pressure": pressures.tolist()},
                             allow_nan=False), flush=True)
    torch.cuda.synchronize()
    for layer in model.model.layers:
        del layer.self_attn.rekv_step


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("checkpoint", type=Path)
    parser.add_argument("capture", type=Path)
    parser.add_argument("--prompt", nargs="+", required=True)
    parser.add_argument("--prefix", type=int, default=31615)
    parser.add_argument("--warmup", type=int, default=8)
    args = parser.parse_args()
    if ((args.prefix + 1) % 128 or not 0 < args.warmup < args.prefix
            or args.prefix + 129 > 32768 or len(args.prompt) != 2):
        parser.error("use two requests starting one row before a 128-row boundary")
    model = load_model(args.checkpoint)
    with torch.inference_mode(), sdpa_kernel(SDPBackend.FLASH_ATTENTION):
        tokens = read_tokens(args.capture, args.prompt, args.prefix + 129)
        cache, _ = prefill(model, tokens, args.prefix - args.warmup)
        print(json.dumps({"run": {"manifest": sha_file(args.capture / "manifest.json"),
                                  "prompts": args.prompt, "prefix": args.prefix,
                                  "layers": LAYERS, "torch": torch.__version__}}),
              flush=True)
        for arm in ("compact", "compact_stagger"):
            audit_one((model, cache, tokens), arm, len(args.prompt), args)


if __name__ == "__main__":
    main()
