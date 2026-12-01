#!/usr/bin/env python3
"""Test how many real greedy tokens are eligible for fixed layer-zero query anchors."""

import argparse
from collections import Counter, defaultdict
from hashlib import sha256
import importlib.metadata
import json
from pathlib import Path

import mlx.core as mx
import numpy as np

from capture_kv_decoder_traces import CHECKPOINT_SHA256, LAYERS, SCALE, QwenAttentionInputs
from kv_trace_provenance import cohort_manifest
from prepare_kv_decoder_prompts import MODEL_ID, MODEL_REVISION, verify_files


ARTIFACTS = Path(__file__).resolve().parents[1] / "artifacts"
FIXED_TOKENS = (279, 3897, 1467, 374)


def logits(model, x):
    x = model.rms_norm(x[-1:], "model.norm")
    return x @ model.weights["model.embed_tokens.weight"].T


def inference(model, ids, maximum, *, use_cache=True):
    longest = len(ids) + maximum
    cos, sin = model.rotary_factors(longest)
    current = mx.array(ids, dtype=mx.int32)
    cache = {}
    visible = len(ids)
    result = []
    for step in range(maximum):
        rotary = slice(visible-current.size, visible)
        x = model.weights["model.embed_tokens.weight"][current]
        for i in range(LAYERS):
            p = f"model.layers.{i}."
            q, k, v = model.attention_inputs(x, p, cos[rotary], sin[rotary])
            if use_cache and i in cache:
                kh, vh = cache[i]
                k, v = mx.concatenate((kh, k), axis=2), mx.concatenate((vh, v), axis=2)
            x = model.next_hidden(x, p, q, k, v)
            mx.eval(k, v, x)
            if use_cache:
                cache[i] = k, v
        word = int(mx.argmax(logits(model, x), axis=-1).item())
        result.append(word)
        if word == model.config["eos_token_id"]:
            break
        local = np.array([word], dtype=np.int32)
        if use_cache:
            current = mx.array(local)
        else:
            current = mx.concatenate((current, mx.array(local)))
        visible += 1
    return result


def panel(args):
    original = cohort_manifest(args.artifacts, "original")
    follow = cohort_manifest(args.artifacts, "follow-up")
    ladder_path = args.artifacts / "kv_decoder_context_ladder_manifest.json"
    ladder = json.loads(ladder_path.read_text())
    if ladder["model"] != MODEL_ID or ladder["revision"] != MODEL_REVISION:
        raise ValueError("context ladder does not match the pinned model")
    calibration = []
    for workload in ("pg19", "ruler"):
        candidates = sorted((p for p in original.values() if p["workload"] == workload and p["split"] == "calibration"),
                            key=lambda p: (p["split_index"], p["id"]))
        calibration.extend(("calibration", 16384, args.traces, p) for p in candidates[:2])
    evaluation = []
    for ctx in (8192, 16384, 32768):
        for cohort, source, folder in (("original", original, args.traces), ("follow-up", follow, args.follow_up)):
            for workload in ("pg19", "ruler"):
                base_ctx = 8192 if ctx == 16384 else ctx
                selected = min((p for p in ladder["prompts"] if p["nominal_context_length"] == base_ctx
                                and p["workload"] == workload and p["cohort"] == cohort),
                               key=lambda r: (r["split_index"], r["id"]))
                root, meta = (folder, source[selected["source_16k_id"]]) if ctx == 16384 else (args.ladder, selected)
                evaluation.append((cohort, ctx, root, meta))
    if len(calibration) != 4 or len(evaluation) != 12:
        raise ValueError("expected four calibration prompts and a 12-prompt evaluation ladder")
    return calibration + evaluation


def episodes(args, model):
    output = []
    for cohort, context, folder, p in panel(args):
        if args.context and context != args.context:
            continue
        tokens = np.load(folder / p["id"] / "token_ids.npy", allow_pickle=False)
        if tokens.dtype != np.dtype("<u4") or len(tokens) != p["length"]:
            raise ValueError("prepared token IDs have unexpected extent or dtype")
        if sha256(tokens.tobytes()).hexdigest() != p["token_ids_sha256_le_u32"]:
            raise ValueError("prepared token IDs differ from the frozen manifest")
        n = min(len(tokens), model.config["max_position_embeddings"]-args.generated)
        if not output:
            # Verify the cached mask and continuation schedule against whole-prefix
            # recomputation for multiple greedy steps before the long runs.
            fixture = tokens[:29]
            if inference(model, fixture, 5) != inference(model, fixture, 5, use_cache=False):
                raise ArithmeticError("cached and whole-prefix generation disagreed in the fixed fixture")
            k = mx.ones((1, 2, 23, 128), dtype=mx.bfloat16)
            v = (mx.arange(k.size).reshape(k.shape) % 29).astype(mx.bfloat16)
            q = mx.ones((1, 12, 1, 128), dtype=mx.bfloat16)
            a = mx.fast.scaled_dot_product_attention(q, k, v, scale=SCALE, mask="causal")
            b = mx.fast.scaled_dot_product_attention(q, k, v, scale=SCALE)
            if not bool(mx.all(a == b).item()):
                raise ArithmeticError("single-current-query mask excluded some available history")
        sequence = inference(model, tokens[:n], args.generated)
        output.append(dict(cohort=cohort, context=context, workload=p["workload"], prompt=p["id"],
                           prompt_tokens=len(tokens), prefill_tokens=n, after_prefill_ids=sequence,
                           prompt_sha256=p["token_ids_sha256_le_u32"], prefill_sha256=sha256(tokens[:n].tobytes()).hexdigest()))
        mx.clear_cache()
        print(f"{len(output)} {cohort} {context} {p['id']} {len(sequence)}", flush=True)
    return output


def cover(groups):
    if not groups:
        return None
    counts = Counter(t for g in groups if g["cohort"] == "calibration" for t in g["after_prefill_ids"])
    order = sorted(counts, key=lambda t: (-counts[t], t))
    banks = {f"calibration_top_{n}": order[:n] for n in (8, 16, 32)}
    first = defaultdict(list)
    for g in groups:
        if g["cohort"] == "calibration":
            continue
        seq = g["after_prefill_ids"]
        first[g["workload"]].append(seq)
    if not first:
        return {"calibration_banks": banks}
    report = {}
    for workload, rows in first.items():
        total = sum(map(len, rows))
        slot = sum(a == b for row in rows for a, b in zip(row, FIXED_TOKENS))
        report[workload] = {
            "prompts": len(rows), "generated_tokens": total, "fixed_slot_attempts": sum(min(4, len(r)) for r in rows),
            "fixed_slot_token_matches": slot, "any_template_token_matches": sum(a in FIXED_TOKENS for r in rows for a in r),
            "expanded_token_only_bank_matches": {name: sum(a in bank for r in rows for a in r)
                                                  for name, bank in banks.items()},
        }
    return {"calibration_banks": banks, "evaluation": report}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--checkpoint", required=True, type=Path)
    p.add_argument("--traces", required=True, type=Path)
    p.add_argument("--follow-up", required=True, type=Path)
    p.add_argument("--ladder", required=True, type=Path)
    p.add_argument("--artifacts", default=ARTIFACTS, type=Path)
    p.add_argument("--generated", default=32, type=int)
    p.add_argument("--context", type=int, choices=(8192, 16384, 32768))
    p.add_argument("--output", required=True, type=Path)
    args = p.parse_args()
    if args.generated < 1 or args.generated > 128:
        p.error("choose a positive small continuation length")
    verify_files(args.checkpoint, CHECKPOINT_SHA256)
    mx.set_default_device(mx.gpu)
    model = QwenAttentionInputs(args.checkpoint)
    if not model.config["tie_word_embeddings"]:
        raise ValueError("the continuation requires the pinned tied embedding head")
    source = episodes(args, model)
    args.output.write_text(json.dumps({"model": MODEL_ID, "revision": MODEL_REVISION, "mlx": importlib.metadata.version("mlx"),
        "device": mx.device_info()["device_name"], "fixed_template_slots": FIXED_TOKENS,
        "generated_limit": args.generated, "episodes": source, "matching": cover(source)},
        indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
