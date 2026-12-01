#!/usr/bin/env python3
"""Capture matched 8K and nearly 32K Qwen KV histories for the cross-leaf replays."""

import argparse
from hashlib import sha256
import importlib.metadata
import json
import os
from pathlib import Path
import platform
import re
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np
from tokenizers import Tokenizer

from kv_trace_provenance import LAYER_FILES, cohort_manifest
from prepare_kv_decoder_prompts import (
    ESSAY_REVISION, MODEL_ID, MODEL_REVISION, PUNKT_FILES, QUERIES, RULER_FILES,
    RULER_REVISION, RULER_TASK, TOKENIZER_SHA256, atomic_write, build_ruler_inputs,
    sha256_file, verify_files, write_json,
)


CONTEXTS = (8192, 32768)
PER_STRATUM = 2
COHORTS = ("original", "follow-up")


def panel(artifacts):
    rows = []
    for cohort in COHORTS:
        frozen = cohort_manifest(artifacts, cohort)
        for workload in ("pg19", "ruler"):
            candidates = [m for m in frozen.values() if m["workload"] == workload and m["split"] == "evaluation"]
            if workload == "pg19":
                candidates = [m for m in candidates if m["source_full_token_length"] >= max(CONTEXTS)]
            selected = sorted(candidates, key=lambda m: (m["split_index"], m["id"]))[:PER_STRATUM]
            if len(selected) != PER_STRATUM:
                raise ValueError("not enough of the frozen evaluation prompts satisfy the context panel")
            rows.extend((cohort, m) for m in selected)
    return rows


def prepare_pg(tokenizer, root, prompt, context):
    path = root / "pg19" / f"{prompt['book_id']}.txt"
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != prompt["source_sha256"]:
        raise ValueError("PG-19 source bytes differ from their frozen manifest")
    all_ids = tokenizer.encode(raw.decode("utf-8"), add_special_tokens=False).ids
    check = np.asarray(all_ids[:prompt["length"]], dtype="<u4")
    if (len(all_ids) != prompt["source_full_token_length"] or len(all_ids) < context
            or sha256(check.tobytes()).hexdigest() != prompt["token_ids_sha256_le_u32"]):
        raise ValueError("PG-19 tokenizer did not reproduce the frozen 16K input")
    return all_ids[:context], {"source_sha256": prompt["source_sha256"], "book_id": prompt["book_id"],
                               "source_url": prompt["source_url"]}


def ruler_inputs(tokenizer, checkpoint, sources, output, selected, contexts):
    import yaml

    source = sources / f"RULER-{RULER_REVISION}"
    essays = sources / f"needle-in-a-haystack-{ESSAY_REVISION}" / "needlehaystack" / "PaulGrahamEssays"
    nltk_data = sources / "nltk_data"
    results = {}
    with TemporaryDirectory(prefix="ruler-generator-", dir=output) as directory:
        work = Path(directory)
        words = build_ruler_inputs(source, essays, nltk_data, work)
        sys.path.insert(0, str(work / "scripts/data/synthetic"))
        try:
            from constants import TASKS
        finally:
            sys.path.pop(0)
        task = yaml.safe_load((work / "scripts/synthetic.yaml").read_text())[RULER_TASK]
        spec = TASKS["niah"]
        expected = spec["tokens_to_generate"]
        command = [
            sys.executable, str(work / "scripts/data/synthetic/niah.py"),
            "--tokenizer_path", str(checkpoint), "--tokenizer_type", "hf",
            "--tokens_to_generate", str(expected), "--num_samples", "1",
            "--template", spec["template"] + spec["answer_prefix"], "--save_name", RULER_TASK,
            "--subset", "test",
        ]
        for key, value in task["args"].items():
            command.extend((f"--{key}", str(value)))
        env = {**os.environ, "NLTK_DATA": str(nltk_data), "PYTHONDONTWRITEBYTECODE": "1"}
        for context in contexts:
            for _, prompt in selected:
                seed = prompt["generator_seed"]
                dest = output / ".generation" / f"{context}-{seed:02d}"
                dest.mkdir(parents=True, exist_ok=True)
                args = command + ["--max_seq_length", str(context), "--random_seed", str(seed),
                                  "--save_dir", str(dest)]
                log = dest / "generate.log"
                with log.open("w") as f:
                    subprocess.run(args, env=env, stdout=f, stderr=subprocess.STDOUT, check=True, timeout=300)
                bound = re.search(r"Starting binary search with bounds: \d+ to (\d+)", log.read_text())
                if not bound or int(bound[1]) >= words:
                    raise ValueError("RULER preparation could use essay text beyond the verified prefix")
                raw = (dest / RULER_TASK / "test.jsonl").read_bytes()
                row, = map(json.loads, raw.splitlines())
                prompt_text = row["input"] + row["answer_prefix"]
                ids = tokenizer.encode(prompt_text, add_special_tokens=False).ids
                if len(ids) + expected != row["length"] or row["length"] > context or len(ids) < .9 * context:
                    raise ValueError(f"unexpected RULER tokenizer or length at seed {seed} context {context}")
                results[(context, prompt["id"])] = ids, {
                    "generator_seed": seed, "generator_revision": RULER_REVISION,
                    "generator_jsonl_sha256": sha256(raw).hexdigest(),
                    "generated_prompt_utf8_sha256": sha256(prompt_text.encode()).hexdigest(),
                    "generator_reserved_output_length": expected,
                    "verified_essay_words": words, "haystack_search_upper_bound_words": int(bound[1]),
                }
                print(f"Prepared RULER seed {seed} at {context}, {len(ids)} tokens", flush=True)
    return results


def prepare(args):
    args.traces.mkdir(parents=True, exist_ok=True)
    verify_files(args.checkpoint, TOKENIZER_SHA256)
    tokenizer = Tokenizer.from_file(str(args.checkpoint / "tokenizer.json"))
    selected = panel(args.artifacts)
    ruler = ruler_inputs(tokenizer, args.checkpoint, args.sources, args.traces,
                         [(cohort, p) for cohort, p in selected if p["workload"] == "ruler"], CONTEXTS)
    prompts = []
    for context in CONTEXTS:
        for cohort, prompt in selected:
            if prompt["workload"] == "pg19":
                ids, source = prepare_pg(tokenizer, args.sources, prompt, context)
            else:
                ids, source = ruler[(context, prompt["id"])]
            tokens = np.asarray(ids, dtype="<u4")
            meta = {"id": f"{prompt['id']}-{context}", "source_16k_id": prompt["id"],
                    "cohort": cohort, "workload": prompt["workload"], "split": "evaluation",
                    "split_index": prompt["split_index"], "nominal_context_length": context,
                    "length": len(ids), "query_positions": list(range(len(ids) - QUERIES, len(ids))),
                    "query_token_ids": tokens[-QUERIES:].tolist(),
                    "token_ids_sha256_le_u32": sha256(tokens.tobytes()).hexdigest(), **source}
            directory = args.traces / meta["id"]
            if (directory / "prompt.json").exists() and json.loads((directory / "prompt.json").read_text()) != meta:
                raise ValueError("refusing to change a frozen prepared prompt")
            atomic_write(directory / "token_ids.npy", lambda f: np.save(f, tokens, allow_pickle=False))
            write_json(directory / "prompt.json", meta)
            prompts.append(meta)
    data = {"model": MODEL_ID, "revision": MODEL_REVISION, "prompts": prompts,
            "contexts": list(CONTEXTS), "sources": {"tokenizer": TOKENIZER_SHA256, "ruler": RULER_FILES,
                                                     "punkt_tab": PUNKT_FILES, "essay_revision": ESSAY_REVISION},
            "panel_selection": "first two pinned evaluation prompts per workload and origin stratum; PG-19 has a 32768-token minimum",
            "prepare_python": platform.python_version(), "tokenizers": importlib.metadata.version("tokenizers")}
    write_json(args.traces / "prepared.json", data)


def capture(args):
    import mlx.core as mx

    from capture_kv_decoder_traces import CHECKPOINT_SHA256, QwenAttentionInputs, capture_prompt

    verify_files(args.checkpoint, CHECKPOINT_SHA256)
    data = json.loads((args.traces / "prepared.json").read_text())
    if (data["model"], data["revision"]) != (MODEL_ID, MODEL_REVISION):
        raise ValueError("the capture model differs from the prepared prompts")
    if not mx.is_available(mx.gpu):
        raise RuntimeError("pinned capture path requires Metal")
    mx.set_default_device(mx.gpu)
    model = QwenAttentionInputs(args.checkpoint)
    if max(p["length"] for p in data["prompts"]) > model.config["max_position_embeddings"]:
        raise ValueError("a planned prompt exceeds the pinned configured position range")
    for prompt in data["prompts"]:
        capture_prompt(model, prompt, args.traces)
        folder = args.traces / prompt["id"]
        complete = json.loads((folder / "complete.json").read_text())
        ordered = [bytes.fromhex(complete["layer_file_sha256"][name]) for name in LAYER_FILES]
        prompt["layers_sha256"] = sha256(b"".join(ordered)).hexdigest()
        prompt["layer_capture_seconds"] = complete["elapsed_seconds"]
        prompt["mlx_peak_active_bytes"] = complete["mlx_peak_active_bytes"]
    data.update(checkpoint_sha256=CHECKPOINT_SHA256, mlx=importlib.metadata.version("mlx"),
                numpy=np.__version__, device=mx.device_info()["device_name"], macos=platform.mac_ver()[0],
                capture_python=platform.python_version(),
                capture_reference_sha256=sha256_file(Path(__file__).with_name("capture_kv_decoder_traces.py")),
                ladder_script_sha256=sha256_file(Path(__file__)))
    write_json(args.manifest, data)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("prepare", "capture"))
    parser.add_argument("--checkpoint", required=True, type=Path)
    parser.add_argument("--sources", required=True, type=Path)
    parser.add_argument("--traces", required=True, type=Path)
    parser.add_argument("--artifacts", type=Path, default=Path(__file__).resolve().parents[1] / "artifacts")
    parser.add_argument("--manifest", type=Path)
    args = parser.parse_args()
    if args.stage == "prepare":
        prepare(args)
    elif args.manifest is None:
        parser.error("--manifest is required for the capture stage")
    else:
        capture(args)


if __name__ == "__main__":
    main()
