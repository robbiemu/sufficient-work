"""Prepare and capture the frozen growing layer-13 comparison."""
import argparse
import importlib.metadata
import json
from pathlib import Path
import platform
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "layer13-holdout"))
import capture as prior
from prepare_kv_decoder_prompts import (
    MODEL_ID, MODEL_REVISION, TOKENIZER_SHA256, atomic_write, sha256_file, verify_files, write_json,
)

PLAN = HERE / "plan.json"
SPEC = json.loads(PLAN.read_bytes())
REPO = HERE.parents[2]
ARTIFACTS = REPO / "artifacts"
PINS = (
    ARTIFACTS / "rekv-solve/directional/resident/fourth/pins/prepared.json",
    ARTIFACTS / "rekv-solve/directional/resident/fifth/pins/prepared.json",
)


def prepare(args):
    from capture_kv_context_ladder import ruler_inputs
    from tokenizers import Tokenizer

    verify_files(args.checkpoint, TOKENIZER_SHA256)
    archives = [json.loads(path.read_bytes()) for path in PINS]
    by_book = {row["book_id"]: row for archive in archives for row in archive["prompts"] if "book_id" in row}
    verify_files(args.assets, {name: item["sha256"] for name, item in archives[0]["ruler_archives"].items()})
    tokenizer = Tokenizer.from_file(str(args.checkpoint / "tokenizer.json"))
    args.tokens.mkdir(parents=True, exist_ok=True)
    prompts = []
    for cohort in SPEC["cohorts"]:
        context = cohort["context"]
        requests = [
            ("held-out", {"id": f"ruler-niah_multikey_1-seed-{seed:02d}", "generator_seed": seed})
            for seed in cohort["ruler_seeds"]
        ]
        generated = ruler_inputs(tokenizer, args.checkpoint, args.assets, args.tokens, requests, [context])
        for book in cohort["books"]:
            source = by_book[book]
            raw = next(path / f"{book}.txt" for path in args.books if (path / f"{book}.txt").is_file())
            verify_files(raw.parent, {raw.name: source["source_sha256"]})
            ids = tokenizer.encode(raw.read_bytes().decode(), add_special_tokens=False).ids
            assert len(ids) == source["source_full_token_length"] and len(ids) >= context
            metadata = {field: source[field] for field in ("book_id", "source_sha256", "source_url", "source_full_token_length")}
            prompts.append(save(args.tokens, f"pg19-test-{book}", "pg19", context, ids[:context], metadata))
        for _, request in requests:
            name = request["id"]
            ids, metadata = generated[context, name]
            prompts.append(save(args.tokens, name, "ruler", context, ids, metadata))
    packages = ("numpy", "tokenizers", "transformers", "nltk", "wonderwords", "PyYAML", "tenacity", "tqdm")
    write_json(args.tokens / "prepared.json", {
        "model": MODEL_ID,
        "revision": MODEL_REVISION,
        "plan_sha256": sha256_file(PLAN),
        "prepare_source_sha256": sha256_file(Path(__file__)),
        "pin_sha256": {str(path.relative_to(REPO)): sha256_file(path) for path in PINS},
        "prepare_python": platform.python_version(),
        "packages": {name: importlib.metadata.version(name) for name in packages},
        "prompts": prompts,
    })


def save(root, name, work, context, ids, provenance):
    name = f"{name}-{context}"
    path = root / name / "token_ids.npy"
    words = np.asarray(ids, dtype="<u4")
    atomic_write(path, lambda stream: np.save(stream, words, allow_pickle=False))
    return dict(
        id=name, cohort="frozen-growing", split="evaluation", workload=work, nominal_context=context,
        length=len(words), token_ids_sha256_le_u32=prior.fresh.digest(words), **provenance,
    )


def capture_or_audit(args):
    prior.PLAN_FILE = PLAN
    prior.PLAN = dict(
        rungs=[dict(context=r["context"], books=r["books"], seeds=r["ruler_seeds"]) for r in SPEC["cohorts"]],
        offsets=list(range(SPEC["greedy_steps"])),
        generated=SPEC["greedy_steps"],
        checkpoint_revision=SPEC["checkpoint_revision"],
    )
    if args.stage == "capture":
        prior.capture(args)
    else:
        prior.fresh.CAPTURE_LAYERS = (13,)
        prior.fresh.QUERY_OFFSETS = tuple(prior.PLAN["offsets"])
        prepared = json.loads((args.tokens / "prepared.json").read_bytes())
        manifest = json.loads(args.manifest.read_bytes())
        for row in manifest["prompts"]:
            tokens = np.load(args.output / row["id"] / "token_ids.npy", allow_pickle=False)
            row["queries"] = prior.fresh.query_rows(tokens, row["prefill_length"])
        prior.audit(manifest, prepared, args)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="stage", required=True)
    prep, capture, audit = (commands.add_parser(name) for name in ("prepare", "capture", "audit"))
    for command in (prep, capture):
        command.add_argument("--checkpoint", type=Path, required=True)
    for command in (prep, capture, audit):
        command.add_argument("--tokens", type=Path, required=True)
    for command in (capture, audit):
        command.add_argument("--output", type=Path, required=True)
        command.add_argument("--manifest", type=Path, required=True)
    prep.add_argument("--assets", type=Path, required=True)
    prep.add_argument("--books", type=Path, nargs=2, required=True)
    args = parser.parse_args()
    if args.stage == "prepare":
        prepare(args)
    else:
        capture_or_audit(args)


if __name__ == "__main__":
    main()
