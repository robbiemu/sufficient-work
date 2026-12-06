"""Prepare and verify natural 16K and 24K decoder crossover captures."""

from argparse import ArgumentParser
import hashlib
from hashlib import sha256
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "artifacts/rekv-solve/directional/resident/fifth"))

import panel


CONTEXTS = (16384, 24576)
SEEDS = (40, 41)
DEVELOPMENT_TOKENS = "artifacts/rekv-followup/opportunity/pins/prepared.json"
LAYERS = (0, 27)
WINDOW = 4
OFFSETS = (0, 3)


def prepare(args):
    from capture_kv_context_ladder import ruler_inputs
    from prepare_kv_decoder_prompts import (
        MODEL_ID, MODEL_REVISION, RULER_TASK, TOKENIZER_SHA256, verify_files,
    )
    from tokenizers import Tokenizer

    if not hasattr(hashlib, "file_digest"):
        hashlib.file_digest = panel.file_digest
    verify_files(args.checkpoint, TOKENIZER_SHA256)
    verify_files(args.assets, {name: pin["sha256"] for name, pin in panel.RULER_ARCHIVES.items()})
    pinned = (ROOT / DEVELOPMENT_TOKENS).read_bytes()
    if (args.previous_tokens / "prepared.json").read_bytes() != pinned:
        raise ValueError("previous PG-19 inputs differ from the sixth-panel pins")
    books = [(case, panel.get_tokens(args.previous_tokens, case))
             for case in json.loads(pinned)["prompts"] if case["workload"] == "pg19"][:2]
    tokenizer = Tokenizer.from_file(str(args.checkpoint / "tokenizer.json"))
    requested = [("crossover", {"id": f"ruler-{RULER_TASK}-seed-{seed:02d}", "generator_seed": seed})
                 for seed in SEEDS]
    with TemporaryDirectory(dir=args.output.parent) as tmp:
        output = Path(tmp) / "prepared"
        output.mkdir()
        ruler = ruler_inputs(tokenizer, args.checkpoint, args.assets, output, requested, CONTEXTS)
        prompts = []
        for context in CONTEXTS:
            entries = [(f"pg19-test-{case['book_id']}", "pg19", tokens[:context],
                        {key: case[key] for key in ("book_id", "source_url", "source_sha256",
                                                    "source_full_token_length", "source_token_offset")})
                       for case, tokens in books]
            for _, item in requested:
                tokens, origin = ruler[(context, item["id"])]
                entries.append((item["id"], "ruler", tokens, origin))
            for name, workload, values, origin in entries:
                tokens = np.asarray(values, dtype="<u4")
                length = len(tokens)
                identity = f"{name}-{context}"
                directory = output / identity
                directory.mkdir()
                np.save(directory / "token_ids.npy", tokens, allow_pickle=False)
                prompts.append(dict(id=identity, workload=workload, rows=length,
                                    prefill_length=length-WINDOW,
                                    query_positions=list(range(length-WINDOW, length)),
                                    token_ids_sha256_le_u32=sha256(tokens.tobytes()).hexdigest(),
                                    nominal_context=context, **origin))
                print(identity, length, flush=True)
        prepared = dict(schema=1, kind="ReKV crossover tokens", model=MODEL_ID, revision=MODEL_REVISION,
                        window=WINDOW, primary_offsets=list(OFFSETS), contexts=list(CONTEXTS),
                        sixth_prepared_sha256=sha256(pinned).hexdigest(), prompts=prompts,
                        tokenizer_sha256=TOKENIZER_SHA256, ruler_archives=panel.RULER_ARCHIVES,
                        reference_script_sha256={name: panel.hash_file(ROOT / "scripts" / name)
                                                 for name in panel.REFERENCE})
        panel.write_json(output / "prepared.json", prepared)
        print("Token manifest SHA-256", panel.hash_file(output / "prepared.json"), flush=True)
        output.rename(args.output)


def main():
    panel.WINDOW, panel.OFFSETS, panel.LAYERS = WINDOW, OFFSETS, LAYERS
    original_writer = panel.write_json

    def write_manifest(path, value):
        result = dict(value, kind=value["kind"].replace("fifth public near-32K ReKV holdout",
                                                       "public 16K and 24K ReKV crossover"))
        original_writer(path, result)

    panel.write_json = write_manifest
    if sys.argv[1:2] != ["prepare"]:
        panel.main()
        return
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("prepare",))
    parser.add_argument("--checkpoint", type=Path, required=True)
    parser.add_argument("--previous-tokens", type=Path, required=True)
    parser.add_argument("--assets", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    prepare(args)


if __name__ == "__main__":
    main()
