"""Prepare the frozen source tokens and capture or verify the layer-13 greedy histories."""
import argparse
import hashlib
import importlib.metadata
import json
from pathlib import Path
import platform
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO / "scripts"))

import capture_kv_fresh_continuations as fresh
from prepare_kv_decoder_prompts import (
    MODEL_ID, MODEL_REVISION, TOKENIZER_SHA256, atomic_write, sha256_file, verify_files, write_json,
)

PLAN_FILE = HERE / "plan.json"
PLAN = json.loads(PLAN_FILE.read_bytes())
ART = REPO / "artifacts"
PINS = {
    "follow-up": (ART / "kv_decoder_trace_manifest_16k_follow_up.json", "02b286b5036cb2d9119b75575ddd779249caf7ae34aa62d3c5c75a7a22223e9d"),
    "middle": (ART / "rekv-engineering/panel/pins/middle-prepared.json", "d6fce9958dd8a5f5f8d075affc9b192373b411b83f42cb895d9db7e2c7dd4826"),
    "seventh": (ART / "rekv-engineering/panel/pins/prepared.json", "cda87929de252045bf8351d2d0fef694804d62b745b845ddf95bbc05d262c8af"),
}


def prepare(args):
    from capture_kv_context_ladder import ruler_inputs
    from tokenizers import Tokenizer

    if not hasattr(hashlib, "file_digest"):
        sys.path.insert(0, str(ART / "rekv-solve/directional/resident/fifth"))
        from panel import file_digest
        hashlib.file_digest = file_digest
    verify_files(args.checkpoint, TOKENIZER_SHA256)
    pins = {}
    for name, (path, digest) in PINS.items():
        verify_files(path.parent, {path.name: digest})
        pins[name] = json.loads(path.read_bytes())
    verify_files(args.assets, {k: v["sha256"] for k, v in pins["seventh"]["ruler_archives"].items()})
    tokenizer = Tokenizer.from_file(str(args.checkpoint / "tokenizer.json"))
    args.tokens.mkdir(parents=True, exist_ok=True)
    rows = []
    for rung in PLAN["rungs"]:
        context = rung["context"]
        requests = [("heldout", {"id": f"ruler-niah_multikey_1-seed-{s:02d}", "generator_seed": s})
                    for s in rung["seeds"]]
        generated = ruler_inputs(tokenizer, args.checkpoint, args.assets, args.tokens, requests, [context])
        for work, numbers in (("pg19", rung["books"]), ("ruler", rung["seeds"])):
            for number in numbers:
                field = "book_id" if work == "pg19" else "generator_seed"
                name = "follow-up" if context == 16384 else (
                    "middle" if number in (26493, 41) else "seventh")
                matches = [p for p in pins[name]["prompts"] if p.get(field) == number and
                           (name != "middle" or p["nominal_context"] == context)]
                source, = matches
                base_id = f"pg19-test-{number}" if work == "pg19" else f"ruler-niah_multikey_1-seed-{number:02d}"
                case_id = f"{base_id}-{context}"
                if work == "pg19":
                    file = next(directory / f"{number}.txt" for directory in args.books
                                if (directory / f"{number}.txt").is_file())
                    verify_files(file.parent, {file.name: source["source_sha256"]})
                    whole = tokenizer.encode(file.read_bytes().decode("utf-8"), add_special_tokens=False).ids
                    assert len(whole) == source["source_full_token_length"] and source["source_token_offset"] == 0
                    pinned_length = source.get("length", source.get("rows"))
                    pinned = np.asarray(whole[:pinned_length], dtype="<u4")
                    assert fresh.digest(pinned) == source["token_ids_sha256_le_u32"]
                    # The 16K teacher source includes four local positions.
                    ids = pinned if context == 16384 else pinned[:context]
                    origin = {k: source[k] for k in ("book_id", "source_sha256", "source_url")}
                else:
                    raw, origin = generated[context, base_id]
                    ids = np.asarray(raw, dtype="<u4")
                    if number != 37:
                        for key in ("generator_jsonl_sha256", "generated_prompt_utf8_sha256"):
                            assert origin[key] == source[key]
                        assert fresh.digest(ids) == source["token_ids_sha256_le_u32"]
                path = args.tokens / case_id / "token_ids.npy"
                atomic_write(path, lambda out: np.save(out, ids, allow_pickle=False))
                rows.append(dict(id=case_id, cohort="held-out", split="evaluation", workload=work,
                                 length=len(ids), nominal_context=context, token_ids_sha256_le_u32=fresh.digest(ids),
                                 reference_archive=name, reference_prompt=source["id"], **origin))
    write_json(args.tokens / "prepared.json", dict(model=MODEL_ID, revision=MODEL_REVISION,
               plan_sha256=sha256_file(PLAN_FILE), prepare_python=platform.python_version(),
               packages={k: importlib.metadata.version(k) for k in ("numpy", "tokenizers", "transformers", "nltk",
                                                                    "wonderwords", "PyYAML", "tenacity", "tqdm")},
               reference_sha256={k: v[1] for k, v in PINS.items()}, prompts=rows))


def audit(meta, prepared, args):
    from kv_trace_provenance import verified_layer

    assert meta["plan_sha256"] == prepared["plan_sha256"] == sha256_file(PLAN_FILE)
    assert meta["prepared_sha256"] == sha256_file(args.tokens / "prepared.json")
    assert prepared["revision"] == meta["revision"] == MODEL_REVISION == PLAN["checkpoint_revision"]
    assert prepared["model"] == meta["model"] == MODEL_ID
    assert meta["layers"] == [13] and meta["primary_offsets"] == PLAN["offsets"]
    assert meta["requested_generated"] == PLAN["generated"] and meta["short_check"]["cached"] == meta["short_check"]["independent_cached"]
    expected = [(f"{base}-{r['context']}", r["context"], work) for r in PLAN["rungs"]
                for work, bases in (("pg19", [f"pg19-test-{n}" for n in r["books"]]),
                                    ("ruler", [f"ruler-niah_multikey_1-seed-{n:02d}" for n in r["seeds"]]))
                for base in bases]
    assert [(p["id"], p["nominal_context"], p["workload"]) for p in prepared["prompts"]] == expected
    assert len(expected) == len(meta["prompts"])
    for spec, row in zip(prepared["prompts"], meta["prompts"]):
        fresh.PREFILL_LIMIT = spec["nominal_context"] - PLAN["generated"]
        # Revalidate authored token prefixes and every BF16 operand using the archived verifier.
        source = {key: spec[key] for key in fresh.SOURCE_FIELDS}
        fresh.audit(dict(meta, prompts=[row]), {}, [source], args.tokens, args.output)
        assert row["nominal_context"] == spec["nominal_context"]
        with verified_layer(args.output / spec["id"] / "layer_13.npz", row["layer_file_sha256"]) as data:
            assert {key: fresh.digest(data[key]) for key in ("q", "k", "v")} == row["operand_sha256_le_u16"]["13"]


def capture(args):
    import mlx.core as mx
    from capture_kv_decoder_traces import CHECKPOINT_SHA256, QwenAttentionInputs
    from diagnose_kv_generated_anchor_tokens import inference

    prepared_path = args.tokens / "prepared.json"
    prepared = json.loads(prepared_path.read_bytes())
    assert prepared["plan_sha256"] == sha256_file(PLAN_FILE)
    verify_files(args.checkpoint, CHECKPOINT_SHA256)
    if not mx.is_available(mx.gpu):
        raise RuntimeError("MLX Metal device required")
    mx.set_default_device(mx.gpu)
    model = QwenAttentionInputs(args.checkpoint)
    fresh.CAPTURE_LAYERS = (13,)
    fresh.QUERY_OFFSETS = tuple(range(4))
    first = fresh.source_ids(args.tokens, prepared["prompts"][0])[:29]
    gen, eos, _ = fresh.greedy(mx, model, first)
    cached = gen + ([eos] if eos is not None else [])
    control = inference(model, first, len(cached), use_cache=True)
    assert cached == control
    fresh.QUERY_OFFSETS = tuple(range(PLAN["generated"]))
    meta = dict(model=MODEL_ID, revision=MODEL_REVISION, checkpoint_sha256=CHECKPOINT_SHA256,
                plan_sha256=sha256_file(PLAN_FILE), prepared_sha256=sha256_file(prepared_path),
                layers=[13], primary_offsets=PLAN["offsets"], requested_generated=PLAN["generated"],
                source_sha256={p.name: sha256_file(p) for p in (Path(__file__), Path(fresh.__file__),
                    REPO / "scripts/capture_kv_decoder_traces.py", REPO / "scripts/diagnose_kv_generated_anchor_tokens.py")},
                device=mx.device_info()["device_name"], macos=platform.mac_ver()[0],
                python=platform.python_version(), numpy=np.__version__, mlx=importlib.metadata.version("mlx"),
                eos_token_id=model.config["eos_token_id"], vocab_size=model.config["vocab_size"],
                short_check=dict(cached=cached, independent_cached=control), prompts=[])
    for spec in prepared["prompts"]:
        src = fresh.source_ids(args.tokens, spec)
        fresh.PREFILL_LIMIT = spec["nominal_context"] - PLAN["generated"]
        row = fresh.capture_prompt(mx, model, args.output, spec, src)
        # Derivable from positions and generated IDs. The verifier below checks every prefix.
        row.update(nominal_context=spec["nominal_context"])
        row.pop("elapsed_seconds")
        row.pop("mlx_peak_active_bytes")
        with np.load(args.output / spec["id"] / "layer_13.npz", allow_pickle=False) as data:
            row["operand_sha256_le_u16"] = {"13": {k: fresh.digest(data[k]) for k in ("q", "k", "v")}}
        meta["prompts"].append(row)
    audit(meta, prepared, args)
    # Store only the root token digest, positions, and individual generated IDs. Queries are losslessly
    # rederived by audit mode from the verified tokens and generated offsets.
    for row in meta["prompts"]:
        row.pop("queries")
    write_json(args.manifest, meta)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="stage", required=True)
    prep = sub.add_parser("prepare")
    for name in ("checkpoint", "assets", "tokens"):
        prep.add_argument("--" + name, type=Path, required=True)
    prep.add_argument("--books", type=Path, nargs="+", required=True)
    run = sub.add_parser("capture")
    run.add_argument("--checkpoint", type=Path, required=True)
    check = sub.add_parser("audit")
    for p in (run, check):
        for name in ("tokens", "output", "manifest"):
            p.add_argument("--" + name, type=Path, required=True)
    args = parser.parse_args()
    if args.stage == "prepare":
        prepare(args)
    elif args.stage == "capture":
        capture(args)
    else:
        fresh.CAPTURE_LAYERS = (13,)
        fresh.QUERY_OFFSETS = tuple(range(PLAN["generated"]))
        meta = json.loads(args.manifest.read_bytes())
        for row in meta["prompts"]:
            tok = np.load(args.output / row["id"] / "token_ids.npy", allow_pickle=False)
            row["queries"] = fresh.query_rows(tok, row["prefill_length"])
        audit(meta, json.loads((args.tokens / "prepared.json").read_bytes()), args)


if __name__ == "__main__":
    main()
