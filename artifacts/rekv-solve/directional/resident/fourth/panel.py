"""Prepare, capture, or verify the fourth public near-32K ReKV holdout."""
from argparse import ArgumentParser
import hashlib
from hashlib import sha256
from importlib.metadata import version
import json
import os
from pathlib import Path
from platform import mac_ver, python_version
from shutil import copyfile
import sys
from tempfile import TemporaryDirectory

import numpy as np

from sources import CONTEXT, LIST_SHA256, RULE, SEEDS, digest, prior_sources

WINDOW = 64
OFFSETS = (0, 9, 18, 27, 36, 45, 54, 63)
LAYERS = (0, 27)
RULER_ARCHIVES = {
    "ruler.tar.gz": {
        "url": "https://codeload.github.com/NVIDIA/RULER/tar.gz/c3f5e3b4f87f97e048793bb510a3a6b19a46bf3a",
        "sha256": "e8fb7531a2c16c7d3cec4c6b1c58958adecca365a8a08a7d052f6058b04400bc",
    },
    "essays.tar.gz": {
        "url": ("https://codeload.github.com/gkamradt/needle-in-a-haystack/tar.gz/"
                "78774ab3e2ce64051713ca784d521ac4df5ac64e"),
        "sha256": "0e5854a9af18b1ec611b7072631add833ab67f1184d30f69f9529b49dd2ac33f",
    },
    "punkt_tab.zip": {
        "url": "https://raw.githubusercontent.com/nltk/nltk_data/gh-pages/packages/tokenizers/punkt_tab.zip",
        "sha256": "e57f64187974277726a3417ca6f181ec5403676c717672eef6a748a7b20e0106",
    },
}
PREPARE_PACKAGES = ("numpy", "tokenizers", "transformers", "nltk", "wonderwords", "PyYAML", "tenacity", "tqdm")
REFERENCE = ("capture_kv_context_ladder.py", "prepare_kv_decoder_prompts.py",
             "capture_kv_decoder_traces.py", "kv_trace_provenance.py")


def file_digest(stream, algorithm):
    result = hashlib.new(algorithm)
    for block in iter(lambda: stream.read(1 << 20), b""):
        result.update(block)
    return result


def hash_file(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2) + "\n", encoding="utf-8")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def receipt_books(args, tokenizer):
    receipt_path = args.sources / "receipt.json"
    receipt = json.loads(receipt_path.read_bytes())
    prior_files, prior_books, prior_seeds, prior_tokens = prior_sources(args.repo)
    require(receipt["selection_rule"] == RULE and receipt["ruler_seeds"] == list(SEEDS) and
            receipt["list_sha256"] == LIST_SHA256 and
            hash_file(args.sources / "test_files.txt") == LIST_SHA256 and
            receipt["prior_manifests_sha256"] == prior_files and
            receipt["excluded_book_ids"] == sorted(prior_books) and
            receipt["prior_ruler_seeds"] == sorted(prior_seeds) and
            set(SEEDS).isdisjoint(prior_seeds), "selection receipt differs from the frozen rule")
    eligible = []
    for row in receipt["scanned_pg19_objects"]:
        directory = args.sources / "pg19"
        book = row["book_id"]
        raw = (directory / f"{book}.txt").read_bytes()
        require(digest(raw) == row["sha256"] and len(raw) == row["bytes"], f"wrong PG-19 bytes for {book}")
        ids = tokenizer.encode(raw.decode("utf-8"), add_special_tokens=False).ids
        require(len(ids) == row["source_full_token_length"], f"wrong token count for PG-19 {book}")
        if len(ids) >= CONTEXT:
            provenance = dict(book_id=book, source_url=row["url"], source_sha256=row["sha256"],
                              source_full_token_length=len(ids), source_token_offset=0)
            eligible.append((row["id"], ids[:CONTEXT], provenance))
    require([row[2]["book_id"] for row in eligible] == receipt["selected_pg19_books"] and
            len(eligible) == 4, "incorrect PG-19 selection")
    return eligible, prior_tokens, hash_file(receipt_path)


def prepare(args):
    from capture_kv_context_ladder import ruler_inputs
    from prepare_kv_decoder_prompts import (
        ESSAY_PREFIX_SHA256, ESSAY_REVISION, MODEL_ID, MODEL_REVISION, PUNKT_FILES, RULER_FILES,
        RULER_REVISION, RULER_TASK, TOKENIZER_SHA256, verify_files,
    )
    from tokenizers import Tokenizer

    verify_files(args.checkpoint, TOKENIZER_SHA256)
    tokenizer = Tokenizer.from_file(str(args.checkpoint / "tokenizer.json"))
    verify_files(args.assets, {name: pin["sha256"] for name, pin in RULER_ARCHIVES.items()})
    books, prior_tokens, source_hash = receipt_books(args, tokenizer)
    requested = [("fourth", dict(id=f"ruler-{RULER_TASK}-seed-{seed:02d}", generator_seed=seed))
                 for seed in SEEDS]
    if args.output.exists():
        raise FileExistsError(args.output)
    with TemporaryDirectory(dir=args.output.parent) as temporary:
        out = Path(temporary) / "panel"
        out.mkdir()
        ruler = ruler_inputs(tokenizer, args.checkpoint, args.assets, out, requested, (CONTEXT,))
        prompts = []

        def persist(name, workload, values, provenance):
            tokens = np.asarray(values, dtype="<u4")
            length = len(tokens)
            token_hash = digest(tokens.tobytes())
            require(32000 <= length <= CONTEXT and token_hash not in prior_tokens,
                    f"unexpected length or repeated tokens for {name}")
            prior_tokens.add(token_hash)
            case = dict(id=f"{name}-{CONTEXT}", workload=workload, rows=length,
                        prefill_length=length-WINDOW, query_positions=list(range(length-WINDOW, length)),
                        token_ids_sha256_le_u32=token_hash, **provenance)
            folder = out / case["id"]
            folder.mkdir()
            np.save(folder / "token_ids.npy", tokens, allow_pickle=False)
            prompts.append(case)
            print(case["id"], length, flush=True)

        for name, tokens, provenance in books:
            persist(name, "pg19", tokens, provenance)
        for _, item in requested:
            tokens, provenance = ruler[(CONTEXT, item["id"])]
            persist(item["id"], "ruler", tokens, provenance)
        references = {name: hash_file(args.repo / "scripts" / name) for name in REFERENCE}
        manifest = dict(schema=1, kind="fourth public near-32K ReKV holdout tokens",
                        model=MODEL_ID, revision=MODEL_REVISION, nominal_context=CONTEXT,
                        window=WINDOW, primary_offsets=list(OFFSETS), selection_rule=RULE,
                        source_receipt_sha256=source_hash, reference_script_sha256=references,
                        tokenizer_sha256=TOKENIZER_SHA256, ruler_archives=RULER_ARCHIVES,
                        ruler=dict(revision=RULER_REVISION, task=RULER_TASK, files=RULER_FILES,
                                   essay_revision=ESSAY_REVISION, essay_prefix_sha256=ESSAY_PREFIX_SHA256,
                                   punkt_english_sha256=PUNKT_FILES),
                        prepare_python=python_version(),
                        prepare_packages={name: version(name) for name in PREPARE_PACKAGES},
                        prompts=prompts)
        write_json(out / "prepared.json", manifest)
        print("Token manifest SHA-256", hash_file(out / "prepared.json"), flush=True)
        out.rename(args.output)


def get_tokens(directory, case):
    tokens = np.load(directory / case["id"] / "token_ids.npy", allow_pickle=False)
    require(tokens.shape == (case["rows"],) and tokens.dtype == np.dtype("<u4") and
            digest(tokens.tobytes()) == case["token_ids_sha256_le_u32"],
            f"invalid prepared tokens for {case['id']}")
    return tokens


def query_positions(case):
    require(case["prefill_length"] == case["rows"] - WINDOW and
            case["query_positions"] == list(range(case["prefill_length"], case["rows"])),
            f"invalid contiguous query window for {case['id']}")
    return np.asarray(case["query_positions"], dtype="<i8")


def validate_arrays(arrays, positions, case):
    q, k, v = arrays
    require(q.shape == (WINDOW, 12, 128) and k.shape == v.shape == (case["rows"], 2, 128) and
            all(a.dtype == np.dtype("<u2") and not np.any((a & 0x7f80) == 0x7f80) for a in arrays) and
            positions.dtype == np.dtype("<i8") and np.array_equal(positions, query_positions(case)),
            f"invalid BF16 operands or positions for {case['id']}")


def operand_hashes(arrays):
    return {name: digest(array.tobytes()) for name, array in zip(("q", "k", "v"), arrays)}


def verify(root):
    expected = json.loads((root / "manifest.json").read_bytes())
    prepared_raw = (root / "prepared.json").read_bytes()
    prepared = json.loads(prepared_raw)
    require(expected["parent_panel_sha256"] == digest(prepared_raw) and
            tuple(expected["layers"]) == LAYERS and expected["window"] == WINDOW and
            tuple(expected["primary_offsets"]) == OFFSETS and len(expected["prompts"]) == 8,
            "capture manifest differs from the prepared holdout")
    ordered = hashlib.sha256()
    for current, original in zip(expected["prompts"], prepared["prompts"]):
        require(all(current[k] == val for k, val in original.items()), "capture changes a prepared case")
        get_tokens(root, current)
        for layer in LAYERS:
            file = root / current["id"] / f"layer_{layer:02}.npz"
            require(hash_file(file) == current["layer_file_sha256"][file.name], f"capture hash differs for {file}")
            with np.load(file, allow_pickle=False) as data:
                arrays = tuple(data[name] for name in ("q", "k", "v"))
                validate_arrays(arrays, data["query_positions"], current)
                hashes = operand_hashes(arrays)
            require(hashes == current["operand_sha256_le_u16"][str(layer)], f"operand hashes differ for {file}")
            for h in hashes.values():
                ordered.update(bytes.fromhex(h))
    require(ordered.hexdigest() == expected["ordered_operand_sha256"], "ordered operand digest differs")
    print("Verified capture manifest SHA-256", hash_file(root / "manifest.json"), flush=True)
    print("Verified ordered Q/K/V operand SHA-256", ordered.hexdigest(), flush=True)


def capture(args):
    import mlx.core as mx
    from capture_kv_decoder_traces import CHECKPOINT_SHA256, QwenAttentionInputs
    from prepare_kv_decoder_prompts import MODEL_ID, MODEL_REVISION, verify_files

    if args.output.exists():
        raise FileExistsError(args.output)
    manifest_raw = (args.tokens / "prepared.json").read_bytes()
    manifest = json.loads(manifest_raw)
    require(digest(manifest_raw) == args.prepared_sha and manifest["window"] == WINDOW and
            tuple(manifest["primary_offsets"]) == OFFSETS and len(manifest["prompts"]) == 8 and
            (manifest["model"], manifest["revision"]) == (MODEL_ID, MODEL_REVISION),
            "capture inputs differ from the prepared holdout")
    require(all(hash_file(args.repo / "scripts" / name) == manifest["reference_script_sha256"][name]
                for name in REFERENCE), "capture scripts changed since preparation")
    model_files = {name: CHECKPOINT_SHA256[name] for name in ("config.json", "model.safetensors")}
    verify_files(args.checkpoint, model_files)
    if not mx.is_available(mx.gpu):
        raise RuntimeError("capture requires a local Metal device")
    mx.set_default_device(mx.gpu)
    model = QwenAttentionInputs(args.checkpoint)
    ordered = hashlib.sha256()
    with TemporaryDirectory(dir=args.output.parent) as temporary:
        out = Path(temporary) / "panel"
        out.mkdir()
        (out / "prepared.json").write_bytes(manifest_raw)
        for case in manifest["prompts"]:
            tokens = get_tokens(args.tokens, case)
            positions = query_positions(case)
            require(len(tokens) <= model.config["max_position_embeddings"], "prompt exceeds checkpoint range")
            folder = out / case["id"]
            folder.mkdir()
            file = folder / "token_ids.npy"
            copyfile(args.tokens / case["id"] / file.name, file)
            archives, operands = {}, {}
            for layer, arrays in model.layers(tokens, positions):
                if layer not in LAYERS:
                    continue
                validate_arrays(arrays, positions, case)
                file = folder / f"layer_{layer:02}.npz"
                np.savez(file, q=arrays[0], k=arrays[1], v=arrays[2], query_positions=positions)
                archives[file.name] = hash_file(file)
                hashes = operand_hashes(arrays)
                operands[str(layer)] = hashes
                for h in hashes.values():
                    ordered.update(bytes.fromhex(h))
                print(case["id"], layer, flush=True)
            require(tuple(int(layer) for layer in operands) == LAYERS, "missing captured layers")
            case.update(layer_file_sha256=archives, operand_sha256_le_u16=operands)
        manifest.update(kind="fourth public near-32K ReKV holdout BF16 captures",
                        parent_panel_sha256=digest(manifest_raw), checkpoint_sha256=model_files,
                        layers=list(LAYERS), kv_groups=[0, 1], q_heads_per_group=6,
                        mlx=version("mlx"), numpy=np.__version__, capture_python=python_version(),
                        device=mx.device_info()["device_name"], macos=mac_ver()[0],
                        ordered_operand_sha256=ordered.hexdigest())
        write_json(out / "manifest.json", manifest)
        verify(out)
        out.rename(args.output)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("prepare", "capture", "verify"))
    parser.add_argument("--repo", type=Path)
    parser.add_argument("--checkpoint", type=Path)
    parser.add_argument("--sources", type=Path)
    parser.add_argument("--assets", type=Path)
    parser.add_argument("--tokens", type=Path)
    parser.add_argument("--prepared-sha")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.stage == "verify":
        verify(args.output)
        return
    required = ("repo", "checkpoint", "sources", "assets") if args.stage == "prepare" else (
        "repo", "checkpoint", "tokens", "prepared_sha"
    )
    for name in required:
        if getattr(args, name) is None:
            parser.error(f"{args.stage} requires --{name.replace('_', '-')}")
    if not hasattr(hashlib, "file_digest"):
        hashlib.file_digest = file_digest
    sys.path.insert(0, str(args.repo / "scripts"))
    for key in ("HF_HUB_OFFLINE", "TRANSFORMERS_OFFLINE", "PYTHONDONTWRITEBYTECODE"):
        os.environ[key] = "1"
    os.environ["TOKENIZERS_PARALLELISM"] = "false"
    if args.stage == "prepare":
        prepare(args)
    else:
        capture(args)


if __name__ == "__main__":
    main()
