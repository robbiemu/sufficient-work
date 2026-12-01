#!/usr/bin/env python3
"""Prepare the frozen 16K PG-19 and RULER decoder inputs.

Use the public PG-19 test objects and listing from
https://storage.googleapis.com/storage/v1/b/deepmind-gutenberg/o?prefix=test%2F&maxResults=120 .
For RULER, extract the pinned NVIDIA and NeedleInAHaystack source archives,
and unpack NLTK punkt_tab beneath NLTK_DATA/tokenizers. Pass the extracted
paths to --help's corresponding options. Keep the downloaded inputs and
output directory outside the repository.

The default prepares the original calibration and evaluation prompts.
For a separate evaluation cohort, pass --follow-up and a new --output
directory. Supply the next eight eligible PG-19 test books in addition
to the original books. RULER uses seeds 12 through 19 in this mode.

RULER generation uses NumPy, Transformers, PyYAML, NLTK, Wonderwords,
Tenacity, and tqdm. PG-19 tokenization uses the same checkpoint's
tokenizer.json with Hugging Face Tokenizers.
"""

import argparse
import base64
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import platform
import re
import shutil
import subprocess
import sys
import tempfile

import numpy as np
from tokenizers import Tokenizer


MODEL_ID = "Qwen/Qwen2.5-1.5B-Instruct"
MODEL_REVISION = "989aa7980e4cf806f80c7fef2b1adb7bc71aa306"
TOKENIZER_SHA256 = {
    "tokenizer.json": "c0382117ea329cdf097041132f6d735924b697924d6f6fc3945713e96ce87539",
    "tokenizer_config.json": "5b5d4f65d0acd3b2d56a35b56d374a36cbc1c8fa5cf3b3febbbfabf22f359583",
}
NOMINAL_LENGTH = 16384
QUERIES = 4
N_CALIBRATION = 4
N_EVALUATION = 8
N_FROZEN = N_CALIBRATION + N_EVALUATION
RULER_REVISION = "c3f5e3b4f87f97e048793bb510a3a6b19a46bf3a"
RULER_TASK = "niah_multikey_1"
ESSAY_REVISION = "78774ab3e2ce64051713ca784d521ac4df5ac64e"
ESSAY_PREFIX_SHA256 = "b3a70ebc054f2eab5057baf3c4b7e857711472be8086240a516fd29b648ad857"
PG19_BUCKET = "https://storage.googleapis.com/deepmind-gutenberg/"
RULER_FILES = {
    "scripts/data/synthetic/niah.py": "e9cada0a7660d274fe73a1338a90a7087e17b630169f1aaf14a8d3221c6805b5",
    "scripts/data/synthetic/constants.py": "6296e901d495ec6200dc3f68993ea13d8282e3c0dbe1a8c47967f111105d1fde",
    "scripts/data/synthetic/json/PaulGrahamEssays_URLs.txt": (
        "9862c06b4303b7bb6fe4c4a88671c51d2d36ec65757db54730c703d9cf474099"
    ),
    "scripts/synthetic.yaml": "34bc71dcacdc41a829a170f04b528fbf48d62c616338005ab4991680fbf8cb0b",
    "scripts/data/template.py": "2e82d85152212136fffcd5624b158a2c75fd5036ec1c537f4b21eeb78fd18069",
    "scripts/data/tokenizer.py": "c2e4bfab607eef87a86334558303c1811bc8e93f22a5c4b129f302726d2357a4",
    "scripts/data/manifest_utils.py": "ecac79322f28ce9a12388b12e35d560ecb7cdad6b9888467a5a13b0eff2db91e",
}
PUNKT_FILES = {
    "abbrev_types.txt": "92a3e070f43d9b4c5534758ca40ad7343b04e7e29bfe0c2eb658a39445a4f779",
    "collocations.tab": "8e2da1225e4dd2cc9dba261ee231ccb134859e21b46006e7f472c5ee269af0cf",
    "ortho_context.tab": "4bbcca25ed3d3f06c02402abf8419b9f033b8adc06e7b482eca4e45f81a5dc4c",
    "sent_starters.txt": "f3f8535483e1dba487241b764945168123bca3209a9645e59acd1225dc76edac",
}


def sha256_file(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def verify_files(root, expected):
    for name, digest in expected.items():
        found = sha256_file(root / name)
        if found != digest:
            raise ValueError(f"SHA-256 for {root / name}: expected {digest}, found {found}")


def atomic_write(path, writer):
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=path.parent, prefix=f".{path.name}.", delete=False) as stream:
        staging = Path(stream.name)
        try:
            writer(stream)
            stream.close()
            staging.replace(path)
        finally:
            staging.unlink(missing_ok=True)


def write_json(path, data):
    atomic_write(path, lambda stream: stream.write((json.dumps(data, indent=2) + "\n").encode("utf-8")))


def make_prompt(prompt_id, workload, index, ids, metadata, *, follow_up):
    tokens = np.asarray(ids, dtype="<u4")
    positions = list(range(len(ids) - QUERIES, len(ids)))
    is_calibration = not follow_up and index < N_CALIBRATION
    split_index = index if follow_up or is_calibration else index - N_CALIBRATION
    prompt = {
        "id": prompt_id,
        "workload": workload,
        "split": "calibration" if is_calibration else "evaluation",
        "split_index": split_index,
        "nominal_history_length": NOMINAL_LENGTH,
        "source_token_offset": 0,
        "length": len(ids),
        "query_positions": positions,
        "history_lengths": positions,
        "query_token_ids": tokens[-QUERIES:].tolist(),
        "token_ids_sha256_le_u32": hashlib.sha256(tokens.tobytes()).hexdigest(),
        **metadata,
    }
    return prompt, tokens


def make_pg19(tokenizer, source_index, books, *, follow_up):
    listing = json.loads(source_index.read_text())
    book_id = re.compile(r"test/([0-9]+)\.txt")
    entries = sorted(
        (int(match[1]), item)
        for item in listing["items"]
        if (match := book_id.fullmatch(item["name"]))
    )
    if listing.get("nextPageToken") or len({number for number, _ in entries}) != 100:
        raise ValueError("PG-19 listing must contain the complete official 100-book test split")

    considered, prompts = [], []
    skipped_eligible = N_FROZEN if follow_up else 0
    needed = N_EVALUATION if follow_up else N_FROZEN
    for number, item in entries:
        path = books / f"{number}.txt"
        raw = path.read_bytes()
        official_md5 = base64.b64encode(hashlib.md5(raw, usedforsecurity=False).digest()).decode("ascii")
        if str(len(raw)) != item["size"] or official_md5 != item["md5Hash"]:
            raise ValueError(f"Book {number} does not match the official PG-19 test object")
        ids = tokenizer.encode(raw.decode("utf-8"), add_special_tokens=False).ids
        source = {
            "book_id": number,
            "source_split": "test",
            "source_url": PG19_BUCKET + item["name"] + "?generation=" + item["generation"],
            "source_md5_base64": official_md5,
            "source_sha256": hashlib.sha256(raw).hexdigest(),
            "source_full_token_length": len(ids),
        }
        eligible = len(ids) >= NOMINAL_LENGTH + QUERIES
        considered.append({**source, "eligible": eligible})
        if not eligible:
            continue
        if skipped_eligible:
            skipped_eligible -= 1
            continue
        prompts.append(
            make_prompt(
                f"pg19-test-{number}", "pg19", len(prompts), ids[:NOMINAL_LENGTH + QUERIES], source,
                follow_up=follow_up,
            )
        )
        if len(prompts) == needed:
            return prompts, {"source_index_sha256": sha256_file(source_index), "considered": considered}
    raise ValueError("PG-19 has too few eligible test books")


def build_ruler_inputs(source, essay_dir, nltk_data, work):
    verify_files(source, RULER_FILES)
    verify_files(nltk_data / "tokenizers/punkt_tab/english", PUNKT_FILES)
    for name in RULER_FILES:
        destination = work / name
        destination.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(source / name, destination)

    essay_urls = work / "scripts/data/synthetic/json/PaulGrahamEssays_URLs.txt"
    urls = [url for url in essay_urls.read_text().splitlines() if url.startswith("https://github.com/")]
    names = sorted(url.rsplit("/", 1)[1] for url in urls)
    if len(set(names)) != len(names) or len(names) != 49:
        raise ValueError("Expected the 49 distinct upstream RULER essay repository files")
    # The original downloader places these files before the HTML-derived suffix.
    # The generator log is checked below to confirm every search stays inside this prefix.
    text = "".join((essay_dir / name).read_text(encoding="utf-8") for name in names)
    if hashlib.sha256(text.encode("utf-8")).hexdigest() != ESSAY_PREFIX_SHA256:
        raise ValueError("Essay text does not match the upstream RULER haystack prefix")
    write_json(essay_urls.with_name("PaulGrahamEssays.json"), {"text": text})
    return len(re.sub(r"\s+", " ", text).split(" "))


def make_ruler(tokenizer, checkpoint, source, essay_dir, nltk_data, output, *, follow_up):
    import yaml

    prompts = []
    runs = output / ".ruler-generation"
    runs.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=runs) as directory:
        work = Path(directory)
        words = build_ruler_inputs(source, essay_dir, nltk_data, work)
        sys.path.insert(0, str(work / "scripts/data/synthetic"))
        try:
            from constants import TASKS
        finally:
            sys.path.pop(0)
        task = yaml.safe_load((work / "scripts/synthetic.yaml").read_text())[RULER_TASK]
        if task["task"] != "niah":
            raise ValueError("Unexpected RULER task")
        spec = TASKS[task["task"]]
        expected_output = spec["tokens_to_generate"]
        # The pinned prepare.py base template wraps the task in {task_template}.
        template = spec["template"] + spec["answer_prefix"]
        command = [
            sys.executable, str(work / "scripts/data/synthetic/niah.py"),
            "--tokenizer_path", str(checkpoint), "--tokenizer_type", "hf",
            "--max_seq_length", str(NOMINAL_LENGTH), "--tokens_to_generate", str(expected_output),
            "--num_samples", "1", "--template", template, "--save_name", RULER_TASK,
            "--subset", "test",
        ]
        for key, value in task["args"].items():
            command.extend([f"--{key}", str(value)])
        env = {**os.environ, "NLTK_DATA": str(nltk_data), "PYTHONDONTWRITEBYTECODE": "1"}

        seeds = range(N_FROZEN, N_FROZEN + N_EVALUATION) if follow_up else range(N_FROZEN)
        for index, seed in enumerate(seeds):
            seed_dir = runs / f"seed-{seed:02d}"
            seed_dir.mkdir(exist_ok=True)
            args = command + ["--random_seed", str(seed), "--save_dir", str(seed_dir)]
            with (seed_dir / "generate.log").open("w") as log:
                subprocess.run(args, env=env, stdout=log, stderr=subprocess.STDOUT, check=True, timeout=180)
            log_text = (seed_dir / "generate.log").read_text()
            bound = re.search(r"Starting binary search with bounds: \d+ to (\d+)", log_text)
            if not bound or int(bound[1]) >= words:
                raise ValueError(f"RULER seed {seed} could have read beyond the verified essay prefix")
            generated = (seed_dir / RULER_TASK / "test.jsonl").read_bytes()
            row, = [json.loads(line) for line in generated.splitlines()]
            text = row["input"] + row["answer_prefix"]
            ids = tokenizer.encode(text, add_special_tokens=False).ids
            if len(ids) + expected_output != row["length"] or row["length"] > NOMINAL_LENGTH:
                raise ValueError(f"RULER seed {seed}: capture tokenizer disagrees with the pinned generator")
            metadata = {
                "generator_seed": seed,
                "generator_task": RULER_TASK,
                "generator_revision": RULER_REVISION,
                "source_split": "test",
                "generator_prompt_index": 0,
                "generator_nominal_total_length": NOMINAL_LENGTH,
                "generator_reserved_output_length": expected_output,
                "generator_reported_total_length": row["length"],
                "generator_jsonl_sha256": hashlib.sha256(generated).hexdigest(),
                "generated_prompt_utf8_sha256": hashlib.sha256(text.encode("utf-8")).hexdigest(),
                "answer_first_token_position": row["token_position_answer"],
                "haystack_search_upper_bound_words": int(bound[1]),
            }
            prompts.append(
                make_prompt(f"ruler-{RULER_TASK}-seed-{seed:02d}", "ruler", index, ids, metadata, follow_up=follow_up)
            )
            print(f"Prepared RULER seed {seed:02d}, {len(ids)} tokens", flush=True)

    provenance = {
        "generator_revision": RULER_REVISION,
        "generator_file_sha256": RULER_FILES,
        "task": RULER_TASK,
        "task_args": task["args"],
        "model_template_type": "base",
        "prompt_text": "input + answer_prefix",
        "essay_repository_revision": ESSAY_REVISION,
        "essay_text_prefix_sha256": ESSAY_PREFIX_SHA256,
        "essay_text_prefix_words": words,
        "punkt_tab_english_sha256": PUNKT_FILES,
        "versions": {
            package: importlib.metadata.version(package)
            for package in ("numpy", "transformers", "tokenizers", "nltk", "wonderwords", "pyyaml")
        },
    }
    return prompts, provenance


def publish(output, workloads, *, follow_up):
    path = output / "manifest.json"
    manifest = {
        "schema": 1,
        "model": MODEL_ID,
        "revision": MODEL_REVISION,
        "nominal_history_length": NOMINAL_LENGTH,
        "tokenizer_file_sha256": TOKENIZER_SHA256,
        "tokenization": "UTF-8, add_special_tokens=False, no chat or padding tokens",
        "python_version": platform.python_version(),
        "tokenizers_version": importlib.metadata.version("tokenizers"),
        "prompts": [],
        "inputs": {},
    }
    if follow_up:
        manifest["cohort"] = "follow-up"
    if path.exists():
        existing = json.loads(path.read_text())
        if any(existing[key] != value for key, value in manifest.items() if key not in {"prompts", "inputs"}):
            raise ValueError("Output already contains a manifest with incompatible tokenizer settings")
        manifest = existing
    for workload, (prompts, provenance) in workloads.items():
        old_prompts = [row for row in manifest["prompts"] if row["workload"] == workload]
        if old_prompts and old_prompts != [prompt for prompt, _ in prompts]:
            raise ValueError(f"Refusing to change the already prepared {workload} prompts")
        manifest["inputs"][workload] = provenance
        if not old_prompts:
            manifest["prompts"].extend(prompt for prompt, _ in prompts)
        for prompt, tokens in prompts:
            destination = output / prompt["id"]
            atomic_write(destination / "token_ids.npy", lambda stream: np.save(stream, tokens, allow_pickle=False))
            write_json(destination / "prompt.json", prompt)
    manifest["prompts"].sort(key=lambda row: (row["workload"], row["split"], row["split_index"]))
    write_json(path, manifest)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--checkpoint", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--pg-index", type=Path)
    parser.add_argument("--pg-dir", type=Path)
    parser.add_argument("--ruler-source", type=Path)
    parser.add_argument("--essay-dir", type=Path)
    parser.add_argument("--nltk-data", type=Path)
    parser.add_argument("--follow-up", action="store_true", help="prepare the next eight unused prompts per workload")
    args = parser.parse_args()
    pg = (args.pg_index, args.pg_dir)
    ruler = (args.ruler_source, args.essay_dir, args.nltk_data)
    if any(pg) != all(pg) or any(ruler) != all(ruler) or not (all(pg) or all(ruler)):
        parser.error("supply both --pg-index and --pg-dir, or all of --ruler-source, --essay-dir, --nltk-data")
    existing_path = args.output / "manifest.json"
    cohort = "follow-up" if args.follow_up else None
    if existing_path.exists() and json.loads(existing_path.read_text()).get("cohort") != cohort:
        parser.error("use a separate output directory for the follow-up cohort")
    verify_files(args.checkpoint, TOKENIZER_SHA256)
    tokenizer = Tokenizer.from_file(str(args.checkpoint / "tokenizer.json"))
    workloads = {}
    if all(pg):
        workloads["pg19"] = make_pg19(tokenizer, *pg, follow_up=args.follow_up)
    if all(ruler):
        workloads["ruler"] = make_ruler(
            tokenizer, args.checkpoint.resolve(), *ruler, args.output.resolve(), follow_up=args.follow_up
        )
    publish(args.output, workloads, follow_up=args.follow_up)


if __name__ == "__main__":
    main()
