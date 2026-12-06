"""Build the larger, disjoint ReKV validation panel from pinned public sources."""
import argparse
from hashlib import sha256
import importlib.metadata
import json
from pathlib import Path
import sys

import numpy as np
from tokenizers import Tokenizer


ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "scripts"))
import capture_kv_context_ladder as ladder
from kv_trace_provenance import cohort_manifest


PROMPTS = (
    ("original", "pg19-test-3754"),
    ("original", "pg19-test-3890"),
    ("follow-up", "pg19-test-5962"),
    ("follow-up", "pg19-test-6412"),
    ("original", "ruler-niah_multikey_1-seed-06"),
    ("original", "ruler-niah_multikey_1-seed-07"),
    ("follow-up", "ruler-niah_multikey_1-seed-14"),
    ("follow-up", "ruler-niah_multikey_1-seed-15"),
)
CONTEXT = 32768


def digest_ids(ids):
    return sha256(np.asarray(ids, dtype="<u4").tobytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sources", type=Path, required=True)
    parser.add_argument("--checkpoint", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    for name, expected in (("nltk", "3.9.1"), ("wonderwords", "2.2.0")):
        if importlib.metadata.version(name) != expected:
            raise RuntimeError(f"{name} must be {expected} to reproduce the RULER generator")
    args.output.mkdir(parents=True, exist_ok=False)
    ladder.verify_files(args.checkpoint, ladder.TOKENIZER_SHA256)
    tokenizer = Tokenizer.from_file(str(args.checkpoint / "tokenizer.json"))
    original = {cohort: cohort_manifest(ROOT / "artifacts", cohort) for cohort in ("original", "follow-up")}
    selected = [(cohort, original[cohort][name]) for cohort, name in PROMPTS]
    ruler = [(cohort, prompt) for cohort, prompt in selected if prompt["workload"] == "ruler"]
    generated = ladder.ruler_inputs(tokenizer, args.checkpoint, args.sources, args.output, ruler, (16384, CONTEXT))
    sources = []
    for _, prompt in selected:
        name = prompt["id"]
        if prompt["workload"] == "pg19":
            ids, provenance = ladder.prepare_pg(tokenizer, args.sources, prompt, CONTEXT)
        else:
            original_ids, original_provenance = generated[(16384, name)]
            if (digest_ids(original_ids) != prompt["token_ids_sha256_le_u32"]
                    or original_provenance["generated_prompt_utf8_sha256"] != prompt["generated_prompt_utf8_sha256"]):
                raise ValueError(f"16K source did not match the pinned prompt {name}")
            ids, provenance = generated[(CONTEXT, name)]
        tokens = np.asarray(ids, dtype="<u4")
        source = {
            "id": f"{name}-{CONTEXT}",
            "workload": prompt["workload"],
            "rows": len(tokens),
            "prefill_length": len(tokens) - 4,
            "query_positions": list(range(len(tokens) - 4, len(tokens))),
            "token_ids_sha256_le_u32": digest_ids(tokens),
            **provenance,
        }
        path = args.output / source["id"]
        path.mkdir()
        np.save(path / "token_ids.npy", tokens, allow_pickle=False)
        sources.append(source)
        print(source["id"], len(tokens), flush=True)
    base = json.loads((ROOT / "artifacts/kv_decoder_context_ladder_manifest.json").read_bytes())
    manifest = {
        "schema": 1,
        "kind": "expanded public ReKV validation token inputs",
        "model": base["model"],
        "revision": base["revision"],
        "checkpoint_sha256": {k: base["checkpoint_sha256"][k]
                              for k in ("config.json", "model.safetensors")},
        "tokenizers": importlib.metadata.version("tokenizers"),
        "prompts": sources,
    }
    data = json.dumps(manifest, indent=2).encode() + b"\n"
    (args.output / "prepared.json").write_bytes(data)
    print("token manifest SHA-256", sha256(data).hexdigest(), flush=True)


if __name__ == "__main__":
    main()
