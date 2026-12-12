"""Reconstruct the code input and compare the real native SDPA operands to the deposit."""

import argparse
from collections import Counter
from hashlib import file_digest, sha256
from importlib.metadata import version
import json
from pathlib import Path
import platform
import runpy

import numpy as np
import torch
from transformers import AutoModelForCausalLM, AutoTokenizer
from transformers.integrations import sdpa_attention
from transformers.models.qwen3 import modeling_qwen3


HERE = Path(__file__).resolve().parent
SEARCH = HERE.parents[1]
CAPTURE = SEARCH / "aggregate-native" / "capture"
MANIFEST = "41ed59bfd7f053c6d0ffc51f4ab325721513b55bb18fa70a7c66a42a6ec60bb0"
REVISION = "c1899de289a04d12100db370d81485cdf75e47ca"
PRIOR_REPLAY = "be72ff47beb0037971eaf2ecda259f471884d7467ab1d5b79340d2d9997d96fc"
PRIOR_PROVENANCE = "ec1214d482efdcd624e2d06d728776fce6a26b11a412c4a4188eef17698ecc5c"
LAYERS = (0, 13, 27)
POSITIONS = (4096, 4097, 16384, 16385)
USED = 16386


def file_hash(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def prior_checker(filename, digest):
    """Use the sealed review functions, whose hook is independent of the producer."""
    path = HERE.parent / "heldout-capture" / filename
    assert file_hash(path) == digest
    return runpy.run_path(str(path))


def reconstruct_tokens(tokenizer, manifest):
    # Interpret the plan literally: the two extra line feeds go between the files.
    names = ["Lib/ast.py", "Lib/asyncio/base_events.py"]
    sections = []
    for name in names:
        header = f"# Source: CPython v3.12.0/{name}\n\n".encode("ascii")
        sections.append(header + (CAPTURE / "sources" / name).read_bytes())
    planned = b"\n\n".join(sections)
    deposited = (CAPTURE / "cpython-v3.12.0.txt").read_bytes()
    assert deposited == planned + b"\n\n"
    assert sha256(deposited).hexdigest() == manifest["text_sha256"]
    assert b"\r" not in deposited
    source_text = planned.decode("utf-8")
    args = dict(add_special_tokens=False, return_attention_mask=False, verbose=False)
    encoding = tokenizer(source_text, return_offsets_mapping=True, **args)
    from_plan = encoding["input_ids"]
    from_deposit = tokenizer(deposited.decode("utf-8"), **args)["input_ids"]
    assert len(from_plan) > USED and len(from_deposit) > USED
    assert from_plan[:USED] == from_deposit[:USED]
    ids = np.load(CAPTURE / "input-ids.npy", allow_pickle=False)
    assert ids.dtype.str == "<u4" and ids.shape == (USED,)
    assert np.array_equal(np.array(from_plan[:USED], dtype="<u4"), ids)
    assert file_hash(CAPTURE / "input-ids.npy") == manifest["input_ids_sha256"]
    assert not (set(ids.tolist()) & set(tokenizer.all_special_ids))
    end_char = encoding["offset_mapping"][USED - 1][1]
    prefix_bytes = source_text[:end_char].encode("utf-8")
    decoded = tokenizer.decode(ids.tolist(), clean_up_tokenization_spaces=False)
    assert decoded.encode("utf-8") == prefix_bytes
    second_start = len(sections[0]) + 2
    second_body_start = second_start + len(f"# Source: CPython v3.12.0/{names[1]}\n\n".encode("ascii"))
    assert len(prefix_bytes) <= len(planned)
    prior_overlaps = {}
    for name in ("native-screen", "heldout-native"):
        prior = SEARCH / name / "capture"
        expected = json.loads((prior / "manifest.json").read_bytes())["input_ids_sha256"]
        assert file_hash(prior / "input-ids.npy") == expected
        other = np.load(prior / "input-ids.npy", allow_pickle=False)
        assert ids.shape == other.shape and ids.dtype == other.dtype
        unequal = np.flatnonzero(ids != other)
        assert len(unequal)
        prior_overlaps[name] = {"first_different_id_position": int(unequal[0]),
                                "aligned_different_ids": int(len(unequal))}
    return ids, {
        "source_order": names, "literal_between_only_text_bytes": len(planned),
        "literal_between_only_text_sha256": sha256(planned).hexdigest(),
        "literal_between_only_total_tokens": len(from_plan),
        "deposited_text_bytes": len(deposited), "deposited_extra_final_LF_bytes": 2,
        "deposited_text_sha256": manifest["text_sha256"], "deposited_total_tokens": len(from_deposit),
        "consumed_tokens": USED, "consumed_special_ids": 0, "consumed_text_bytes": len(prefix_bytes),
        "consumed_text_sha256": sha256(prefix_bytes).hexdigest(),
        "second_source_header_start_byte": second_start, "second_source_body_start_byte": second_body_start,
        "consumed_second_source_body_bytes": max(0, len(prefix_bytes) - second_body_start),
        "first_16386_ids_match_both_forms_and_archive": True,
        "input_ids_npy_sha256": manifest["input_ids_sha256"],
        "compared_with_prior_archived_token_ids": prior_overlaps,
    }


def run(snapshot):
    assert file_hash(CAPTURE / "manifest.json") == MANIFEST
    manifest = json.loads((CAPTURE / "manifest.json").read_bytes())
    assert snapshot.name == manifest["revision"] == REVISION
    assert manifest["model"] == "Qwen/Qwen3-0.6B"
    files = {p.name: file_hash(p) for p in sorted(snapshot.iterdir()) if p.is_file()}
    assert len(files) == 9 and files == manifest["model_files"]
    assert file_hash(Path(modeling_qwen3.__file__)) == manifest["rotary_source_sha256"]
    versions = {name: version(name) for name in manifest["versions"]}
    assert versions == manifest["versions"]
    assert platform.python_version() == manifest["python"]
    assert platform.platform() == manifest["platform"]
    assert torch.backends.cpu.get_cpu_capability() == manifest["torch_cpu_capability"]
    torch.set_num_threads(4)
    torch.set_num_interop_threads(1)
    torch.manual_seed(0)
    assert torch.get_num_threads() == manifest["threads"] == 4
    assert torch.get_num_interop_threads() == 1 and manifest["seed"] == 0
    prior = prior_checker("capture_check.py", PRIOR_REPLAY)
    prior_provenance = prior_checker("provenance_check.py", PRIOR_PROVENANCE)
    assert prior["LAYERS"] == LAYERS and prior["POSITIONS"] == POSITIONS
    signed_zero = torch.tensor([0x0000, 0x8000], dtype=torch.uint16).view(torch.bfloat16)
    assert torch.equal(signed_zero[:1], signed_zero[1:])
    assert not prior["same_bf16_words"](signed_zero[:1], signed_zero[1:])
    expected_negative = np.array([0x8000], dtype="<u2")
    try:
        prior["checked_words"](signed_zero[:1], expected_negative)
    except AssertionError:
        pass
    else:
        raise AssertionError("The archive comparator accepted positive zero as negative zero")
    tokenizer = AutoTokenizer.from_pretrained(snapshot, local_files_only=True, trust_remote_code=False)
    assert tokenizer.is_fast
    ids, source = reconstruct_tokens(tokenizer, manifest)
    model = AutoModelForCausalLM.from_pretrained(
        snapshot, torch_dtype=torch.bfloat16, attn_implementation="sdpa",
        local_files_only=True, trust_remote_code=False).eval()
    assert all(p.device.type == "cpu" and p.dtype == torch.bfloat16 for p in model.parameters())
    assert all(not module.training for module in model.modules())
    assert model.config._attn_implementation == manifest["attention_implementation"] == "sdpa"
    assert len(model.model.layers) == 28 and model.config.num_key_value_heads == 8
    assert model.config.num_attention_heads == 16 and model.config.head_dim == 128
    archives = {}
    for layer in LAYERS:
        name = f"layer-{layer:02}.npz"
        archives[layer] = prior_provenance["check_archive"](CAPTURE, name, manifest["captures"][name])
    steps, observations = prior["replay"](model, ids, archives)
    assert [(s["end_exclusive"], s["rows"]) for s in steps] == [
        (s["position_after"], s["step_length"]) for s in manifest["steps"]]
    assert [(o["query_position"], o["layer"]) for o in observations] == [
        (position, layer) for position in POSITIONS for layer in LAYERS]
    assert all(o["cache_rows"] == o["query_position"] + 1 for o in observations)
    assert all(len(o["SDPA_query_sha256_heads_0_1"]) == 2 for o in observations)
    masks = Counter()
    for step in steps:
        masks[step["mask"]] += step["SDPA_calls_checked"]
    assert sorted(masks.values()) == [28, 112, 420]
    assert sum(masks.values()) == 560
    return {
        "capture_manifest_sha256": MANIFEST, "reused_independent_replay_sha256": PRIOR_REPLAY,
        "reused_independent_archive_inspector_sha256": PRIOR_PROVENANCE,
        "snapshot_revision": REVISION, "model": manifest["model"], "snapshot_files_sha256": files,
        "model_weight_header": prior_provenance["check_model_header"](snapshot / "model.safetensors"),
        "python": platform.python_version(), "platform": platform.platform(),
        "versions": dict(versions, tokenizers=version("tokenizers")),
        "CPU_capability": manifest["torch_cpu_capability"], "threads": torch.get_num_threads(),
        "interop_threads": torch.get_num_interop_threads(), "seed": 0,
        "model_class": type(model).__name__, "tokenizer_class": type(tokenizer).__name__,
        "qwen3_source_sha256": manifest["rotary_source_sha256"],
        "transformers_sdpa_adapter_sha256": file_hash(Path(sdpa_attention.__file__)),
        "signed_zero_control": {"BF16_numeric_equality": True, "repeated_head_word_equality": False,
                                "archive_word_equality": False},
        "input": source, "steps": steps, "SDPA_calls_checked_by_mask": dict(masks),
        "SDPA_calls_checked": sum(masks.values()), "matched_query_vectors": 2 * len(observations),
        "matched_complete_KV_prefix_pairs_at_SDPA_and_returned_cache": len(observations),
        "observations": observations,
    }


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this audit with Python assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("snapshot", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(args.snapshot), indent=2) + "\n")
