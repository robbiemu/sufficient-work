#!/usr/bin/env python3
r"""Capture inputs and weights for two Qwen2.5-0.5B linear projections.

Obtain the six pinned checkpoint files with the Hugging Face CLI:

    hf download Qwen/Qwen2.5-0.5B config.json merges.txt model.safetensors \
        tokenizer.json tokenizer_config.json vocab.json \
        --revision 060db6499f32faf8b98477b0a26969ef7d8b9987 --local-dir CHECKPOINT
    python scripts/capture_hadamard_layers.py --checkpoint CHECKPOINT --output fixture.npz

The capture uses NumPy, PyTorch, Transformers, safetensors, and tokenizers.
The NPZ stores the runtime and file digests in its metadata_json entry.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import platform
import tempfile
from pathlib import Path
from textwrap import dedent

import numpy as np
import safetensors
import tokenizers
import torch
import transformers
from safetensors import safe_open
from transformers import AutoModelForCausalLM, AutoTokenizer


MODEL_ID = "Qwen/Qwen2.5-0.5B"
REVISION = "060db6499f32faf8b98477b0a26969ef7d8b9987"
CHECKPOINT_SHA256 = {
    "config.json": "479dcf0c5286339e41ad3992cd08ae88a467c4187587936248e2b7c96283484b",
    "merges.txt": "599bab54075088774b1733fde865d5bd747cbcc7a547c5bc12610e874e26f5e3",
    "model.safetensors": "88c142557820ccad55bb59756bfcfcf891de9cc6202816bd346445188a0ed342",
    "tokenizer.json": "c0382117ea329cdf097041132f6d735924b697924d6f6fc3945713e96ce87539",
    "tokenizer_config.json": "c91efca15ceff6e9ee9424db58a6f59cd41294e550a86cbd07e3c1fb500b34f9",
    "vocab.json": "ca10d7e9fb3ed18575dd1e277a2579c16d108e32f27439684afa0e10b1440910",
}
LAYER = 12  # Zero-based, the first layer in the second half of the stack.
PROJECTION_NAMES = (
    f"model.layers.{LAYER}.self_attn.o_proj",
    f"model.layers.{LAYER}.mlp.down_proj",
)
PREFIX_TOKENS = 4
ROWS_PER_DOCUMENT = 32
THREADS = 4

# Original documents. Both prose splits use short expository paragraphs,
# with different subjects. The shifted split uses Python source fragments.
DOCUMENTS = (
    ("cal", "salt-marsh", "A salt marsh changes as the tide rises and falls. Mud exposed at low water holds tiny channels that fill from the creek. Stems slow the moving water so that some suspended sediment settles near the roots instead of draining back out to sea."),
    ("cal", "paper-grain", "Paper has a grain because many of its fibres align as the wet sheet travels through the machine. A fold parallel to that grain usually takes a sharper crease. Bookbinders orient the sheets so that the folded pages open readily near the spine."),
    ("cal", "ferry-ramp", "A ferry ramp has to meet the dock at several different angles over the course of a day. A hinged apron bridges the final gap as the tide moves. Crew members check that the ramp has settled before they signal the next vehicle."),
    ("cal", "copper-roof", "A newly installed copper roof reflects warm orange light between the seams. Rain and air change the surface slowly, and some exposed patches will darken before others. The sheltered metal under a broad overhang usually keeps a different colour for much longer."),
    ("cal", "glasshouse", "A glasshouse gains heat when daylight warms the floor and the benches. During a bright afternoon the vents near the ridge release the warmest air. Opening the lower vents at the same time lets cooler air enter around the edge of the beds."),
    ("cal", "grain-store", "The earliest job at the grain store is to weigh the arriving sacks. A clerk marks each one before the sacks are moved to the platform. Keeping the older stock near the entrance makes it easier to load those sacks onto the outgoing wagon first."),
    ("cal", "survey-marker", "A survey marker set into bedrock can survive long after the nearby fences move. Its position helps a later surveyor connect new measurements to an earlier plan. A written description records the distance from landmarks so the small marker can be found again."),
    ("cal", "bell-tower", "A bell tower carries sound over roofs that would otherwise stand between the bell and its listeners. The open louvres let sound leave the housing while turning aside much of the rain. Standing close to a wall can make the first echo almost indistinguishable from the strike."),
    ("in", "mill-pond", "A mill pond holds water upstream of the wheel so the flow can be steadier than the stream itself. The keeper opens a gate to send water through a narrow race. When the gate closes, the pond can begin to recover while the machinery stands idle."),
    ("in", "observatory-lens", "A large telescope lens takes time to reach the same temperature as the night air. During the change, warm air near the glass can disturb the image of a star. The observer opens the dome early enough for the instrument to cool before measurements begin."),
    ("in", "seed-catalogue", "A seed catalogue can record the harvest time alongside the size and colour of the fruit. This matters when two varieties look much alike on the plate. A grower in a short summer may choose the one that ripens first even if it yields a little less."),
    ("in", "glaze-test", "A potter can place a numbered tile beside the bowls before firing a new mixture of glaze. The tile reveals how the glaze moves on a surface inclined at the same angle. Keeping those samples makes it easier to compare two batches fired on different days."),
    ("in", "town-clock", "The minute hand of a town clock moves through a small angle between successive adjustments. Wind against the long hand can put a noticeable load on the mechanism. A counterweight behind the face helps keep the drive steady through most of the turn."),
    ("in", "orchard-wall", "An orchard wall can absorb sunlight during the afternoon and release some of that warmth in the evening. Gardeners often train branches along wires set just off the stone. The gap leaves space for air to move around the leaves after a rain shower."),
    ("in", "alpine-path", "A stone step cut across an alpine path can direct runoff toward the downhill edge. That helps water leave before it gathers enough speed to carry away gravel. The step needs a clear outlet or the water will carve another channel around it."),
    ("in", "print-register", "A printmaker sets small guides along two edges of the sheet when a picture needs several colours. The guides put the paper in the same place for each pass. Even a slight movement shows up clearly where two sharp outlines are supposed to meet."),
    ("shift", "adjacent-runs", """\
        def adjacent_runs(values):
            runs = []
            for value in values:
                if runs and runs[-1][0] == value:
                    runs[-1][1] += 1
                else:
                    runs.append([value, 1])
            return [(value, count) for value, count in runs]
        """),
    ("shift", "monthly-balance", """\
        def monthly_balance(entries, month):
            totals = {}
            for day, category, amount in entries:
                if day.month != month:
                    continue
                totals[category] = totals.get(category, 0) + amount
            return sorted(totals.items())
        """),
    ("shift", "matrix-diagonal", """\
        def diagonal_totals(matrix):
            size = len(matrix)
            first = sum(matrix[index][index] for index in range(size))
            second = sum(matrix[index][size - index - 1] for index in range(size))
            return first, second
        """),
    ("shift", "word-index", """\
        def word_index(lines):
            index = {}
            for line_number, line in enumerate(lines, start=1):
                words = {word.casefold() for word in line.split()}
                for word in words:
                    index.setdefault(word, []).append(line_number)
            return index
        """),
    ("shift", "vegetable-cart", """\
        cart = {"carrots": 4, "celery": 2, "radishes": 1}
        prices = {"carrots": 75, "celery": 150, "radishes": 90}
        total = sum(prices[name] * count for name, count in cart.items())
        receipt = f"Total: {total // 100}.{total % 100:02d}"
        """),
    ("shift", "rolling-temperature", """\
        def moving_average(readings, window):
            result = []
            for offset in range(len(readings) - window + 1):
                interval = readings[offset : offset + window]
                result.append(sum(interval) / window)
            return result
        """),
    ("shift", "ordered-colours", """\
        swatches = [("ochre", 17), ("indigo", 12), ("green", 17), ("red", 9)]
        ordered = sorted(swatches, key=lambda swatch: (-swatch[1], swatch[0]))
        for name, brightness in ordered:
            print(f"{name:>8} {brightness:02d}")
        """),
    ("shift", "music-filter", """\
        def playlist(tracks, max_duration):
            filtered = [track for track in tracks if track.seconds <= max_duration]
            filtered.sort(key=lambda track: (track.album, track.number))
            return [track.title for track in filtered]
        """),
)


def sha256_file(path):
    digest = hashlib.sha256()
    with path.open("rb") as source:
        for chunk in iter(lambda: source.read(4 * 1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def model_inputs(tokenizer):
    end_position = PREFIX_TOKENS + ROWS_PER_DOCUMENT
    input_ids = []
    for _, document_id, text in DOCUMENTS:
        tokens = tokenizer.encode(dedent(text), add_special_tokens=False)
        if len(tokens) < end_position:
            raise ValueError(f"Document {document_id!r} has only {len(tokens)} tokens")
        input_ids.append(tokens[:end_position])
    return torch.tensor(input_ids, dtype=torch.long)


def projection_inputs(model, projections, input_ids):
    captured = [[] for _ in projections]

    def record_input(target):
        def hook(_module, inputs):
            target.append(inputs[0].detach().clone())

        return hook

    hooks = [
        module.register_forward_pre_hook(record_input(target))
        for module, target in zip(projections, captured)
    ]
    try:
        with torch.inference_mode():
            model.base_model(input_ids=input_ids, use_cache=False)
    finally:
        for hook in hooks:
            hook.remove()

    rows = []
    for module, calls in zip(projections, captured):
        expected_shape = (*input_ids.shape, module.in_features)
        if len(calls) != 1 or calls[0].shape != expected_shape or calls[0].dtype != torch.float32:
            raise RuntimeError(f"Expected one float32 capture of shape {expected_shape} for {module}")
        rows.append(calls[0][:, PREFIX_TOKENS:].reshape(-1, module.in_features).numpy())
    return rows


def save_fixture(output, arrays):
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=output.parent, delete=False) as temporary:
        temporary_path = Path(temporary.name)
    try:
        with temporary_path.open("wb") as handle:
            np.savez(handle, **arrays)
        temporary_path.replace(output)
    finally:
        temporary_path.unlink(missing_ok=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--checkpoint", type=Path, required=True, help="Pinned checkpoint directory")
    parser.add_argument("--output", type=Path, required=True, help="Destination NPZ path")
    args = parser.parse_args()

    for name, expected_digest in CHECKPOINT_SHA256.items():
        digest = sha256_file(args.checkpoint / name)
        if digest != expected_digest:
            raise ValueError(f"SHA-256 for {name} was {digest}, expected {expected_digest}")

    host_platform = platform.platform()
    torch.set_num_threads(THREADS)
    tokenizer = AutoTokenizer.from_pretrained(args.checkpoint, local_files_only=True, use_fast=True)
    model, loading_info = AutoModelForCausalLM.from_pretrained(
        args.checkpoint,
        attn_implementation="eager",
        dtype=torch.float32,
        local_files_only=True,
        output_loading_info=True,
        use_safetensors=True,
    )
    if any(loading_info.values()):
        raise RuntimeError(f"Checkpoint did not load cleanly: {loading_info}")
    model.eval()
    projections = [model.get_submodule(name) for name in PROJECTION_NAMES]
    if any(not isinstance(module, torch.nn.Linear) for module in projections):
        raise TypeError("Each capture target must be a torch.nn.Linear module")

    input_ids = model_inputs(tokenizer)
    inputs = projection_inputs(model, projections, input_ids)
    splits, doc_ids, _ = zip(*DOCUMENTS)
    if len(set(doc_ids)) != len(DOCUMENTS):
        raise ValueError("Document IDs must be unique across all splits")
    arrays = {
        "doc_ids": np.repeat(doc_ids, ROWS_PER_DOCUMENT),
        "splits": np.repeat(splits, ROWS_PER_DOCUMENT),
        "projection_names": np.array(PROJECTION_NAMES),
        "token_ids": input_ids[:, PREFIX_TOKENS:].reshape(-1).numpy(),
        "token_positions": np.tile(np.arange(PREFIX_TOKENS, input_ids.shape[1]), len(DOCUMENTS)),
    }
    projection_metadata = []
    with safe_open(args.checkpoint / "model.safetensors", framework="pt", device="cpu") as checkpoint:
        for index, (name, module, x) in enumerate(zip(PROJECTION_NAMES, projections, inputs)):
            original = checkpoint.get_tensor(f"{name}.weight")
            weight = module.weight.detach()
            if original.dtype != torch.bfloat16 or not torch.equal(weight, original.float()):
                raise RuntimeError(f"Loaded float32 weight for {name} differs from the checkpoint bfloat16 values")
            arrays[f"p{index}_x"] = x
            arrays[f"p{index}_w"] = weight.numpy()
            if module.bias is not None:
                arrays[f"p{index}_b"] = module.bias.detach().numpy()
            projection_metadata.append({"name": name, "weight_shape": list(weight.shape), "bias": module.bias is not None})

    if any(not np.isfinite(array).all() for key, array in arrays.items() if key.startswith(("p0_", "p1_"))):
        raise RuntimeError("Captured projection arrays must be finite")
    metadata = {
        "model_id": MODEL_ID,
        "revision": REVISION,
        "source": f"https://huggingface.co/{MODEL_ID}/tree/{REVISION}",
        "checkpoint_sha256": CHECKPOINT_SHA256,
        "checkpoint_weight_dtype": "bfloat16",
        "capture_dtype": "float32",
        "device": "cpu",
        "attention_implementation": "eager",
        "layer_zero_based": LAYER,
        "projections": projection_metadata,
        "prefix_tokens": PREFIX_TOKENS,
        "rows_per_document": ROWS_PER_DOCUMENT,
        "documents_per_split": {split: splits.count(split) for split in ("cal", "in", "shift")},
        "styles": {"cal": "English expository prose", "in": "English expository prose", "shift": "Python source"},
        "versions": {
            "platform": host_platform,
            "python": platform.python_version(),
            "numpy": np.__version__,
            "safetensors": safetensors.__version__,
            "tokenizers": tokenizers.__version__,
            "torch": torch.__version__,
            "torch_threads": torch.get_num_threads(),
            "transformers": transformers.__version__,
        },
    }
    arrays["metadata_json"] = np.array(json.dumps(metadata, sort_keys=True))
    save_fixture(args.output, arrays)
    print(json.dumps({**metadata, "fixture_sha256": sha256_file(args.output)}, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
