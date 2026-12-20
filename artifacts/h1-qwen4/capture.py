"""Capture Qwen4 layer 0 locally on one CPU thread, using unpadded 60-token rows.

python capture.py --root checkpoint --inputs inputs.npy --out capture

The root contains the original config.json and model.safetensors.index.json
(renamed index.json), tensors.json keyed by checkpoint name with dtype, shape,
sha256, and raw little-endian <name>.bin files. No model download is performed.
"""

import argparse
import hashlib
import json
import math
import os
import platform
import sys
from pathlib import Path
from unittest.mock import patch

os.environ.update(
    OMP_NUM_THREADS="1",
    MKL_NUM_THREADS="1",
    OPENBLAS_NUM_THREADS="1",
    BLIS_NUM_THREADS="1",
    HF_HUB_OFFLINE="1",
    CUDA_VISIBLE_DEVICES="",
)

import numpy as np
import torch
import transformers
from transformers.models.qwen4_moe import configuration_qwen4_moe, modeling_qwen4_moe as qwen


CHECKPOINT = "c93e56b88723044caa5fb44d752795e41f7a0cc8"
REFERENCE = "3949eb255d59da5fcc314d7a328934064b588446"
MODEL_SOURCES = {
    "9ff17dd92320b081b148e2352faa71d75ced1ae7f091bd5929bbba84869bc947": REFERENCE,
    "6e0bac4c340c90ece8ecfceb5e7ce461266c76c5ea762546377bbf83dee0d9ce": "v5.27.1",
}
EMBED = "model.language_model.embed_tokens.weight"
PREFIX = "model.language_model.layers.0."
BATCH = 4
WIDTHS = {"x": 512, "hidden": 2048, "indices": 8, "scores": 8, "gate": 1}


def digest(path, expected=None):
    with open(path, "rb") as file:
        value = hashlib.file_digest(file, "sha256").hexdigest()
    if expected is not None and value != expected:
        raise ValueError(f"SHA-256 mismatch for {path}: {value}")
    return value


class Capture(torch.nn.Module):
    """Stand in for the routed experts after all probes. Discard decoder output."""

    def forward(self, hidden, indices, scores):
        self.hidden, self.indices, self.scores = hidden, indices, scores
        return torch.zeros_like(hidden)

    def before_down(self, module, args):
        self.x = args[0]

    def after_gate(self, module, args, logits):
        self.gate = logits.sigmoid()

    def scored(self, n):
        result = {}
        for name, width in WIDTHS.items():
            t = getattr(self, name)
            dtype = torch.int64 if name == "indices" else torch.float32
            if t.shape != (n * 60, width) or t.dtype != dtype or not t.isfinite().all():
                raise ValueError(f"invalid {name} capture")
            result[name] = t.view(n, 60, width)[:, 48:60]
        return result


def load_model(root, metadata):
    metadata["config_sha256"] = digest(
        root / "config.json", "14f1a7430d1af641c545ad54bff3c0541994dc5a8061cd58245ff6f484a0b1ba"
    )
    metadata["index_sha256"] = digest(
        root / "index.json", "0e83dee470bca51ebfd44394ac57cd7136e3ce497660af7c47c171348242e947"
    )
    text_config = json.loads((root / "config.json").read_text())["text_config"]
    metadata["text_config"] = text_config
    cfg = qwen.Qwen4MoeTextConfig.from_dict(text_config)
    if cfg.layer_types[0] != "linear_attention" or 1 in cfg.ple_layer_ids:
        raise ValueError("expected linear attention and no PLE in layer 0")
    with torch.device("meta"):
        layer = qwen.Qwen4MoeTextDecoderLayer(cfg, layer_idx=0)
    probe = Capture()
    layer.mlp.experts = probe
    layer.mlp.shared_expert.down_proj.register_forward_pre_hook(probe.before_down)
    layer.mlp.shared_expert_gate.register_forward_hook(probe.after_gate)

    metadata["tensors_sha256"] = digest(root / "tensors.json")
    tensors = json.loads((root / "tensors.json").read_text())
    metadata["tensors"] = {}

    def mapped(name, shape):
        entry = tensors[name]
        path = root / f"{name}.bin"
        dtype = {"BF16": torch.bfloat16, "F32": torch.float32}[entry["dtype"]]
        size = math.prod(shape)
        if list(shape) != entry["shape"] or path.stat().st_size != size * dtype.itemsize:
            raise ValueError(f"unexpected tensor dimensions for {name}")
        digest(path, entry["sha256"])
        metadata["tensors"][name] = {k: entry[k] for k in ("shape", "dtype", "sha256")}
        return torch.from_file(str(path), shared=False, size=size, dtype=dtype).view(shape)

    embeddings = mapped(EMBED, (cfg.vocab_size, cfg.hidden_size))
    state = {k: mapped(PREFIX + k, v.shape) for k, v in layer.state_dict().items()}
    if (
        embeddings.dtype != torch.bfloat16
        or state["mlp.shared_expert.down_proj.weight"].dtype != torch.bfloat16
    ):
        raise ValueError("expected BF16 embeddings and shared down projection")
    layer.load_state_dict({k: v.float() for k, v in state.items()}, strict=True, assign=True)
    return cfg, embeddings, layer.eval(), probe


def spot_check(layer, probe, streams, primary):
    # Exercise a distinct attention recurrence on the same first batch.
    with patch.object(
        qwen, "torch_chunk_gated_delta_rule", wraps=qwen.torch_recurrent_gated_delta_rule
    ) as rule:
        layer(streams, position_embeddings=None)
        rule.assert_called_once()
    other = probe.scored(len(streams))
    stats = {"rows": len(streams)}
    for name in ("hidden", "x"):
        reference = primary[name].double()
        delta = other[name].double() - reference
        relative = (delta.norm() / reference.norm()).item()
        stats[name] = {"relative_l2": relative, "max_abs": delta.abs().max().item()}
        if not relative < 1e-3:
            raise ValueError(f"chunked/recurrent discrepancy: {stats}")
    a, b = (values["indices"].sort(dim=-1).values for values in (primary, other))
    stats["different_top8_sets"] = (a != b).any(dim=-1).sum().item()
    return stats


@torch.inference_mode()
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("root", "inputs", "out"):
        parser.add_argument("--" + name, type=Path, required=True)
    args = parser.parse_args()
    torch.set_num_threads(1)
    torch.set_num_interop_threads(1)
    if sys.byteorder != "little":
        raise ValueError("requires little-endian host")
    model_hash = digest(qwen.__file__)
    metadata = {
        "model": "Qwen/Qwen4-35B-A3B",
        "checkpoint": CHECKPOINT,
        "transformers_reference": REFERENCE,
        "modeling_source": MODEL_SOURCES[model_hash],
        "modeling_sha256": model_hash,
        "configuration_sha256": digest(
            configuration_qwen4_moe.__file__,
            "5d714f2a1eed524da9b0d74daf425641733fb5028efb2868760b60660fd7334a",
        ),
        "capture_py_sha256": digest(__file__),
        "inputs_sha256": digest(args.inputs),
        "versions": {
            "python": platform.python_version(),
            "torch": torch.__version__,
            "transformers": transformers.__version__,
            "numpy": np.__version__,
        },
        "machine": platform.machine(),
        "device": "cpu",
        "threads": torch.get_num_threads(),
        "interop_threads": torch.get_num_interop_threads(),
        "batch_size": BATCH,
        "algorithm": "FP32 layer 0, chunked GatedDeltaNet, no cache or padding, no PLE. "
        "x is the shared down_proj input before output gating and expert sum. "
        "w is the widened BF16 weight in [out,in] order. hidden is the expert input. "
        "indices and scores are router top-8 IDs and weights. gate is the shared sigmoid. "
        "Routed expert outputs and all later layers omitted.",
        "positions_zero_based": list(range(48, 60)),
        "outputs": {},
    }
    ids = np.load(args.inputs, allow_pickle=False)
    if ids.dtype != np.int64 or ids.ndim != 2 or ids.shape[1] != 60 or not len(ids):
        raise ValueError("expected a nonempty int64 array of shape (N, 60)")
    cfg, embeddings, layer, probe = load_model(args.root, metadata)
    if ids.min() < 0 or ids.max() >= cfg.vocab_size:
        raise ValueError("token ID outside embedding table")
    arrays = {
        name: np.empty((len(ids), 12, width), np.int64 if name == "indices" else np.float32)
        for name, width in WIDTHS.items()
    }
    arrays["w"] = layer.mlp.shared_expert.down_proj.weight.detach().numpy()
    if arrays["w"].shape != (2048, 512) or not np.isfinite(arrays["w"]).all():
        raise ValueError("invalid shared down projection")
    for start in range(0, len(ids), BATCH):
        batch = torch.from_numpy(ids[start : start + BATCH])
        streams = embeddings[batch].float().repeat(1, 1, cfg.hc_count)
        layer(streams, position_embeddings=None)
        primary = probe.scored(len(batch))
        for name, tensor in primary.items():
            arrays[name][start : start + BATCH] = tensor.numpy()
        if start == 0:
            metadata["first_batch_recurrent_check"] = spot_check(layer, probe, streams, primary)
        if start % 128 == 0:
            print(f"Captured {start + len(batch)}/{len(ids)}", flush=True)
    args.out.mkdir(parents=True, exist_ok=True)
    for name, data in arrays.items():
        path = args.out / f"{name}.npy"
        np.save(path, data, allow_pickle=False)
        metadata["outputs"][path.name] = {
            "dtype": str(data.dtype),
            "shape": list(data.shape),
            "sha256": digest(path),
        }
    (args.out / "capture.json").write_text(
        json.dumps(metadata, indent=2, sort_keys=True, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    main()
