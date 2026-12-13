"""Recapture at the PyTorch SDPA boundary using a local pinned model snapshot."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
import torch
import torch.nn.functional as functional
from transformers import AutoModelForCausalLM, AutoTokenizer
from transformers.integrations import sdpa_attention
from transformers.models.qwen3 import modeling_qwen3


SCREEN = Path(__file__).resolve().parents[2] / "native-screen"
POSITIONS = (4096, 4097, 16384, 16385)
LAYERS = (0, 13, 27)


def file_hash(path):
    with Path(path).open("rb") as stream:
        import hashlib
        return hashlib.file_digest(stream, "sha256").hexdigest()


def checked_words(tensor, expected):
    assert tensor.device.type == "cpu" and tensor.dtype == torch.bfloat16
    words = tensor.contiguous().view(torch.uint16).numpy()
    assert np.array_equal(words, expected)
    return sha256(words.tobytes()).hexdigest()


def run(snapshot):
    manifest = json.loads((SCREEN / "capture/manifest.json").read_text())
    assert snapshot.name == manifest["revision"]
    files = {name: file_hash(snapshot / name) for name in manifest["model_files"]}
    assert files == manifest["model_files"]
    assert file_hash(modeling_qwen3.__file__) == manifest["rotary_source_sha256"]
    torch.set_num_threads(4)
    torch.set_num_interop_threads(1)
    torch.manual_seed(0)
    tokenizer = AutoTokenizer.from_pretrained(snapshot, local_files_only=True, trust_remote_code=False)
    book = (SCREEN / "capture/gutenberg-11.txt").read_text(encoding="utf-8")
    ids = tokenizer.encode(book, add_special_tokens=False)[:16386]
    stored_ids = np.load(SCREEN / "capture/input-ids.npy", allow_pickle=False)
    assert np.array_equal(ids, stored_ids)
    model = AutoModelForCausalLM.from_pretrained(
        snapshot, torch_dtype=torch.bfloat16, attn_implementation="sdpa",
        local_files_only=True, trust_remote_code=False,
    ).eval()
    assert all(p.device.type == "cpu" and p.dtype == torch.bfloat16 for p in model.parameters())
    assert model.config.num_attention_heads == 16 and model.config.num_key_value_heads == 8
    assert model.config.head_dim == 128 and len(model.model.layers) == 28
    archived = {}
    for layer in LAYERS:
        with np.load(SCREEN / f"capture/layer-{layer:02}.npz", allow_pickle=False) as z:
            archived[layer] = {k: z[k] for k in z.files}
        assert list(archived[layer]["query_positions"]) == list(POSITIONS)

    observations = []
    steps = []
    native = functional.scaled_dot_product_attention
    selected = {}
    layer = 0
    start = 0
    end = 0

    def sdpa(query, key, value, **kwargs):
        nonlocal layer
        assert query.shape == (1, 16, end - start, 128)
        assert key.shape == value.shape == (1, 16, end, 128)
        assert kwargs["scale"] == 128 ** -0.5 and kwargs["dropout_p"] == 0
        if layer == 0:
            mask = kwargs["attn_mask"]
            if mask is None:
                assert (start == 0 and kwargs["is_causal"]) or (end - start == 1 and not kwargs["is_causal"])
                kind = "causal flag" if kwargs["is_causal"] else "single token, complete prefix"
            else:
                assert mask.shape == (1, 1, end - start, end)
                allowed = torch.arange(end)[None, :] <= torch.arange(start, end)[:, None]
                assert torch.equal(mask[0, 0] == 0, allowed)
                assert torch.all(mask[0, 0][~allowed] == torch.finfo(mask.dtype).min)
                kind = "explicit causal mask"
            steps.append({"start": start, "rows": end - start, "attention_mask": kind})
        if start in POSITIONS and layer in LAYERS:
            assert end == start + 1
            expected = archived[layer]
            idx = POSITIONS.index(start)
            assert torch.equal(key[0, 0], key[0, 1]) and torch.equal(value[0, 0], value[0, 1])
            selected[layer] = {
                "layer": layer, "query_position": start, "cache_rows": end,
                "sdpa_Q_group_sha256": checked_words(query[0, :2, 0], expected["query_words"][idx]),
                "sdpa_K_prefix_sha256": checked_words(key[0, 0], expected["key_words"][:end]),
                "sdpa_V_prefix_sha256": checked_words(value[0, 0], expected["value_words"][:end]),
            }
        layer += 1
        return native(query, key, value, **kwargs)

    past = None
    functional.scaled_dot_product_attention = sdpa
    try:
        with torch.inference_mode():
            for end in [1024, 2048, 3072, 4096, 4097, 4098, *range(5122, 15363, 1024),
                        16384, 16385, 16386]:
                layer = 0
                selected = {}
                out = model.model(input_ids=torch.tensor([ids[start:end]]), past_key_values=past,
                                  use_cache=True, return_dict=True)
                past = out.past_key_values
                assert layer == 28 and past.get_seq_length() == end
                if start in POSITIONS:
                    assert set(selected) == set(LAYERS)
                    for number in LAYERS:
                        k, v = past[number]
                        assert k.shape == v.shape == (1, 8, end, 128)
                        record = selected[number]
                        assert checked_words(k[0, 0], archived[number]["key_words"][:end]) == record["sdpa_K_prefix_sha256"]
                        assert checked_words(v[0, 0], archived[number]["value_words"][:end]) == record["sdpa_V_prefix_sha256"]
                        observations.append(record)
                start = end
                del out
    finally:
        functional.scaled_dot_product_attention = native
    assert len(observations) == 12 and len(steps) == 20
    return {"snapshot_revision": snapshot.name, "model_files_verified": files,
            "qwen3_python_sha256": file_hash(modeling_qwen3.__file__),
            "sdpa_adapter_python_sha256": file_hash(sdpa_attention.__file__),
            "text_sha256": file_hash(SCREEN / "capture/gutenberg-11.txt"),
            "token_ids_file_sha256": file_hash(SCREEN / "capture/input-ids.npy"),
            "steps": steps, "observations": observations}


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("snapshot", type=Path)
    ap.add_argument("output", type=Path)
    args = ap.parse_args()
    args.output.write_text(json.dumps(run(args.snapshot), indent=2) + "\n")
