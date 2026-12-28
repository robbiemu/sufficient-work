"""Pinned model, standardized capped prompts, and capture metadata."""
from collections import Counter
import hashlib
import json
import os
from pathlib import Path
import time

import torch

from night_guard import poll

REVISION = "060db6499f32faf8b98477b0a26969ef7d8b9987"
DIGEST = {
    "config.json": "479dcf0c5286339e41ad3992cd08ae88a467c4187587936248e2b7c96283484b",
    "merges.txt": "599bab54075088774b1733fde865d5bd747cbcc7a547c5bc12610e874e26f5e3",
    "model.safetensors": "88c142557820ccad55bb59756bfcfcf891de9cc6202816bd346445188a0ed342",
    "tokenizer.json": "c0382117ea329cdf097041132f6d735924b697924d6f6fc3945713e96ce87539",
    "tokenizer_config.json": "c91efca15ceff6e9ee9424db58a6f59cd41294e550a86cbd07e3c1fb500b34f9",
    "vocab.json": "ca10d7e9fb3ed18575dd1e277a2579c16d108e32f27439684afa0e10b1440910",
}
PANEL_SHA = "a27ff41ab8aa9d3f87d819a6ab528d41064d396a6bb56a9972cf2ecf6dcba041"
DRAW_SHA = "b0891e06c09b6960dc71267fab367da3caf2bd888943a47bc1eb208afdd965ec"
LIMIT = 64
PAD = 151643
SCRIPTS = Path(__file__).resolve().parent


def digest(path):
    with Path(path).open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def fingerprint(obj):
    return hashlib.sha256(json.dumps(obj, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def dump(path, obj):
    with Path(path).open("x") as f:
        json.dump(obj, f, sort_keys=True, separators=(",", ":"), allow_nan=False)
        f.write("\n")


def prepare(inputs, draw_path):
    poll()
    torch.set_num_threads(1)
    torch.set_num_interop_threads(1)
    torch.set_float32_matmul_precision("highest")
    assert torch.get_num_threads() == 1 and not torch.cuda.is_available()
    root = Path(os.environ["INPUT"]) / "checkpoint"
    start = time.perf_counter()
    assert digest(inputs) == PANEL_SHA and digest(draw_path) == DRAW_SHA
    assert all(digest(root / k) == v for k, v in DIGEST.items())
    data = json.loads(Path(inputs).read_bytes())
    draws = json.loads(Path(draw_path).read_bytes())
    assert data["draw_digest"] == DRAW_SHA
    checked = time.perf_counter()
    from tokenizers import Tokenizer
    tok = Tokenizer.from_file(str(root / "tokenizer.json"))
    tok.no_padding()
    tok.no_truncation()
    code = lambda t: tok.encode(t, add_special_tokens=False).ids
    letters = [code(" " + c) for c in "ABCD"]
    assert all(len(t) == 1 for t in letters) and len(set(x[0] for x in letters)) == 4
    meta = dict(revision=REVISION, checkpoint=DIGEST, panels_sha256=PANEL_SHA, draw_sha256=DRAW_SHA,
                label_ids=[x[0] for x in letters], checks_s=checked-start, tokenizer_s=time.perf_counter()-checked,
                torch=torch.__version__, threads=torch.get_num_threads(), data_sha256=digest(__file__),
                guard_sha256=digest(SCRIPTS / "night_guard.py"))
    return root, data, draws, code, meta


def encode(rows, code, letters):
    """Keep all six marker chunks intact. Allocate spare space 2:1:1:1:1 in order."""
    marks = [code(x) for x in ["Question:", "\nA.", "\nB.", "\nC.", "\nD.", "\nAnswer:"]]
    capacity = LIMIT - sum(map(len, marks))
    assert capacity >= 6
    encoded = []
    for row in rows:
        pieces = [code(" " + s.strip()) for s in [row["question"], *row["choices"]]]
        original = sum(map(len, pieces)) + LIMIT - capacity
        keep = [0] * 5
        left = min(capacity, sum(map(len, pieces)))
        while left:
            for j in [0, 0, 1, 2, 3, 4]:
                if left and keep[j] < len(pieces[j]):
                    keep[j] += 1
                    left -= 1
        ids = []
        for j, p in enumerate(pieces):
            ids.extend(marks[j])
            ids.extend(p[:keep[j]])
        ids.extend(marks[-1])
        assert len(ids) == min(original, LIMIT)
        encoded.append((ids, letters[row["answer"]], original, keep))
    return encoded


def describe(enc):
    return dict(token_sha256=fingerprint(enc), rows=len(enc), truncated=sum(e[2] > LIMIT for e in enc),
                input_tokens=sum(len(e[0]) for e in enc), original_tokens=sum(e[2] for e in enc),
                answer_counts=dict(sorted(Counter(e[1] for e in enc).items())))


def tensors(rows):
    ids = torch.full((len(rows), LIMIT), PAD, dtype=torch.long)
    for j, e in enumerate(rows):
        ids[j, :len(e[0])] = torch.tensor(e[0], dtype=torch.long)
    last = torch.tensor([len(e[0])-1 for e in rows], dtype=torch.long)
    target = torch.tensor([e[1] for e in rows], dtype=torch.long)
    return ids, last, target


def load_model(root, meta):
    poll(force=True)
    start = time.perf_counter()
    import transformers
    from transformers import AutoModelForCausalLM
    model, info = AutoModelForCausalLM.from_pretrained(
        root, local_files_only=True, use_safetensors=True, dtype=torch.float32,
        attn_implementation="eager", output_loading_info=True,
    )
    if any(info.values()):
        raise ValueError(list(k for k, v in info.items() if v))
    model.eval().requires_grad_(False)
    w = model.get_output_embeddings().weight
    assert w is model.get_input_embeddings().weight
    assert w.shape == (151936, 896) and w.dtype == torch.float32 and w.device.type == "cpu"
    assert len(model.model.layers) == 24
    meta.update(transformers=transformers.__version__, num_params=sum(p.numel() for p in model.parameters()),
                load_s=time.perf_counter()-start)
    return model
