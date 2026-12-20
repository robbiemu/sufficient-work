"""Audit the two frozen parent panels and layer-zero inputs offline.

python check_prefix.py ROOT prefixaudit.json

Rebuild the selected windows from the original archives. Reuse the pinned
Transformers delta-rule kernels only, without the decoder, hooks or capture
scripts. --sample limits prefix replay to four parents per domain and split.
The stored-state checks and source selection always cover both entire panels.
"""

import argparse
import csv
import hashlib
import json
import math
import os
import re
import sys
import tarfile
import unicodedata
from pathlib import Path

os.environ.update(
    OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", BLIS_NUM_THREADS="1",
    RAYON_NUM_THREADS="1", TOKENIZERS_PARALLELISM="false", HF_HUB_OFFLINE="1", CUDA_VISIBLE_DEVICES="",
)

import numpy as np
import tokenizers
import torch
import torch.nn.functional as F
from transformers.models.qwen4_moe import configuration_qwen4_moe, modeling_qwen4_moe as qwen

PINS = {
    "data/parents.json": "3e9ec07ba3773999faa0b466cc2324d23fa33f9c3e2fb0af7c06c8ab49e7561f",
    "capture/capture.json": "1e66f35a3a84d89cc07dfbbd42cc558990f150887de14329a36f3b7d2bab94d8",
    "extra_data/parents.json": "1a1a345c0d2288d0f520ad5aaa327472cde701f7acbcb6e7555a73344a97eb78",
    "extra/capture.json": "f74c8b9fcc985b110034fb9df6fd78265d698957f58dded79d2c5d5e6ec0b112",
}
EMBED = "model.language_model.embed_tokens.weight"
LAYER = "model.language_model.layers.0."
DOMAINS = ("news", "docs", "c")
POSITIONS = list(range(48, 60))


def require(ok, label):
    if not ok:
        raise ValueError(label)


def check(path, expected):
    with open(path, "rb") as f:
        require(hashlib.file_digest(f, "sha256").hexdigest() == expected, path)


def fingerprint(text):
    return hashlib.sha256(text.encode()).hexdigest()


def normalized(text):
    return fingerprint(" ".join(unicodedata.normalize("NFKC", text).casefold().split()))


def documents(root):
    """Both extra cutoffs are reached in the first tier (library and Git root)."""
    docs = {"news": {}, "docs": {}, "c": {}, "git": {}}
    with (root / "news.csv").open(encoding="utf8", newline="") as f:
        for i, (_, title, body) in enumerate(csv.reader(f)):
            docs["news"][f"ag-test/{i}"] = (title + "\n" + body, normalized(title))
    for name in ("python.tar.xz", "git.tar.xz"):
        with tarfile.open(root / name, "r|xz") as archive:
            for member in archive:
                if not member.isfile():
                    continue
                path = member.name
                if re.fullmatch(r"Python-3\.12\.10/Doc/library/[^/]+\.rst", path):
                    key = "docs"
                elif re.fullmatch(r"Python-3\.12\.10/(Modules|Objects|Python)/[^/]+\.c", path):
                    if "test" in Path(path).name.lower():
                        continue
                    key = "c"
                elif re.fullmatch(r"git-2\.49\.0/[^/]+\.c", path):
                    key = "git"
                else:
                    continue
                require(path not in docs[key], "duplicate archive member")
                docs[key][path] = (archive.extractfile(member).read().decode(errors="replace"), None)
    return docs


def spans(ids, length):
    return {row.tobytes() for row in np.lib.stride_tricks.sliding_window_view(ids, length)}


def longest_overlap(a, b):
    # The length-16 exclusion has already been checked on every pair of rows.
    lo, hi = 0, 16
    while hi > lo + 1:
        n = (lo + hi) // 2
        left = set().union(*(spans(ids, n) for ids in a))
        if any(not left.isdisjoint(spans(ids, n)) for ids in b):
            lo = n
        else:
            hi = n
    return lo


def parents(root, receipts):
    pilot, extra = (receipts[d + "/parents.json"] for d in ("data", "extra_data"))
    require(extra["pilot_parents_sha256"] == PINS["data/parents.json"], "pilot manifest")
    require(extra["pilot_inputs_sha256"] == pilot["inputs_sha256"], "pilot inputs")
    for receipt in (pilot, extra):
        for name, sha in receipt["sources"].items():
            check(root / name, sha)
        require(receipt["tokenizers"] == tokenizers.__version__, "tokenizers")
    tok = tokenizers.Tokenizer.from_file(str(root / "tokenizer.json"))
    require(tok.padding is None and tok.truncation is None, "tokenizer settings")
    docs = documents(root)
    names, hashes, titles, used = set(), set(), set(), set()
    panels = {}
    for key, receipt, directory, count, order, window in (
        ("capture", pilot, "data", 160, "h1-qwen4-order-v1/", "h1-qwen4-window-v1/"),
        ("extra", extra, "extra_data", 128, "h1-qwen4-external-v1/order/", "h1-qwen4-external-v1/window/"),
    ):
        source = root / directory / "inputs.npy"
        check(source, receipt["inputs_sha256"])
        inputs = panels[key] = np.load(source, allow_pickle=False)
        require(inputs.shape == (3 * count, 60) and inputs.dtype == np.int64, source)
        require(0 <= inputs.min() and inputs.max() < 248320 and not (inputs == 248044).any(), "IDs")
        records = receipt["parents"]
        require(len(records) == len(inputs), "row count")
        for j, domain in enumerate(DOMAINS):
            candidates = docs["git" if key == "extra" and domain == "c" else domain]
            rejected = dict(duplicate=0, short=0, span=0)
            taken = 0
            for name in sorted(candidates, key=lambda path: fingerprint(order + path)):
                text, title = candidates[name]
                doc = normalized(text)
                if name in names or doc in hashes or title in titles:
                    rejected["duplicate"] += 1
                    continue
                ids = tok.encode(text, add_special_tokens=False).ids
                if len(ids) < 64:
                    rejected["short"] += 1
                    continue
                offset = int(fingerprint(window + name), 16) % (len(ids) - 59)
                row = np.array(ids[offset : offset + 60], dtype="<i8")
                pieces = spans(row, 16)
                if not pieces.isdisjoint(used):
                    rejected["span"] += 1
                    continue
                cal = key == "capture" and taken < 16
                i = j * 128 + taken if key == "extra" else (j * 16 if cal else 32 + j * 144) + taken
                expected = dict(
                    domain=domain, parent=name, split="cal" if cal else "test", normalized=doc,
                    title_hash=title, offset=offset, tokens=len(ids),
                    input_sha256=hashlib.sha256(row.tobytes()).hexdigest(),
                )
                if key == "extra":
                    expected["index"] = i
                require(expected == records[i] and np.array_equal(inputs[i], row), (key, i))
                names.add(name)
                hashes.add(doc)
                if title is not None:
                    titles.add(title)
                used.update(pieces)
                taken += 1
                if taken == count:
                    break
            require(taken == count and rejected == receipt["rejected"][domain], (key, domain, rejected))
    a, b = panels.values()
    summary = dict(
        distinct_parents=len(names), distinct_normalized_documents=len(hashes),
        distinct_news_titles=len(titles), distinct_16_token_spans=len(used),
        spans_examined=(len(a) + len(b)) * 45, cross_window_16_token_overlaps=0,
        longest_shared_tokens=dict(
            calibration_to_test=longest_overlap(a[:48], a[48:]),
            calibration_to_extra=longest_overlap(a[:48], b),
            test_to_extra=longest_overlap(a[48:], b),
        ),
    )
    return panels, summary


def load_weights(root, meta):
    check(qwen.__file__, meta["modeling_sha256"])
    check(configuration_qwen4_moe.__file__, meta["configuration_sha256"])
    for key in ("config", "index", "tensors"):
        check(root / (key + ".json"), meta[key + "_sha256"])
    cfg = json.loads((root / "config.json").read_text())["text_config"]
    require(cfg == meta["text_config"] and qwen.Qwen4MoeTextConfig.from_dict(cfg).norm_topk_prob, "config")
    require(cfg["hc_count"] == 4 and cfg["rms_norm_eps"] == 1e-6 and cfg["hidden_act"] == "silu", "mix")
    require(cfg["layer_types"][0] == "linear_attention" and 1 not in cfg["ple_layer_ids"], "layer 0")
    require(cfg["output_gate_type"] == "sigmoid" and cfg["num_experts_per_tok"] == 8, "gating")
    index = json.loads((root / "index.json").read_text())["weight_map"]
    manifest = json.loads((root / "tensors.json").read_text())
    require(manifest.keys() == meta["tensors"].keys(), "tensor coverage")
    weights = {}
    for name, rec in manifest.items():
        require(rec["dtype"] == "BF16" and index[name] == rec["shard"], name)
        require(all(rec[k] == v for k, v in meta["tensors"][name].items()), name)
        path = root / (name + ".bin")
        check(path, rec["sha256"])
        size = 2 * math.prod(rec["shape"])
        start, stop = rec["data_offsets"]
        require(path.stat().st_size == size == stop - start, name)
        raw = np.memmap(path, mode="r", dtype="<u2", shape=tuple(rec["shape"]))
        if name == EMBED:
            embeddings = raw
        else:
            weights[name.removeprefix(LAYER)] = widened(raw)
    return embeddings, weights


def widened(raw):
    words = raw.astype("<u4")
    words <<= 16
    return torch.from_numpy(words.view("<f4"))


def prefix(emb, w, rule):
    # Each residual stream has its own RMS normalization and 2048 features.
    def mix(streams, stem):
        def project(x, name):
            return x @ w[stem + "_hyper_connection." + name + ".weight"].T

        x = streams * torch.rsqrt(streams.square().mean(-1, keepdim=True) + 1e-6)
        x = x.flatten(-2) * (1 + w[stem + "_hyper_connection.hc_norm.weight"])
        low = F.silu(project(x, "input_mix_weight_down") / 4)
        mask = project(low, "input_mix_weight_up").sigmoid()
        mixed = (mask * x).reshape_as(streams).mean(-2)
        return mixed, x

    streams = torch.stack([emb] * 4, dim=-2)
    x, normed = mix(streams, "attn")
    scale = 2 * ((normed @ w["attn_hyper_connection.block_inject_weight.weight"].T) / 4).sigmoid()

    def linear(s, name):
        return s @ w["linear_attn." + name + ".weight"].T

    qkv = linear(x, "in_proj_qkv").transpose(1, 2)
    conv = F.conv1d(qkv, w["linear_attn.conv1d.weight"], padding=3, groups=8192)
    qkv = F.silu(conv[:, :, :60]).transpose(1, 2)
    q, k, v = (t.unflatten(-1, (-1, 128)) for t in qkv.split((2048, 2048, 4096), dim=-1))
    g = -w["linear_attn.A_log"].exp() * F.softplus(linear(x, "in_proj_a") + w["linear_attn.dt_bias"])
    beta = linear(x, "in_proj_b").sigmoid()
    core, _ = rule(q, k, v, g=g, beta=beta, use_qk_l2norm_in_kernel=True)
    core = core * torch.rsqrt(core.square().mean(-1, keepdim=True) + 1e-6)
    gated = (core * w["linear_attn.norm.weight"]).flatten(-2) * linear(x, "in_proj_z").sigmoid()
    residual = streams + linear(gated, "out_proj").unsqueeze(-2) * scale.unsqueeze(-1)
    return mix(residual, "mlp")[0]


def shared(hidden, w):
    gate = hidden @ w["mlp.shared_expert.gate_proj.weight"].T
    up = hidden @ w["mlp.shared_expert.up_proj.weight"].T
    return F.silu(gate) * up


def routes(hidden, w):
    return (hidden @ w["mlp.gate.weight"].T).softmax(-1)


def replay(root, key, ids, meta, embeddings, w, sample):
    require(meta["positions_zero_based"] == POSITIONS and meta["batch_size"] == 4, "positions")
    arrays = {}
    for name, width in (("hidden", 2048), ("x", 512), ("gate", 1), ("indices", 8), ("scores", 8), ("w", 512)):
        path = root / key / (name + ".npy")
        check(path, meta["outputs"][path.name]["sha256"])
        a = np.load(path, allow_pickle=False)
        shape = (2048, 512) if name == "w" else (len(ids), 12, width)
        require(a.shape == shape and a.dtype == (np.int64 if name == "indices" else np.float32), path)
        require(np.isfinite(a).all(), path)
        arrays[name] = torch.from_numpy(a).reshape(-1, width)
    require(torch.equal(w["mlp.shared_expert.down_proj.weight"], arrays["w"]), "down weight")
    hidden, index = arrays["hidden"], arrays["indices"]
    require(torch.equal(shared(hidden, w), arrays["x"]), "shared activation")
    gate = (hidden @ w["mlp.shared_expert_gate.weight"].T).sigmoid()
    gate_delta = float((gate - arrays["gate"]).abs().max())
    require(gate_delta < 1e-6, ("shared gate", gate_delta))
    probs = routes(hidden, w)
    ordered = probs.sort(dim=1, descending=True).values
    require(torch.equal(index, probs.topk(8).indices), "router order")
    top = probs.gather(1, index)
    require(torch.equal(top, ordered[:, :8]) and (index.sort().values.diff() > 0).all(), "top eight")
    require(torch.equal(top / top.sum(1, keepdim=True), arrays["scores"]), "normalized scores")
    margin = ordered[:, 7] - ordered[:, 8]
    starts = [0, 16, 32, 48, 192, 336] if key == "capture" else [0, 128, 256]
    if not sample:
        starts = range(0, len(ids), 4)
    for start in starts:
        emb = widened(embeddings[ids[start : start + 4]])
        # Flat indices into all 240 token states avoid using the capture's slice.
        take = (60 * torch.arange(4)[:, None] + torch.arange(48, 60)).flatten()
        expected = hidden[start * 12 : (start + 4) * 12]
        actual = prefix(emb, w, qwen.torch_chunk_gated_delta_rule).flatten(0, 1)[take]
        require(torch.equal(actual, expected), (key, start, "hidden", float((actual - expected).abs().max())))
        if start == 0:
            other = prefix(emb, w, qwen.torch_recurrent_gated_delta_rule).flatten(0, 1)[take]
            other_ids = routes(other, w).topk(8).indices.sort().values
            different = int((other_ids != index[:48].sort().values).any(1).sum())
            recurrent = dict(rows=4, different_top8_sets=different)
            for name, candidate in (("hidden", other), ("x", shared(other, w))):
                ref = arrays[name][:48].double()
                delta = candidate.double() - ref
                recurrent[name] = dict(relative_l2=float(delta.norm() / ref.norm()), max_abs=float(delta.abs().max()))
            require(recurrent == meta["first_batch_recurrent_check"], ("recurrence", recurrent))
        if start % 128 == 0:
            print(key, "verified through batch starting at", start, flush=True)
    return dict(
        parents=len(ids), exact_hidden_tokens=len(starts) * 48, exact_shared_tokens=len(hidden),
        exact_normalized_top8_tokens=len(hidden), exact_down_weight=True, shared_gate_max_abs=gate_delta,
        top8_boundary_ties=int((margin == 0).sum()), min_top8_probability_gap=float(margin.min()),
        first_batch_recurrent_check=recurrent,
    )


@torch.inference_mode()
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--sample", action="store_true")
    args = parser.parse_args()
    torch.set_num_threads(1)
    torch.set_num_interop_threads(1)
    require(sys.byteorder == "little", "byte order")
    root = args.root
    receipts = {}
    for name, pin in PINS.items():
        check(root / name, pin)
        receipts[name] = json.loads((root / name).read_text())
    panels, summary = parents(root, receipts)
    print("Verified tokenization and splits", summary, flush=True)
    pilot = receipts["capture/capture.json"]
    embeddings, w = load_weights(root, pilot)
    result = dict(
        checker=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(), receipts=PINS,
        torch=torch.__version__, numpy=np.__version__, tokenizers=tokenizers.__version__,
        modeling_sha256=pilot["modeling_sha256"], tensors_sha256=pilot["tensors_sha256"],
        sample=args.sample, parents=summary, positions_zero_based=POSITIONS,
    )
    for key, directory in (("capture", "data"), ("extra", "extra_data")):
        meta = receipts[key + "/capture.json"]
        require(meta["inputs_sha256"] == receipts[directory + "/parents.json"]["inputs_sha256"], key)
        for field in ("checkpoint", "config_sha256", "index_sha256", "tensors_sha256", "tensors",
                      "capture_py_sha256", "text_config", "modeling_sha256", "configuration_sha256"):
            require(meta[field] == pilot[field], field)
        result[key] = replay(root, key, panels[key], meta, embeddings, w, args.sample)
    with args.output.open("x") as out:
        json.dump(result, out, indent=2, allow_nan=False)
        out.write("\n")


if __name__ == "__main__":
    main()
