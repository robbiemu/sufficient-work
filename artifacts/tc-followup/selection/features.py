"""Local checkpoint, split per-example gradient factors, and exact-form kernel contractions."""
from collections import defaultdict
from hashlib import sha256
import json
from pathlib import Path

from night_guard import poll
poll()
import torch
import torch.nn.functional as F

torch.set_num_threads(1)
torch.set_num_interop_threads(1)
assert __debug__ and not torch.cuda.is_available() and torch.get_num_threads() == 1
AUDIT = (0, 1, 16, 63, 64, 65, 66, 67)
HEAD = "lm_head"
EMBED = "gpt_neox.embed_in"
FINAL = "gpt_neox.final_layer_norm"
DEPTH = 6
GROUPS = ("head", "embedding", "final") + tuple(
    branch+str(i) for i in range(DEPTH) for branch in ("attn", "mlp"))


def block(name):
    if name in (HEAD, EMBED, FINAL):
        return {HEAD: "head", EMBED: "embedding", FINAL: "final"}[name]
    prefix, layers, index, kind, *_ = name.split(".")
    assert prefix == "gpt_neox" and layers == "layers"
    parts = dict(attention="attn", mlp="mlp", input_layernorm="attn",
                 post_attention_layernorm="mlp")
    return parts[kind]+index


def panel(key):
    s = Path("inputs", key+".json").read_bytes()
    assert sha256(s).hexdigest() == json.loads(Path("receipts/prepared.json").read_bytes())[key]["sha256"]
    rows = json.loads(s)
    assert len(rows) == 68
    return rows


def checkpoint():
    from prepare import verify
    verify()
    from transformers import GPTNeoXForCausalLM
    from transformers.utils import logging
    logging.disable_progress_bar()
    model, log = GPTNeoXForCausalLM.from_pretrained(
        "inputs/checkpoint", local_files_only=True, use_safetensors=True, dtype=torch.float32,
        attn_implementation="eager", output_loading_info=True)
    assert not any(log[k] for k in ("missing_keys", "unexpected_keys", "mismatched_keys", "error_msgs"))
    model.eval().requires_grad_(False)
    c = model.config
    assert c.use_parallel_residual and not c.tie_word_embeddings
    assert (c.num_hidden_layers, c.hidden_size, c.vocab_size) == (6, 512, 50304)
    assert model.lm_head.weight is not model.gpt_neox.embed_in.weight
    assert model.lm_head.bias is None
    assert all(p.device.type == "cpu" and p.dtype == torch.float32 for p in model.parameters())
    modules = dict(model.named_modules())
    assert set(block(key.rsplit(".", 1)[0]) for key, _ in model.named_parameters()) == set(GROUPS)
    for name, p in model.named_parameters():
        m = modules[name.rsplit(".", 1)[0]]
        assert isinstance(m, (torch.nn.Linear, torch.nn.Embedding, torch.nn.LayerNorm))
        assert name.endswith(".bias") or name.endswith(".weight")
    poll()
    return model


def inputs(row, loss):
    # Right padding has no supervised descendants under causal attention.
    y = row[loss]
    x = row["prefix"]+y[:-1]
    s = 1 if loss == "letter" else 6
    assert 1 <= len(y) <= s and len(x) <= 47+s
    ids = torch.tensor(x+[0]*(47+s-len(x)), dtype=torch.long)[None, :]
    ix = torch.arange(s)+(len(row["prefix"])-1)
    labels = torch.tensor(y+[-100]*(s-len(y)), dtype=torch.long)
    return ids, ix, labels


def single_loss(model, ids, ix, labels, full, direct=False):
    if direct:
        h = model.gpt_neox(input_ids=ids, use_cache=False).last_hidden_state
    else:
        with torch.set_grad_enabled(full):
            x = model.gpt_neox.embed_in(ids).detach().requires_grad_(full)
            h = model.gpt_neox(inputs_embeds=x, use_cache=False).last_hidden_state
        if not full:
            # A head-only request differentiates just its selected logits.
            h = h.detach().requires_grad_()
    scores = model.lm_head(h[0].index_select(0, ix))
    loss = F.cross_entropy(scores, labels, ignore_index=-100, reduction="mean")
    loss.backward()
    return loss.detach(), None if direct or not full else x.grad.detach()


def factors(model, rows, loss, order, full=True, stop=None):
    """Capture a row's activations and output cotangents at each trainable map."""
    assert stop in (None, "attn", "mlp") and (full or stop is None)
    activations, grads = defaultdict(list), defaultdict(list)
    tokens, losses, gradients = [], [], []
    handles = []

    def record(name):
        def hook(layer, args, result):
            v = args[0].detach()
            if isinstance(layer, torch.nn.LayerNorm):
                v = F.layer_norm(v, layer.normalized_shape, eps=layer.eps)
            activations[name].append(v.reshape(-1, v.shape[-1]))
            result.register_hook(lambda d: grads[name].append(d.detach().reshape(-1, d.shape[-1])))
        return hook

    def split(layer, args):
        return (args[0].detach().requires_grad_(True),)

    try:
        for name, module in model.named_modules():
            if not full and name != HEAD:
                continue
            if isinstance(module, (torch.nn.Linear, torch.nn.LayerNorm)):
                if stop and isinstance(module, torch.nn.LayerNorm) and block(name).startswith(stop):
                    handles.append(module.register_forward_pre_hook(split))
                handles.append(module.register_forward_hook(record(name)))
        for i in order:
            poll()
            ids, ix, labels = inputs(rows[i], loss)
            value, d = single_loss(model, ids, ix, labels, full)
            tokens.append(ids[0])
            losses.append(value)
            if full:
                gradients.append(d[0])
    finally:
        for handle in handles:
            handle.remove()
    assert len(grads) == len(activations) == (6*DEPTH+2 if full else 1)
    assert all(len(grads[k]) == len(activations[k]) == len(order) for k in grads)
    out = {}
    for name in list(activations):
        out[name] = (torch.stack(activations.pop(name)), torch.stack(grads.pop(name)))
    if full:
        out[EMBED] = torch.stack(tokens), torch.stack(gradients)
    loss_values = torch.stack(losses)
    assert torch.isfinite(loss_values).all()
    return out, loss_values


def dense_gram(rows):
    x = rows.flatten(start_dim=1).double()
    return x @ x.T


def head_gram(x, d):
    batch, seq = x.shape[:2]
    a = dense_gram(x.flatten(0, 1))
    b = dense_gram(d.flatten(0, 1))
    return (a*b).view(batch, seq, batch, seq).sum((1, 3))


def embedding_gram(ids, delta):
    # Repeated token IDs contribute their sum, including all off-diagonal occurrences.
    b, t, dim = delta.shape
    i, j = torch.unique(ids, return_inverse=True)
    index = j.flatten().argsort()
    freq = torch.bincount(j.flatten()).tolist()
    owner = (index//t).tolist()
    vals = delta.flatten(0, 1).double()[index]
    g = torch.zeros((b, b), dtype=torch.double)
    start = 0
    for n in freq:
        if n == 1:
            p = owner[start]
            g[p, p] += vals[start].dot(vals[start])
        else:
            owners = torch.tensor(owner[start:start+n])
            contracted = vals.new_zeros((b, dim)).index_add_(0, owners, vals[start:start+n])
            g += contracted @ contracted.T
        start += n
    assert start == len(j.flatten()) and len(freq) == len(i)
    return g


def full_grams(model, feats):
    """All row pairs. Blocked FP64 accumulation avoids materializing a batch of dense gradients."""
    b = feats[HEAD][0].shape[0]
    grams = {k: torch.zeros((b, b), dtype=torch.double) for k in GROUPS}
    params = 0
    modules = dict(model.named_modules())
    for name, (x, d) in feats.items():
        poll()
        layer = modules[name]
        params += sum(p.numel() for p in layer.parameters(recurse=False))
        g = grams[block(name)]
        if name == EMBED:
            g += embedding_gram(x, d)
        elif name == HEAD:
            g += head_gram(x, d)
        else:
            if layer.bias is not None:
                g += dense_gram(d.double().sum(1))
            if isinstance(layer, torch.nn.LayerNorm):
                g += dense_gram((x.double()*d.double()).sum(1))
            else:
                assert isinstance(layer, torch.nn.Linear)
                # dY^T X, sliced on output units, per row.
                u = x.double()
                width = min(128, 65536//x.shape[-1])
                for piece in d.split(width, dim=-1):
                    poll()
                    g += dense_gram(torch.bmm(piece.double().transpose(1, 2), u))
    assert params == sum(p.numel() for p in model.parameters())
    out = torch.stack([grams[k] for k in GROUPS])
    assert torch.isfinite(out).all()
    return ((out+out.transpose(-1, -2))*0.5).numpy()


def explicit_grams(model, rows, loss, ids=AUDIT):
    """Independent whole-model autograd, including the dense embeddings and readout.

    Spool each row to a private, unnamed worker file. Only one whole gradient
    and a block of eight row segments need to be resident at any point.
    """
    from contextlib import ExitStack
    from tempfile import TemporaryFile
    import numpy as np
    model.requires_grad_(True)
    try:
        with ExitStack() as stack:
            all_refs = []
            losses = []
            for i in ids:
                poll()
                model.zero_grad(set_to_none=True)
                val, _ = single_loss(model, *inputs(rows[i], loss), full=True, direct=True)
                stream = stack.enter_context(TemporaryFile())
                for p in model.parameters():
                    a = p.grad.detach().contiguous().numpy()
                    assert a.dtype == np.float32
                    assert stream.write(memoryview(a).cast("B")) == a.nbytes
                stream.seek(0)
                all_refs.append(stream)
                losses.append(val.item())
            model.zero_grad(set_to_none=True)
            b = len(ids)
            grams = {k: torch.zeros((b, b), dtype=torch.double) for k in GROUPS}
            for name, p in model.named_parameters():
                poll()
                g = grams[block(name.rsplit(".", 1)[0])]
                for j in range(0, p.numel(), 262144):
                    n = min(262144, p.numel()-j)
                    buf = np.empty((b, n), dtype=np.float32)
                    for k, stream in enumerate(all_refs):
                        assert stream.readinto(buf[k]) == n*4
                    g += dense_gram(torch.from_numpy(buf))
            assert all(stream.read(1) == b"" for stream in all_refs)
            return torch.stack([grams[k] for k in GROUPS]).numpy(), losses
    finally:
        model.zero_grad(set_to_none=True)
        model.requires_grad_(False)
