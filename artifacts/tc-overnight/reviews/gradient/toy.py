"""Tiny isolated CPU algebra checks. No checkpoint, service, or training data."""
from pathlib import Path
from types import SimpleNamespace as NS
from hashlib import sha256
import sys
import torch
import numpy
from torch import nn
from torch.nn import functional as F

torch.set_num_threads(1)
torch.set_num_interop_threads(1)
root = Path(sys.argv[1] if len(sys.argv) > 1 else ".").resolve()
sys.path[:0] = [str(root/"t"), str(root/"checks")]
from night_score import evaluate, scores
from night_data import tensors
from night_direction import Tape, aggregate, embedding_gram, cosine
print("torch", torch.__version__, "numpy", numpy.__version__)
for name in ("night_score", "night_data", "night_direction"):
    print(name, sha256((root/"t"/(name+".py")).read_bytes()).hexdigest())

torch.manual_seed(73191)

def gram_ref(x, dy, sets):
    # Direct dense gradients without slabs or factor contraction.
    grads = torch.stack([y.double().T @ u.double() for u, y in zip(x, dy, strict=True)])
    flat = torch.stack([grads[ids].mean(0).flatten() for ids in sets])
    return flat @ flat.T

# Includes both width orders, several slab counts, and a short final slab.
n = 8
a = torch.tensor([0, 1, 3])
b = torch.tensor([0, 2, 4])
sets = [torch.arange(n), a, b]
worst = 0.
for p, q in [(2, 3), (5, 384), (7, 385), (385, 7), (4, 768), (769, 3)]:
    x = torch.randn(n, 5, p)
    y = torch.randn(n, 5, q)
    for ix in [sets, [sets[0], a, a.clone()]]:
        actual, wanted = aggregate(x, y, ix), gram_ref(x, y, ix)
        torch.testing.assert_close(actual, wanted, rtol=2e-13, atol=2e-11)
        worst = max(worst, (actual - wanted).abs().max().item())
print("12 dense/slab checks maximum absolute Gram error", worst)

# This graph has RMSNorm, biased projections of unequal widths, token mixing,
# SwiGLU and an actually shared weight. Its shapes suffice to exercise hooks.
class Qwen2RMSNorm(nn.Module):
    def __init__(self):
        super().__init__()
        self.variance_epsilon = 1e-5
        self.weight = nn.Parameter(torch.tensor([0., 0.7, 1.3, -0.9]))
    def forward(self, x):
        return self.weight * (x * torch.rsqrt(x.square().mean(-1, keepdim=True) + self.variance_epsilon))

class Body(nn.Module):
    def __init__(self):
        super().__init__()
        self.embed_tokens = nn.Embedding(11, 4)
        layer = nn.Module()
        self.layers = nn.ModuleList([layer])
        layer.input_layernorm = Qwen2RMSNorm()
        layer.post_attention_layernorm = Qwen2RMSNorm()
        self.norm = Qwen2RMSNorm()
        z = layer.self_attn = nn.Module()
        z.q_proj = nn.Linear(4, 4)
        z.k_proj = nn.Linear(4, 2)
        z.v_proj = nn.Linear(4, 2)
        z.o_proj = nn.Linear(4, 4, bias=False)
        m = layer.mlp = nn.Module()
        m.gate_proj = nn.Linear(4, 7, bias=False)
        m.up_proj = nn.Linear(4, 7, bias=False)
        m.down_proj = nn.Linear(7, 4, bias=False)
        m.act_fn = nn.SiLU()

    def forward(self, inputs_embeds, use_cache=False):
        layer = self.layers[0]
        z = layer.self_attn
        x = inputs_embeds
        u = layer.input_layernorm(x)
        q = z.q_proj(u)
        kv = torch.cat([z.k_proj(u), z.v_proj(u)], -1)
        mix = q * kv + kv.cumsum(1) / 16
        y = x + z.o_proj(mix)
        v = layer.post_attention_layernorm(y)
        m = layer.mlp
        h = y + m.down_proj(m.act_fn(m.gate_proj(v)) * m.up_proj(v))
        return NS(last_hidden_state=self.norm(h))

class Toy(nn.Module):
    def __init__(self):
        super().__init__()
        self.model = Body()
        self.readout = nn.Linear(4, 11, bias=False)
        self.readout.weight = self.model.embed_tokens.weight
    def get_input_embeddings(self):
        return self.model.embed_tokens
    def get_output_embeddings(self):
        return self.readout

toy = Toy().eval()
rows = [(torch.randint(11, (64,)).tolist(), i) for i in range(8)]
# Native tied CE gradients. Differentiate each loss directly with respect to
# named parameters. No detached embedding, factorization, or manual residual.
ids, last, labels = tensors(rows)
logits = toy.readout(toy.model(toy.model.embed_tokens(ids)).last_hidden_state[torch.arange(n), last])
losses = F.cross_entropy(logits, labels, reduction="none")
named = dict(toy.named_parameters())
assert len(named) == 14 and len({id(v) for v in named.values()}) == 14
explicit = []
for loss in losses:
    gradients = torch.autograd.grad(loss, tuple(named.values()), retain_graph=True)
    explicit.append(torch.cat([x.flatten().double() for x in gradients]))
dense = torch.stack(explicit)
want = dense @ dense.T
toy.requires_grad_(False)
blocks = [evaluate(toy, rows[i:i+4], True)[0] for i in (0, 4)]
rows_one = [g.one(i) for g in blocks for i in range(4)]
actual = torch.stack([torch.cat([g.dot(q) for g in blocks]) for q in rows_one])
torch.testing.assert_close(actual, want, rtol=4e-5, atol=1e-5)
cross = torch.cat([g.emb.parts(rows_one[0].emb)[:, 2:] for g in blocks]).sum(1)
assert cross.abs().max().item() > .1
print("tied CE", dense.shape[1], "parameters, max Gram error", (actual-want).abs().max().item(),
      "max query error if both cross terms omitted", (actual[:,0]-cross-want[:,0]).abs().max().item())
check = torch.cat([scores(g, rows_one[0], rows_one[0].dot(rows_one[0]))[2] for g in blocks])
expected_cos = F.cosine_similarity(dense, dense[:1])
torch.testing.assert_close(check, expected_cos, rtol=5e-6, atol=5e-6)
print("maximum full cosine error", (check-expected_cos).abs().max().item())
q = evaluate(toy, rows[:1], True)[0]
assert q.dot(q).item() > 0.
torch.testing.assert_close(torch.cat([scores(g, q, q.dot(q))[2] for g in blocks]),
                           expected_cos, rtol=1e-5, atol=1e-5)
for i, g in enumerate(blocks):
    h = evaluate(toy, rows[i*4:(i+1)*4], False)[0]
    assert torch.equal(g.emb.readout.h, h.h) and torch.equal(g.emb.readout.residual, h.residual)
    direct_out = torch.einsum("bi,bj->bij", h.residual.double(), h.h.double()).flatten(1)
    torch.testing.assert_close(h.dot(h), direct_out.square().sum(1))

# Only call local algebra methods. Tape.finish is a measurement driver and
# polls host telemetry. Its saved 8-row output is checked separately.
masks = torch.zeros(3, n, dtype=torch.float64)
for i, indices in enumerate(sets):
    masks[i, indices] = 1 / len(indices)
with Tape(1) as tape:
    for g in blocks:
        tape.store(g)
    arrays = tape.layer(0, toy.model.layers[0])
    for field, stored in zip(('q','dq','o','do','u','dv','du','v'), arrays, strict=True):
        assert torch.equal(stored, torch.cat([getattr(g.blocks[0], field) for g in blocks]))
    mean_small = masks @ torch.cat(tape.small).double()
    full = embedding_gram(tape.emb, masks) + mean_small @ mean_small.T
    for j, k in [(0,1), (2,3), (4,6), (7,5)]:
        full += aggregate(arrays[j], arrays[k], sets)
    torch.testing.assert_close(full, masks @ actual @ masks.T, rtol=1e-12, atol=1e-12)
    torch.testing.assert_close(full, masks @ want @ masks.T, rtol=1e-5, atol=1e-5)
    for centered in [False, True]:
        x, y = dense[a].mean(0), dense[b].mean(0)
        if centered:
            x, y = x-dense.mean(0), y-dense.mean(0)
        value = F.cosine_similarity(x, y, dim=0).item()
        print("centered", centered, "dense", value, "tape", cosine(full, centered))
        assert abs(value-cosine(full, centered)) < 1e-6
assert cosine(torch.ones((3,3), dtype=torch.float64), True) is None
print("toy checks passed")
