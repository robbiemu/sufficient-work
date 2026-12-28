"""Full Qwen gradient inner products from activation and cotangent factors.

The readout and the input embedding share parameters. Compute the two cross
terms explicitly. No optimizer, random projection or pretrained head proxy is
used in the full reference. All named parameters must be accounted for once.
"""
from dataclasses import dataclass
import math
from time import perf_counter

import torch

from night_data import tensors


def dot_rows(a, b):
    return (a.double() * b.double()).flatten(1).sum(1)


def outer_pair(x, dy, qx, qdy):
    """One row per example, summing over every token pair."""
    n = x.size(0)
    xx = torch.bmm(x.double(), qx.double().transpose(1, 2).expand(n, -1, -1))
    gg = torch.bmm(dy.double(), qdy.double().transpose(1, 2).expand(n, -1, -1))
    return (xx * gg).sum((1, 2))


@dataclass
class Head:
    h: torch.Tensor
    residual: torch.Tensor

    def dot(self, other):
        return dot_rows(self.h, other.h) * dot_rows(self.residual, other.residual)

    def one(self, i):
        return Head(self.h[i:i+1].clone(), self.residual[i:i+1].clone())


@dataclass
class Embedding:
    ids: torch.Tensor
    dx: torch.Tensor
    readout: Head

    def one(self, i):
        return Embedding(self.ids[i:i+1].clone(), self.dx[i:i+1].clone(), self.readout.one(i))

    def input_output(self, other):
        n = max(self.ids.size(0), other.h.size(0))
        coeff = other.residual.expand(n, -1).gather(1, self.ids.expand(n, -1))
        return (coeff.double() * (self.dx.double() * other.h.double()[:, None, :]).sum(2)).sum(1)

    def parts(self, other):
        n = max(self.ids.size(0), other.ids.size(0))
        d = torch.bmm(self.dx.double().expand(n, -1, -1),
                      other.dx.double().transpose(1, 2).expand(n, -1, -1))
        same = self.ids[:, :, None] == other.ids[:, None, :]
        return torch.stack([self.readout.dot(other.readout), (d * same).sum((1, 2)),
                            self.input_output(other.readout), other.input_output(self.readout)], 1)


@dataclass
class Block:
    # Inputs to qkv, o and the MLP. Outputs' cotangents for qkv, o and down.
    q: torch.Tensor
    dq: torch.Tensor
    o: torch.Tensor
    do: torch.Tensor
    u: torch.Tensor
    dv: torch.Tensor
    # Intermediate MLP factors. These can be recomputed from u and dv.
    du: torch.Tensor
    v: torch.Tensor

    def one(self, i):
        return Block(*(a[i:i+1].clone() for a in self.__dict__.values()))

    def dot(self, other):
        return (outer_pair(self.q, self.dq, other.q, other.dq)
                + outer_pair(self.o, self.do, other.o, other.do)
                + outer_pair(self.u, self.du, other.u, other.du)
                + outer_pair(self.v, self.dv, other.v, other.dv))


@dataclass
class Full:
    emb: Embedding
    small: torch.Tensor
    blocks: list

    def one(self, i):
        return Full(self.emb.one(i), self.small[i:i+1].clone(), [b.one(i) for b in self.blocks])

    def parts(self, other):
        vals = [*self.emb.parts(other.emb).unbind(1), dot_rows(self.small, other.small)]
        vals.extend(a.dot(b) for a, b in zip(self.blocks, other.blocks, strict=True))
        return torch.stack(vals, dim=1)

    def dot(self, other):
        return self.parts(other).sum(1)


class Capture:
    def __init__(self, model):
        self.x, self.dy, self.rms = {}, {}, {}
        self.handles = []
        seen = {"model.embed_tokens.weight"}
        self.layers = len(model.model.layers)
        for name, layer in model.model.named_modules():
            if isinstance(layer, torch.nn.Linear):
                self.handles.append(layer.register_forward_hook(self.collect(name)))
                if layer.bias is not None:
                    seen.add(f"model.{name}.bias")
            elif type(layer).__name__ == "Qwen2RMSNorm":
                self.rms[name] = layer.variance_epsilon
                self.handles.append(layer.register_forward_hook(self.collect(name)))
            else:
                continue
            seen.add(f"model.{name}.weight")
        params = set(dict(model.named_parameters()))
        assert seen == params, (seen ^ params)
        assert len(self.rms) == 2*self.layers+1

    def collect(self, name):
        def hook(_module, args, result):
            assert name not in self.x
            self.x[name] = args[0].detach()
            # Saving a detached cotangent avoids retaining the graph for later checks.
            def save(grad):
                assert name not in self.dy
                self.dy[name] = grad.detach()
            result.register_hook(save)
        return hook

    def remove(self):
        for handle in self.handles:
            handle.remove()

    def factors(self, emb):
        assert self.x.keys() == self.dy.keys()
        small, blocks = [], []
        for name, eps in self.rms.items():
            a = self.x[name]
            assert a.dtype == torch.float32
            unit = a * torch.rsqrt(a.square().mean(-1, keepdim=True) + eps)
            small.append((unit * self.dy[name]).sum(1))
        for j in range(self.layers):
            a = f"layers.{j}.self_attn."
            m = f"layers.{j}.mlp."
            qkv = [a+c+"_proj" for c in ("q", "k", "v")]
            gu = [m+c+"_proj" for c in ("gate", "up")]
            for names in (qkv, gu):
                assert all(self.x[n].data_ptr() == self.x[names[0]].data_ptr() for n in names)
            for n in qkv:
                small.append(self.dy[n].sum(1))
            blocks.append(Block(self.x[qkv[0]], torch.cat([self.dy[n] for n in qkv], -1),
                                self.x[a+"o_proj"], self.dy[a+"o_proj"],
                                self.x[gu[0]], self.dy[m+"down_proj"],
                                torch.cat([self.dy[n] for n in gu], -1), self.x[m+"down_proj"]))
        return Full(emb, torch.cat(small, 1), blocks)


def evaluate(model, rows, full):
    """One forward. For the full score add the reverse sweep to the embedding."""
    start = perf_counter()
    ids, last, target = tensors(rows)
    capture = Capture(model) if full else None
    ready = perf_counter()
    try:
        x = model.get_input_embeddings()(ids).detach().requires_grad_(full)
        # Strict causality makes later right padding irrelevant to the answer cue.
        y = model.model(inputs_embeds=x, use_cache=False).last_hidden_state
        h = y[torch.arange(len(rows)), last]
        logits = model.get_output_embeddings()(h)
        logp = logits.detach().log_softmax(dim=-1)
        residual = logp.exp()
        residual[torch.arange(len(rows)), target] -= 1
        out = Head(h.detach(), residual)
        fwd = perf_counter()
        if full:
            dx, = torch.autograd.grad(logits, x, grad_outputs=residual)
            emb = Embedding(ids, dx.detach(), out)
    finally:
        if capture is not None:
            capture.remove()
    reverse = perf_counter()
    if full:
        assert (emb.dx[torch.arange(ids.size(1))[None, :] > last[:, None]] == 0).all()
        out = capture.factors(emb)
    return out, dict(prepare=ready-start, forward=fwd-ready, reverse=reverse-fwd,
                     factors=perf_counter()-reverse, count=len(rows))


def scores(g, query, query_norm2):
    norms = g.dot(g)
    dots = g.dot(query)
    if not torch.all(torch.isfinite(dots)) or not torch.all(torch.isfinite(norms) & (norms > 0)):
        raise ArithmeticError("invalid score operands")
    return norms, dots, (dots / torch.sqrt(norms * query_norm2))


def one_order(scores):
    if not all(map(math.isfinite, scores)):
        raise ArithmeticError("undefined cosine")
    return sorted(range(len(scores)), key=lambda i: (-scores[i], i))
