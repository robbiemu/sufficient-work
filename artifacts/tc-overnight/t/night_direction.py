"""Measure the direction of two *full* updates using a layerwise gradient replay.

Keep a private scratch stream of activation factors and cotangents, without
writing a full parameter gradient for each candidate. Reconstruct the two
larger SwiGLU intermediates, checking their digests before aggregation.
"""
from hashlib import sha256
import math
from tempfile import TemporaryFile
from time import perf_counter

import numpy as np
import torch

from night_guard import poll


def sha(x):
    return sha256(memoryview(x.detach().contiguous().numpy()).cast("B")).digest()


def row_gram(parts):
    return torch.stack([torch.stack([torch.dot(x.flatten(), y.flatten()) for y in parts])
                        for x in parts])


def embedding_gram(emb, masks):
    # The dense readout part factors by token. Input terms and the two tied
    # cross terms need only the vocabulary IDs that occur in this bank.
    h = torch.cat([e.readout.h for e in emb]).double()
    r = torch.cat([e.readout.residual for e in emb]).double()
    ids = torch.cat([e.ids for e in emb])
    dx = torch.cat([e.dx for e in emb]).double()
    base = masks @ ((r @ r.T) * (h @ h.T)) @ masks.T
    used, pos = torch.unique(ids.flatten(), return_inverse=True)
    inp, out = [], []
    for a in masks:
        v = torch.zeros(len(used), h.shape[1], dtype=torch.float64)
        v.index_add_(0, pos, (a[:, None, None] * dx).flatten(0, 1))
        inp.append(v)
        out.append((r[:, used] * a[:, None]).T @ h)
    cross = torch.stack([torch.stack([torch.dot(x.flatten(), y.flatten()) for y in inp])
                         for x in out])
    return base + row_gram(inp) + cross + cross.T


def aggregate(x, dy, sets):
    # Use the same ordered accumulation on a repeated selection.
    # Transposition preserves the Frobenius dot. Keep the smaller width
    # resident and stream the larger one in slabs to bound working memory.
    if x.size(2) > dy.size(2):
        x, dy = dy, x
    inputs = [x.flatten(0, 1).double()]
    inputs.extend(x.index_select(0, idx).flatten(0, 1).double() for idx in sets[1:])
    ans = torch.zeros(3, 3, dtype=torch.float64)
    for slab in dy.split(384, dim=2):
        out = []
        for j, (a, idx) in enumerate(zip(inputs, sets, strict=True)):
            if j == 2 and torch.equal(idx, sets[1]):
                out.append(out[1])
                continue
            b = slab if j == 0 else slab.index_select(0, idx)
            g = b.flatten(0, 1).double().T @ a
            g.div_(len(idx))
            out.append(g)
        ans += row_gram(out)
    return ans


def recover(mlp, u, dv):
    # Match the scoring batch shape. All weights are held fixed during VJP.
    g = mlp.gate_proj(u).requires_grad_()
    h = mlp.up_proj(u).requires_grad_()
    v = mlp.act_fn(g)*h
    y = mlp.down_proj(v)
    dg, dh = torch.autograd.grad(y, (g, h), grad_outputs=dv)
    return torch.cat([dg, dh], -1), v.detach()


def cosine(gram, centered):
    c = -float(centered)
    a = torch.tensor([c, 1., 0.], dtype=torch.float64)
    b = torch.tensor([c, 0., 1.], dtype=torch.float64)
    x = (a @ gram @ a).item()
    y = (b @ gram @ b).item()
    xy = (a @ gram @ b).item()
    if not (math.isfinite(x+y+xy) and x > 0 and y > 0):
        return None
    return xy / math.sqrt(x*y)


class Tape:
    def __init__(self, blocks):
        # TemporaryFile is private and removed on close, including after failure.
        self.streams = [TemporaryFile(mode="w+b") for _ in range(blocks)]
        self.digests = [[] for _ in range(blocks)]
        self.sizes, self.emb, self.small = [], [], []
        self.write_s = 0.
        self.widths = None

    def __enter__(self):
        return self

    def __exit__(self, *args):
        for f in self.streams:
            f.close()

    def store(self, full):
        t = perf_counter()
        self.emb.append(full.emb)
        self.small.append(full.small)
        self.sizes.append(len(full.small))
        for i, b in enumerate(full.blocks):
            xs = b.q, b.dq, b.o, b.do, b.u, b.dv
            widths = tuple(x.size(-1) for x in xs)
            if self.widths is None:
                self.widths = widths
            assert self.widths == widths and all(x.dtype == torch.float32 for x in xs)
            for x in xs:
                self.streams[i].write(memoryview(x.contiguous().numpy()).cast("B"))
            self.digests[i].append((sha(b.du), sha(b.v)))
        self.write_s += perf_counter()-t

    def layer(self, i, layer):
        f = self.streams[i]
        f.seek(0)
        totals = sum(self.sizes)
        length = self.emb[0].ids.size(1)
        arrays = [torch.empty((totals, length, width), dtype=torch.float32)
                  for width in (*self.widths, 2*layer.mlp.gate_proj.out_features, layer.mlp.gate_proj.out_features)]
        start = 0
        for j, size in enumerate(self.sizes):
            idx = slice(start, start + size)
            for x in arrays[:6]:
                buf = memoryview(x[idx].numpy()).cast("B")
                assert f.readinto(buf) == len(buf)
            du, v = recover(layer.mlp, arrays[4][idx], arrays[5][idx])
            if (sha(du), sha(v)) != self.digests[i][j]:
                raise ArithmeticError(f"MLP replay mismatch {i} {j}")
            arrays[6][idx].copy_(du)
            arrays[7][idx].copy_(v)
            start += size
        assert not f.read(1)
        f.close()
        return arrays

    def finish(self, model, first, second):
        poll()
        t = perf_counter()
        n = sum(self.sizes)
        assert len(set(first)) == len(first) == len(second) == len(set(second)) > 0
        sets = [torch.arange(n), torch.tensor(sorted(first)), torch.tensor(sorted(second))]
        masks = torch.zeros(3, n, dtype=torch.float64)
        for row, idx in zip(masks, sets, strict=True):
            row[idx] = 1./len(idx)
        small = masks @ torch.cat(self.small).double()
        parts = [embedding_gram(self.emb, masks), small @ small.T]
        extent = sum(f.tell() for f in self.streams)
        read_s, gemm_s = 0., 0.
        for i, layer in enumerate(model.model.layers):
            poll()
            start = perf_counter()
            arrays = self.layer(i, layer)
            mark = perf_counter()
            read_s += mark-start
            parts.append(sum(aggregate(arrays[x], arrays[y], sets)
                             for x, y in [(0, 1), (2, 3), (4, 6), (7, 5)]))
            del arrays
            gemm_s += perf_counter()-mark
        gram = sum(parts)
        return dict(raw=cosine(gram, False), centered=cosine(gram, True), gram=gram.tolist(),
                    parts=[p.tolist() for p in parts], stored_bytes=extent, write_s=self.write_s,
                    recover_s=read_s, gemm_s=gemm_s, finish_s=perf_counter()-t,
                    fingerprints=2*len(self.sizes)*len(self.streams))
