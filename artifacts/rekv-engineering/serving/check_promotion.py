"""Check device seal payload, outward endpoints, operator fields and sticky rejection."""

from fractions import Fraction
from pathlib import Path
import sys
from types import SimpleNamespace

import numpy as np
import torch

HERE = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(HERE / "device"), str(HERE / "seal")]
from check_seals import check_geometry, fixtures
from promotion import promote, promote_at
from seal import TileSeals, seal_tiles, widen


def allocate(k, v):
    n = len(k)

    def raw(x):
        return torch.from_numpy(x.reshape(-1, 128).view("i2")).view(torch.bfloat16).cuda()

    def empty(shape, dtype):
        return torch.empty(shape, dtype=dtype, device="cuda")

    return SimpleNamespace(
        tiles=n, pages=4*n, k=raw(k), v=raw(v),
        **{name: empty((n, 128), torch.bfloat16) for name in ("_km", "_ks", "_vm", "_vs")},
        _key_hi=empty(k.shape, torch.int8), _shared=empty(k.shape, torch.int8),
        geometry=empty((12, 4*n), torch.float32), scales=empty((3,), torch.float32).zero_(),
    )


def fields(r):
    return (r._km, r._ks, r._vm, r._vs, r._key_hi, r._shared, r.geometry)


def check(k, v):
    n = len(k)
    cpu = seal_tiles(k, v, "frobenius")
    r = allocate(k, v)
    endpoints = []
    for i in range(n):
        r.scales.zero_()
        promote(r, i)
        endpoints.append(r.scales.clone())
    upper, lower, tau = torch.stack(endpoints).cpu().numpy().T
    for vs, t in zip(lower, tau):
        assert Fraction(float(t)) >= Fraction(float(vs)) / 20

    km, ks, vm, vs = [x.view(torch.int16).cpu().numpy().view("u2") for x in fields(r)[:4]]
    hi, shared, g = [x.cpu().numpy() for x in fields(r)[4:]]
    for name, value in zip(("km", "ks", "vm", "vs"), (km, ks, vm, vs)):
        np.testing.assert_array_equal(widen(value), widen(getattr(cpu, name)))
    np.testing.assert_array_equal(hi, cpu.key_high)
    np.testing.assert_array_equal(shared, cpu.shared)
    assert np.all((g >= 0) & (g <= 2.**60)) and np.all(g[:10] <= 2.**26)
    assert np.all(g[3::2] <= 8*g[2::2])
    assert np.all(cpu.value_affine_upper <= 128*upper)
    check_geometry(k, v, TileSeals(km, ks, vm, vs, hi, shared, g, lower, upper, cpu.value_affine_upper))

    batch = allocate(k, v)
    promote(batch, 0, n-1)
    promote(batch, n-1)
    for one, many in zip(fields(r), fields(batch)):
        assert torch.equal(one, many)
    assert torch.equal(batch.scales, torch.stack(endpoints).amax(0))
    promote(batch, 0, n, tight=True)
    tight = batch.geometry.cpu().numpy()
    np.testing.assert_array_equal(tight[::2], g[::2])
    np.testing.assert_array_equal(tight[1], g[1])
    assert np.all(tight <= g) and np.any(tight[3::2] < 0.5*g[3::2])
    check_geometry(k, v, TileSeals(km, ks, vm, vs, hi, shared, tight, lower, upper, cpu.value_affine_upper))


def check_domains():
    zero = np.zeros((2, 128, 128), dtype="u2")
    r = allocate(zero, zero)
    promote(r, 0, 2)
    assert all(not torch.count_nonzero(x) for x in (*fields(r), r.scales))
    for target in (r.k, r.v):
        for word in (0x0001, 0x2381, 0x2401, 0x4781, 0x7F80, 0x7FC0):
            target.view(torch.int16)[127, 127] = word
            r.scales.zero_()
            promote(r, 0)
            promote(r, 1)
            assert r.scales[0].item() == float("inf")
            assert all(torch.isfinite(x).all() for x in fields(r))
            assert target.view(torch.int16)[127, 127].item() == word
        target.zero_()


def check_graph(k, v):
    r = allocate(k, v)
    reference = allocate(k, v)
    promote(reference, 0, 2, tight=True)
    for x in fields(r):
        x.fill_(-1)
    row = torch.tensor(-1, dtype=torch.int32, device="cuda")
    promote_at(r, row, tight=True)
    graph = torch.cuda.CUDAGraph()
    with torch.cuda.graph(graph):
        promote_at(r, row, tight=True)
    for i in (-1, 0, 126, 128, 254, 383):
        row.fill_(i)
        graph.replay()
    assert all((x == -1).all() for x in fields(r))
    assert not torch.count_nonzero(r.scales)
    for i in (127, 255):
        row.fill_(i)
        graph.replay()
    for a, b in zip((*fields(r), r.scales), (*fields(reference), reference.scales)):
        assert torch.equal(a, b)


if __name__ == "__main__":
    rng = np.random.default_rng(2571)
    operands = []
    for raw in fixtures():
        shape = (2, 128, 128)
        normal = rng.standard_normal(shape).astype("f4")
        normal[1] *= np.exp2(rng.integers(-36, 13, size=(128, 128)))
        mixed = (normal.view("u4") >> 16).astype("u2")
        operands.append(np.concatenate((raw, mixed), 0))
    check(*operands)
    check_domains()
    check_graph(*(x[-2:] for x in operands))
    print("Device promotion passed payload, Frobenius, Gram, scale, batch, rejection and graph checks")
