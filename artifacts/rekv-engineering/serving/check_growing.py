"""Directed GPU checks of visible prefixes, graph replay and checked recovery."""

import numpy as np
import torch

from growing import GrowingGroup, PASS
from dense import checked_dense


def words(x):
    return x.cpu().view(torch.int16).numpy().view(np.uint16)


def verify(group, q, k, v):
    pressure = group.pressure.cpu().numpy()
    assert np.all((0 <= pressure) & (pressure <= PASS))
    _, upper = checked_dense(*map(words, (q, k, v, group.out)))
    assert np.all(upper <= pressure), (upper, pressure)
    assert group.cursor.item() == len(k)
    assert torch.equal(group.k[:len(k)], k) and torch.equal(group.v[:len(v)], v)
    return float(upper.max())


def make_inputs(n):
    def rand(rows):
        return torch.randn((rows, 128), device="cuda", dtype=torch.bfloat16)

    return rand(6), rand(n), rand(n)


def poison_padding(group):
    for operand in (group.k, group.v):
        operand[group.rows:].fill_(float("nan"))
    for header in (group._km, group._ks, group._vm, group._vs):
        header[group.sealed_tiles:].fill_(float("nan"))


def check_graph(promotion, delay=0):
    start, capacity = 254, 385
    q, k, v = make_inputs(capacity)
    q[0, 0] = 2. ** -60  # Force one dense head, including on partial tiles.
    v[255] *= 8
    eager, live = [GrowingGroup(k[:start], v[:start], capacity=capacity, promotion=promotion,
                                promotion_delay=delay)
                   for _ in range(2)]
    initial = (start - delay) // 128
    for g in (eager, live):
        assert g.sealed_tiles == initial
        poison_padding(g)
    key, value = k[0].clone(), v[0].clone()
    position = torch.tensor(-1, device="cuda", dtype=torch.int64)
    live.append_and_enqueue_at(q, key, value, position)  # Compile without appending.
    graph = torch.cuda.CUDAGraph()
    with torch.cuda.graph(graph):
        live.append_and_enqueue_at(q, key, value, position)
    maximum = 0.
    for i in range(start, capacity):
        if i == start:
            # Nonsequential boundary and a value that would wrap on narrowing.
            for wrong in (255, 2**32 + start, start - 1):
                position.fill_(wrong)
                graph.replay()
                assert torch.isnan(live.out).all() and torch.isposinf(live.pressure).all()
                assert live.cursor.item() == i and torch.isnan(live.k[i:]).all()
        key.copy_(k[i])
        value.copy_(v[i])
        position.fill_(i)
        graph.replay()
        eager.append_and_enqueue(q, key, value)
        if i in (254, 255, 256, 382, 383, 384) or (i - delay) % 128 in (126, 127, 0):
            n = i + 1
            sealed = (n - delay) // 128 if promotion else initial
            assert eager.rows == n and eager.sealed_tiles == live._active[1].item() == sealed
            for name in ("out", "pressure", "selected", "need", "scales", "geometry"):
                assert torch.equal(getattr(eager, name), getattr(live, name)), (i, name)
            assert live.need[0].item() == 1 and not live.need[1:].any()
            maximum = max(maximum, verify(live, q, k[:n], v[:n]))
    position.fill_(capacity)
    graph.replay()
    assert torch.isposinf(live.pressure).all() and torch.isnan(live.out).all()
    assert live.cursor.item() == capacity and torch.equal(live.k, k)
    return maximum


def check_wave():
    q, k, v = make_inputs(12 * 128 + 1)
    q *= 8
    g = GrowingGroup(k[:-1], v[:-1], capacity=1805)
    poison_padding(g)
    g.append_and_enqueue(q, k[-1], v[-1])
    selected = g.selected.tolist()
    assert g.checks.item() == 2 and len(set(selected)) == 8 and all(0 <= i < 12 for i in selected)
    return verify(g, q, k, v)


def check_rejection():
    q, k, v = make_inputs(258)
    k[254, 2] = 2. ** -60
    v[257, 42] = float("inf")
    g = GrowingGroup(k[:254], v[:254], capacity=258)
    poison_padding(g)
    maximum = 0.
    for i in (254, 255, 256):
        g.append_and_enqueue(q, k[i], v[i])
        assert torch.isposinf(g.scales[0]) and g.need.all() and (g.selected == -1).all()
        maximum = max(maximum, verify(g, q, k[:i+1], v[:i+1]))
    g.append_and_enqueue(q, k[257], v[257])
    assert torch.isposinf(g.pressure).all() and torch.isnan(g.out).all()

    # An empty cache and zero values. An inadmissible query cannot pass
    # simply because the value scale is zero. A later valid query recovers.
    g = GrowingGroup(k[:0], v[:0], capacity=1, promotion=False, initial_tiles=0)
    q[0, 0] = float("nan")
    g.append_and_enqueue(q, k[0], v[0].zero_())
    assert torch.isposinf(g.pressure[0]) and torch.isnan(g.out[0]).all()
    q[0, 0] = 0.
    g.enqueue(q)
    verify(g, q, k[:1], v[:1])
    try:
        g.append(k[1], v[1])
    except ValueError:
        assert g.rows == 1
    else:
        raise AssertionError("append exceeded capacity")
    return maximum


if __name__ == "__main__":
    torch.manual_seed(2027)
    bound = max(check_graph(True, d) for d in (0, 1, 37, 127))
    bound = max(bound, check_graph(False), check_wave(), check_rejection())
    print(f"Growing reader checks passed. Largest directed normalized error bound {bound:.9g}.")
