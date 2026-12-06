"""Offline control for packing the sufficient four scalars per head."""
from itertools import combinations
import math
import struct

import numpy as np

from live_terminal import HEADS, PRICE, TARGET, WIDTH, bf16_center, fixture_suite, read_tape, validate_fixture


def sum_warp_by_coordinate(x):
    lanes = np.zeros(32, dtype=np.float32)
    for batch in x.reshape(4, 32):
        lanes += batch
    for shift in (16, 8, 4, 2, 1):
        lanes = lanes[:shift] + lanes[shift:]
    return lanes[0]


def projection(fixture):
    prim = np.frombuffer(fixture.image, dtype="<f4", count=HEADS * (WIDTH + 1)).reshape(HEADS, WIDTH + 1)
    aux = np.frombuffer(fixture.image, dtype="<f8", count=4 * HEADS, offset=prim.nbytes).reshape(4, HEADS)
    v, u = map(np.float32, fixture.caps)
    tol = np.float32(TARGET) * v
    records = np.empty((HEADS, 4), dtype="<f4")
    if fixture.centered:
        encoded = struct.unpack_from("<128f6d", fixture.image, 3288)
        anchor = np.asarray(encoded[:WIDTH], dtype=np.float32)
        initial_mass = encoded[WIDTH:]
    for h, (mass, *n) in enumerate(prim):
        q = np.asarray(n, dtype=np.float32) * (np.float32(1.0) / mass)
        y = np.asarray([bf16_center(x) for x in q], dtype=np.float32)
        dq = q - y
        cap = np.sqrt(sum_warp_by_coordinate(y * y)) + tol
        slack = tol - np.sqrt(sum_warp_by_coordinate(dq * dq))
        radius = cap
        projected_mass = mass
        if fixture.centered:
            gap = y - anchor
            radius = np.sqrt(sum_warp_by_coordinate(gap * gap))
            projected_mass = np.float32(initial_mass[h]) if mass > 0. else np.float32(-1.)
        a, b, e, d = aux[:, h].astype(np.float32)
        numeric = e + np.float32(2. ** -28) * d
        risk = (a + radius * b + numeric * (u + cap)) - slack * mass
        records[h] = (projected_mass, risk, slack, radius)
    return records.tobytes()


def rank(fixture, payload):
    mass, risk, slack, radius = np.frombuffer(payload, dtype="<f4").reshape(HEADS, 4).T
    choices = []
    for candidate in read_tape(fixture.tape, fixture.centered):
        a, b, c, snap, dz = [np.asarray(x, dtype=np.float32)
                            for x in (candidate.a, candidate.b, candidate.c, candidate.snap, candidate.dz)]
        key = a + radius * b
        for added in (1, 2, 3):
            if candidate.old & added:
                continue
            action = (candidate.page, candidate.old, candidate.old | added)
            if fixture.centered and added != 3:
                continue
            price = PRICE[action[1:]]
            delta = dz if added & 1 and not fixture.centered else np.zeros(HEADS, dtype=np.float32)
            if added == 1:
                value = c - snap if candidate.old == 0 else np.float32(0.)
                gain = (key + value) + slack * delta
            elif added == 2:
                gain = c if candidate.old != 1 else snap
                if candidate.observation >= 0:
                    gain = np.asarray(fixture.observations[candidate.observation], dtype=np.float32)
            else:
                gain = (key + c) + slack * delta
            choices.append((action, price, gain, delta))
    entries = [()] + [(x,) for x in choices] + list(combinations(choices, 2))
    ranked = []
    for options in entries:
        if len(options) == 2 and options[0][0][0] == options[1][0][0]:
            continue
        r, z = risk.copy(), mass.copy()
        for _, _, gain, delta in options:
            r -= gain
            z += delta
        if np.any(mass <= 0.) or np.any(z <= 0.):
            continue
        peak = float(np.max(r / z))
        if not math.isfinite(peak):
            continue
        price = sum(x[1] for x in options)
        ranked.append(((0, price, peak) if peak <= 0. else (1, peak, price), tuple(x[0] for x in options)))
    return min(ranked, key=lambda result: result[0])[1] if ranked else fixture.fixed


def main():
    fixtures = list(fixture_suite())
    for fixture in fixtures:
        source, _ = validate_fixture(fixture)
        scalars = projection(fixture)
        assert len(scalars) == 96
        assert rank(fixture, scalars) == source, fixture.name
    print(f"All {len(fixtures)} offline 96-byte action forecasts match the independent vector forecasts")


if __name__ == "__main__":
    main()
