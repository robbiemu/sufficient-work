"""Optimistic joint K/V accounting at the earned levels of the frozen five-check grant."""
from argparse import ArgumentParser
from pathlib import Path

import numpy as np

import json
from inputs import prior, iv, frozen, inputs, save, decode, digest, PILOTS


def lattice(x):
    if not x.any():
        return np.zeros_like(x, dtype=np.int64), 0
    exp = int(np.frexp(np.abs(x[x != 0]))[1].min()) - 8
    z = np.ldexp(x, -exp)
    assert np.abs(z).max() < 2**63
    y = z.astype(np.int64)
    assert np.array_equal(z, y)
    mask = int(np.bitwise_or.reduce(np.abs(y).ravel()))
    shift = (mask & -mask).bit_length()-1
    return y >> shift, exp + shift


def historic_tape(offset, source=None):
    ref = frozen(offset)
    m = ref["pool"]
    records = PILOTS / "native-discovery-follow-up/aggregate/receipts/matched-seals.json"
    old = next(r for case in json.loads(records.read_bytes())["cases"] if case["nominal"] == 65536
               for r in case["rows"] if r["offset"] == offset)
    u = (np.load(source, allow_pickle=False) if source else
         prior.p.ref.ClockForest(prior.p.ref.dyadic_roots(m), ref["seed"]).complete(m))
    assert u.shape == (m,) and u.dtype == np.dtype("<f8") and digest(u) == old["shared_mark_sha256"]
    return u


def native(raw, offset, tape=None):
    q, k, v, m = inputs(raw, "pg19-65536", offset)
    ref = frozen(offset)
    assert ref["issued"] and (m, len(k)) == (ref["pool"], ref["visible"])
    u = historic_tape(offset, tape)
    origin, ids = prior.base_shift(q, k, m, len(k))
    assert ids.tolist() == ref["origin_rows"]
    cuts = np.array(ref["physical_budget"]["earned_tau"])
    return q, k, m, ref, u, origin, cuts


def bill(caps, boundaries, ref, u, tau):
    m, n = ref["pool"], ref["visible"]
    widths = np.diff(np.r_[boundaries, m])
    p = np.minimum(1., iv.up(caps / iv.down(tau)[:, None]).max(axis=0))
    full = np.repeat(p, widths)
    hit = iv.down(u) <= full
    hit[0] = False
    proposed = int(hit.sum())
    raw_k = (n - m + 1 + proposed) * 256
    joint = raw_k + ref["V_B"]
    budget = ref["baseline_split_K_B"] + ref["baseline_split_V_B"]
    return dict(regions=len(boundaries), proposals=proposed, expected=float(full[1:].sum()),
                skipped=int((~np.logical_or.reduceat(hit, boundaries)).sum()),
                raw_K_B=raw_k, V_B=ref["V_B"], before_index_joint_B=joint,
                room_B=budget - joint)


def evaluate(raw, offset, tape=None):
    q, k, m, ref, u, origin, cuts = native(raw, offset, tape)
    qi, qe = lattice(q)
    ki, ke = lattice(decode(k[:m]))
    assert 2 * 128 * int(abs(qi).max()) * int(abs(ki).max()) < 2**63
    shift = qe + ke + 266
    assert shift >= 0
    table = []
    true = qi @ ki.T
    true[:, 0] = -(1 << 62)
    for fmt, order in [("joint", np.arange(128)), ("contiguous", np.arange(128)),
                       ("rotary_pairs", np.arange(128).reshape(2, -1).T.ravel())]:
        blocks = order.reshape(-1, 128 if fmt == "joint" else 32)
        dot = np.stack([qi[:, b] @ ki[:, b].T for b in blocks])
        assert (dot.sum(axis=0)[:, 1:] == true[:, 1:]).all()
        dot[:, :, 0] = -(1 << 62)
        for width in (4, 8, 16, 32, 64, 128, 256):
            boundaries = np.array([a for a, _ in prior.frontiers(m, width)])
            upper = np.maximum.reduceat(dot, boundaries, axis=2).sum(axis=0)
            joint = np.maximum.reduceat(true, boundaries, axis=1)
            assert (upper >= joint).all()
            caps = prior.enclose_weights(upper.astype(object) << shift, origin)[1]
            result = bill(caps, boundaries, ref, u, cuts)
            if fmt == "joint" and width == 16:
                assert result["proposals"] == ref["prefix_proposals"]
                assert result["room_B"] - ref["cap_B"] - ref["descriptor_B"] == ref["split_joint_margin_B"]
            excess = np.ldexp((upper - joint).astype(float), qe + ke) / np.sqrt(128.)
            table.append(dict(groups=fmt, width=width, **result,
                              median_excess=float(np.median(excess)),
                              p95_excess=float(np.quantile(excess, .95))))
            print(offset, fmt, width, result["proposals"], result["room_B"], result["skipped"])
    return dict(offset=offset, nominal=65536, m=m, n=len(k), origin_rows=ref["origin_rows"],
                earned=cuts.tolist(), stops=ref["stops"], output_sha256=ref["output_sha256"],
                common_norm_B=128, split_K_B=ref["baseline_split_K_B"], split_V_B=ref["baseline_split_V_B"],
                observations=table)


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("raw", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--offset", type=int, default=127)
    p.add_argument("--tape", type=Path)
    p.add_argument("--save-tape", type=Path)
    a = p.parse_args()
    if a.save_tape:
        np.save(a.save_tape, historic_tape(a.offset, a.tape), allow_pickle=False)
    else:
        save(a.out, evaluate(a.raw, a.offset, a.tape))
