"""Freeze a query-independent metric and four-by-three scheduled phase templates."""
import argparse
from pathlib import Path

import numpy as np

from inputs import checksum, decode, digest, prior, save

CONTROL = "183806edfc906176b077ad0af9bf4e829e0c393004b223977a0e1f47c05df3b1"
LENGTHS = (16384, 32768, 65536)
OFFSETS = (0, 127, 255, 383)
PHASES = tuple(n - 448 + t for n in LENGTHS for t in OFFSETS)
BASE = np.dtype([("basis", "<i2", (128, 128)), ("bits", "u1", (2, 128))])
PHASE = np.dtype([("a", "<f4", (4, 128)), ("g", "<f4", 128), ("pi", "<f4", (4, 4)),
                  ("pad", "u1", 64)])
assert BASE.itemsize == 33024 and PHASE.itemsize == 2688
BANK = Path(__file__).with_name("prefill-bank.bin")


def allocate(weights):
    z = weights.copy()
    bits = np.zeros(128, dtype="u1")
    out = []
    for stage in range(2):
        for count in range(256):
            i = z.argmax()
            bits[i] += 1
            z[i] *= .5 if bits[i] < 7 else 0.
        out.append(bits.copy())
    return out


def fit_phase(coeff):
    a = coeff.mean(axis=0)

    def residual(g):
        lam = (coeff * a / g**2).sum(axis=2) / np.square(a / g).sum(axis=1)
        lam = np.maximum(0., lam)
        return lam, (coeff - lam[..., None] * a) / g

    _, z = residual(np.ones(128))
    g = np.sqrt(np.maximum(np.std(z.reshape(-1, 128), axis=0), 1.e-5))
    lam, z = residual(g)
    u = np.linalg.norm(z.reshape(-1, 4, 4, 32), axis=-1)
    pi = np.quantile(u / np.maximum(lam[..., None], .01), .1, axis=0)
    return a, g, pi


def fit(control):
    """Fit only on prefix positions 0..65087, never on a decode query or value."""
    assert checksum(control) == CONTROL
    with np.load(control, allow_pickle=False) as archive:
        words = archive["k"][:65024]
        samples = archive["pre"]
    assert words.shape == (65024, 128) and samples.shape == (4068, 4, 128)
    x = decode(words)
    x[0] = x[1]   # charged exact sink, excluded from the sampling pool
    loc = x.reshape(-1, 128, 128)
    diff = (loc - loc.mean(axis=1, keepdims=True)).reshape(-1, 128)
    eig, vec = np.linalg.eigh(diff.T @ diff / len(diff))
    root = (vec * np.sqrt(np.maximum(eig, eig[-1] * 1.e-5))) @ vec.T
    f = np.float32(1.) / np.float32(5000000.) ** (np.arange(0, 128, 2, dtype="f4") / 128)
    positions = np.arange(0, 65088, 16)[:, None, None]
    train = np.stack([prior.rotate(decode(samples), target - positions, f.astype(float))
                      for target in PHASES]) / np.sqrt(128.)
    data = train.reshape(-1, 128)
    _, _, axes = np.linalg.svd(data @ root, full_matrices=False)
    bb = np.rint((axes @ np.linalg.inv(root)) * 4096.)
    assert np.max(np.abs(bb)) < 32768
    base = np.zeros(1, dtype=BASE)
    base["basis"][0] = bb
    b = bb / 4096.
    coeff = np.linalg.solve(b.T, data.T).T
    importance = np.sqrt((coeff**2).mean(axis=0))
    cells = (x @ b.T).reshape(-1, 128, 128)
    span = np.ceil(cells.max(axis=1)*64.) - np.floor(cells.min(axis=1)*64.)
    base["bits"][0] = allocate(span.mean(axis=0)*importance)
    phases = np.zeros(len(PHASES), dtype=PHASE)
    for rec, block in zip(phases, coeff.reshape(train.shape)):
        rec["a"], rec["g"], rec["pi"] = fit_phase(block)
    info = dict(calibration="Spark CUDA teacher-forced prefill only",
                control_sha256=CONTROL, prefill_K_rows=len(words), prefill_K_sha256=digest(words),
                prefill_Q_stride=16, prefill_Q_count=len(samples), prefill_Q_sha256=digest(samples),
                position_targets=list(PHASES), bits=base["bits"][0].tolist())
    return base.tobytes() + phases.tobytes(), info


def unpack(wire):
    assert len(wire) == BASE.itemsize + len(PHASES) * PHASE.itemsize
    base = np.frombuffer(wire, BASE, count=1)[0]
    phases = np.frombuffer(wire, PHASE, offset=BASE.itemsize)
    sizes = base["bits"].astype(int)
    assert sizes[1].max() <= 7 and (sizes[0] <= sizes[1]).all()
    assert sizes.sum(axis=1).tolist() == [256, 512]
    assert all(np.isfinite(phases[k]).all() for k in ("a", "g", "pi"))
    assert (phases["g"] > 0.).all() and (phases["pi"] >= 0.).all()
    return base, phases


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("control", type=Path)
    p.add_argument("bank", type=Path)
    p.add_argument("receipt", type=Path)
    args = p.parse_args()
    wire, info = fit(args.control)
    unpack(wire)
    args.bank.write_bytes(wire)
    info.update(bank_B=len(wire), bank_sha256=checksum(args.bank))
    save(args.receipt, info)
    print(info["bank_B"], info["bank_sha256"])
