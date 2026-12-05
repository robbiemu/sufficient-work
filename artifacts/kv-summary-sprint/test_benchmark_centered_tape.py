"""Local CPU checks of the Torch benchmark, including a real retry at 0.05."""
from fractions import Fraction
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import torch

import benchmark_centered_tape as b


def arithmetic():
    u = Fraction(1, 2**53)
    assert (1-u)**2 <= 128*Fraction(b.SCALE)**2 <= (1+u)**2
    x = torch.logspace(-94, 0, 5000, base=2., dtype=torch.float64)
    ref = x.bfloat16().double()
    xs = torch.cat((x, ref, torch.nextafter(ref, torch.zeros_like(x)),
                    torch.nextafter(ref, torch.full_like(x, torch.inf))))
    low = b.floor_bf16(xs)
    succ = (low.view(torch.int16) + 1).view(torch.bfloat16)
    assert ((low.double() <= xs) & (xs < succ.double())).all()


def trial(path, allowance, opens, retry):
    # Uniform weights, a constant sealed value, and two zero suffix rows.
    # The near-midpoint BF16 result uses >0.006 of the loose lower scale.
    value = 162 / 128
    q = np.zeros((6, 128), np.uint16)
    k = np.zeros((130, 128), np.uint16)
    v = k.copy()
    v[:128, 0] = 0x3f80 + 34
    scale = value / 2
    np.savez(path, q=q, k=k, v=v, center=v[:1], operator=np.zeros(1),
             center_error=np.array([allowance * scale * 130 / 128]),
             key_peak=0., cap_lo=scale, cap_hi=value)
    a = b.Cache(path, torch.device("cpu"))
    a.reset()
    y, bounds, ids, fallback = a.step(b.candidate)
    a.verify_append()
    assert len(ids) == opens and fallback == retry
    assert torch.count_nonzero(y[:, 1:]) == 0
    for coordinate, bound in zip(y[:, 0].tolist(), bounds.tolist()):
        error = abs(Fraction(coordinate) / Fraction(value) - Fraction(128, 130))
        assert error <= Fraction(bound) <= Fraction(1, 20)
    a.reset()
    a.q[0, 0] = 516
    try:
        a.step(b.candidate)
    except ArithmeticError:
        assert a.used == a.n-1
    else:
        raise AssertionError("invalid query committed")


if __name__ == "__main__":
    arithmetic()
    with TemporaryDirectory() as directory:
        path = Path(directory) / "single.npz"
        trial(path, 0., 0, False)
        trial(path, .10, 1, False)
        trial(path, .0449, 0, True)
    print("Directed BF16, closed, opened, retry and refusal checks passed")
