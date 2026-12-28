"""Compare Lean reports with _approx_rows on the recorded integer-tick inputs."""
import ast
from fractions import Fraction
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path
from types import SimpleNamespace
import sys


WORKER = Path(__file__).resolve().parents[1] / "products.py"


def dyadic(ticks, bits):
    # Convert after scaling so even a very large integer need not fit a float.
    value = Fraction(ticks, 1 << bits)
    encoded = float(value)
    if value != Fraction(encoded):
        raise ValueError("fixture must be exactly representable in binary64")
    return encoded


def load_scalar(path):
    """Run the worker's two scalar definitions with their closure inputs.

    This branch keeps the Lean-only checkout's replay free of NumPy.
    It supplies the already lifted input maxima and checks the center lift.
    """
    body = ast.parse(path.read_text()).body
    ticks, = (d for d in body if isinstance(d, ast.FunctionDef) and d.name == "_ticks")
    rows, = (d for d in body if isinstance(d, ast.FunctionDef) and d.name == "_approx_rows")
    cell, = (d for d in rows.body if isinstance(d, ast.FunctionDef) and d.name == "cell")
    program = compile(ast.Module(body=[ticks, cell], type_ignores=[]), str(path), "exec")

    def evaluate(f):
        scope = dict(isqrt=isqrt, bounded=True, wm=[f["w"]], xm=[f["x"]], k=f["k"])
        exec(program, scope)
        return scope["cell"](0, 0, dyadic(f["T"], 532))

    return evaluate


def load_worker():
    try:
        import numpy as np
    except ModuleNotFoundError as ex:
        if ex.name != "numpy":
            raise
        return None

    sys.path.insert(0, str(WORKER.parent))
    from products import _approx_rows

    def evaluate(f):
        wm, xm = np.zeros(64), np.zeros(64)
        wm[-1] = dyadic(f["w"], 133)
        xm[:32] = 1  # Outside the selected task.
        xm[-1] = dyadic(f["x"], 133)
        w = SimpleNamespace(raw=SimpleNamespace(shape=(64, f["k"])), mx=wm)
        x = SimpleNamespace(mx=xm)
        sums = np.array([[[dyadic(f["T"], 532)]]])
        return _approx_rows(sums, w, x, slice(32, 64), True)[0][0][0]

    return f"_approx_rows with NumPy {np.__version__}", evaluate


def check(path):
    checks = [("worker scalar definitions", load_scalar(WORKER))]
    if worker := load_worker():
        checks.append(worker)
    rows = [json.loads(line) for line in path.read_text().splitlines()]
    exact = {
        "all zero": 0,
        "cancellation": sum([1 << 53, 1, -(1 << 53)]) ** 2,
        "perfect square root": 1,
        "rounded decoded residual": (1 - (1 << 218)) ** 2,
        "rounded square and addition": ((1 << 27) + 1) ** 2 + 1,
    }
    formula = {"below shift", "on shift", "above shift", "maximum width"}
    if {f["name"] for f in rows} != exact.keys() | formula or len(rows) != len(exact) + len(formula):
        raise ValueError("unexpected fixture inventory")
    for f in rows:
        d = -(-(f["w"] * f["x"] * f["k"] ** 2) // (1 << 52))
        a = -(-f["T"] // (1 << 39))
        if (d, a) != (f["delta"], f["a"]):
            raise ValueError(f"{f['name']}: intermediate shifts disagree")
        for mode, evaluate in checks:
            if evaluate(f) != (f["T"], f["E"]):
                raise ValueError(f"{f['name']}: Lean and {mode} disagree")
        truth = exact.get(f["name"])
        if f["truth"] != truth or (truth is not None and abs(truth - f["T"]) > f["E"]):
            raise ValueError(f"{f['name']}: exact loss or enclosure mismatch")
    for mode, _ in checks:
        print(f"Python {sys.version.split()[0]} checked {len(rows)} radius fixtures against {mode}")
    print(f"products.py SHA-256 {sha256(WORKER.read_bytes()).hexdigest()}")


if __name__ == "__main__":
    check(Path(sys.argv[1]))
