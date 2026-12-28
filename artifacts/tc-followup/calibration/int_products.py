"""Whole-table dense and sparse baselines. Include stacking, transposes and packing."""
import ctypes
import json
from hashlib import sha256
from pathlib import Path
import subprocess
from time import perf_counter
import numpy as np
from night_guard import poll

SRC = Path(__file__).with_name("tiles.cpp")
FLAGS = ["-std=c++17", "-march=armv8.6-a+i8mm", "-O3", "-funroll-loops", "-fPIC", "-shared"]


class Kernels:
    def __init__(self):
        self.lib = ctypes.CDLL(str(Path("bins/tiles.so").resolve()))
        byte = np.ctypeslib.ndpointer(dtype=np.int8, ndim=2, flags=("C_CONTIGUOUS", "ALIGNED"))
        word = np.ctypeslib.ndpointer(dtype=np.int32, ndim=2, flags=("C_CONTIGUOUS", "ALIGNED", "WRITEABLE"))
        args = [byte, byte, word, ctypes.c_int, ctypes.c_int, ctypes.c_int]
        self.lib.dense.argtypes = args
        self.lib.sparse.argtypes = [byte]+args
        self.lib.dense.restype = self.lib.sparse.restype = ctypes.c_int

    def base(self, left, right):
        m, k = left.shape
        n, d = right.shape
        assert k == d and k <= 8192
        out = np.empty((m, n), dtype=np.int32)
        assert self.lib.dense(left, right, out, m, n, k) == 0
        return out

    def correction(self, before, after, other):
        m, k = before.shape
        n, d = other.shape
        assert before.shape == after.shape and k == d and k <= 8192
        out = np.empty((m, n), dtype=np.int32)
        assert self.lib.sparse(before, after, np.ascontiguousarray(other.T), out, m, n, k) == 0
        return out

    def run(self, w, x, method):
        # Product bounds are 128*128*k for dense and 255*128*k for the correction.
        if method == "dense":
            out = self.base(np.vstack(w), np.vstack(x))
        elif method == "weight":
            cols = np.vstack(x)
            raw = self.base(w[0], cols)
            out = np.vstack([raw, raw+self.correction(*w, cols)])
        else:
            assert method == "activation"
            rows = np.vstack(w)
            raw = self.base(rows, x[0])
            out = np.hstack([raw, raw+self.correction(*x, rows).T])
        return out.reshape(2, len(w[0]), 2, len(x[0]))


def build():
    poll(force=True)
    t = perf_counter()
    assert "i8mm" in Path("/proc/cpuinfo").read_text().split()
    out = Path("bins/tiles.so")
    out.parent.mkdir(exist_ok=True)
    assert not out.exists() and not out.is_symlink()
    temp = out.with_suffix(".part")
    assert not temp.is_symlink()
    subprocess.run(["g++", *FLAGS, str(SRC), "-o", str(temp)], check=True, timeout=30)
    temp.rename(out)
    k = Kernels()
    rng = np.random.default_rng(20261225)
    checks = 0
    for m, n, d in [(16, 16, 16), (128, 64, 896), (32, 64, 4864)]:
        poll()
        w, x = [[rng.integers(-128, 128, size=(i, d), dtype=np.int8) for _ in range(2)]
                for i in (m, n)]
        for mode in ("arbitrary", "equal", "opposites"):
            if mode == "equal":
                x[1][:], w[1][:] = x[0], w[0]
            elif mode == "opposites":
                for a, b in [x, w]:
                    a.fill(-128)
                    b.fill(127)
            ref = (np.vstack(w).astype(float) @ np.vstack(x).astype(float).T).reshape(2, m, 2, n)
            for method in ("dense", "weight", "activation"):
                got = k.run(w, x, method)
                assert np.array_equal(got, ref)
                checks += got.size
    result = dict(flags=FLAGS, compiler=subprocess.check_output(["g++", "-dumpfullversion"],
                  text=True).strip(), total=checks, source=sha256(SRC.read_bytes()).hexdigest(),
                  binary=sha256(out.read_bytes()).hexdigest(), time=perf_counter()-t)
    with Path("receipts/kernel-build.json").open("x") as f:
        json.dump(result, f, sort_keys=True)
    print(result)


if __name__ == "__main__":
    assert __debug__
    build()
