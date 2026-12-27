"""Independent integer oracle and a synthetic round trip of both comparison revisions."""
import ast
from bisect import bisect_right
import gzip
from hashlib import sha256
import json
from math import isclose
from pathlib import Path
import resource
import sys
from time import perf_counter
from types import SimpleNamespace

import numpy as np

CAL = Path(__file__).resolve().parents[2] / "calibration"
sys.path.insert(0, str(CAL))
import centers as base
import repair as core

assert __debug__ and sys.byteorder == "little"
lib = core.load(sys.argv[1])


def fails(exc, fn, *args):
    try:
        fn(*args)
    except exc:
        return
    raise AssertionError(f"Expected {exc.__name__}")


def ticks(code, bits):
    # Exact units 2^-133 for BF16 and 2^-24 for binary16.
    exponent = (code & 32767) >> bits
    significand = code % (1 << bits)
    n = ((significand + (1 << bits)) << (exponent-1)) if exponent else significand
    return -n if code & 32768 else n


def integer_rows(raw):
    return [[ticks(int(u) >> 16, 7) for u in row] for row in raw.view(np.uint32)]


half = [ticks(h, 10) for h in range(0x7c00)]


def codes(raw, peak):
    obj = core.split(lib, raw, peak)
    for i, row in enumerate(integer_rows(raw)):
        mx = max(map(abs, row))
        for a, divisor in enumerate((peak, peak+1)):
            denom = divisor << 109
            u = mx or (divisor << 133)
            hi = bisect_right(half, u//denom)
            index = min({max(1, hi-1), min(hi, len(half)-1)},
                        key=lambda j: (abs(half[j]*denom-u), j % 2))
            unit = half[index]
            assert unit == obj.units[a, i]
            d = unit << 109
            word = []
            for v in row:
                q, r = divmod(abs(v), d)
                q += (2*r > d) or (2*r == d and q % 2)
                word.append((-1 if v < 0 else 1)*min(peak, q))
            assert word == obj.words[a][i].tolist()
    return obj


def channels():
    mantissa = np.arange(128, dtype=np.uint32)
    p = (np.arange(1, 255, dtype=np.uint32)[:, None] << 7) + mantissa
    u = np.vstack((np.zeros_like(mantissa), p))
    raw = (np.hstack((u, u | 32768)) << 16).view(np.float32)
    for peak in (7, 127):
        codes(raw, peak)
    for sign in (0, 32768):
        for q in range(1, 128):
            sub = np.array([[(sign+q) << 16]], dtype=np.uint32).view(np.float32)
            fails(core.Fallback, core.split, lib, sub, 7)
    print("All finite BF16 bit patterns covered by normal and signed-zero channel tests",
          "or 254 subnormal fallbacks")


class Kernel:
    def run(self, w, x, method):
        assert method == "dense"
        dot = np.vstack(w).astype(np.int32) @ np.vstack(x).astype(np.int32).T
        return dot.reshape(2, len(w[0]), 2, 64)


def matrix(m=64, tails=0):
    a = np.ones((m, 16), np.float32)
    a[1::2] *= -1
    a[:, 1::3] *= -1
    a[:tails, 0] *= 2.**-28
    a[19, 2] = -0.
    return a


def exact(w, x, allowed):
    a, b = codes(w, 7), codes(x, 127)
    dots = Kernel().run(a.words, b.words, "dense")
    rows, cols = integer_rows(w), integer_rows(x)
    y = np.array([[sum(u*v for u, v in zip(r, c)) for c in cols] for r in rows], object)
    losses = np.zeros((len(w)//64, 8, 2, 2), object)
    for i, j in np.ndindex(y.shape):
        for p, q in np.ndindex(2, 2):
            z = int(dots[p, i, q, j])*int(a.units[p, i])*int(b.units[q, j])
            losses[i//64, j//8, p, q] += (y[i, j] - (z << 218))**2
    for method in ("compact", "repair", "force"):
        out, e, detail = core.product(lib, a, b, method)
        sparse = method == "force" or (allowed and method == "repair")
        assert detail["used"] == ("repair" if sparse else "compact")
        assert detail["repair_products"] == (128*a.n+len(w)*b.n if sparse else 0)
        for i, j in np.ndindex(y.shape):
            value = int.from_bytes(out[i, j].tobytes(), "little", signed=True)
            assert value << (266+e) == y[i, j]
        assert core.costs(lib, out, e, dots, a, b) == losses.tolist()
    print("Oracle matched", len(w), "rows, tails", a.n, b.n, "admitted", allowed)


def limits():
    ones = np.ones((64, 16), np.float32)
    spread = ones.copy()
    spread[:, 0] = 2.**-40
    assert (core.split(lib, spread, 7).info[:, 1] == 24).all()
    spread[:, 0] /= 2
    fails(core.Fallback, core.split, lib, spread, 7)
    b = core.split(lib, ones, 127)
    cancel = ones.copy()
    cancel[:, ::2] *= -1
    c = core.split(lib, cancel, 127)
    for sign in (-1, 1):
        def power(r):
            return core.split(lib, ones*(sign*2.**r), 7)
        for route in ("compact", "repair"):
            y, e, _ = core.product(lib, power(65), b, route)
            assert e == -48 and core.at(y[0, 0]) == sign*(1 << 117)
            fails(core.Fallback, core.product, lib, power(66), b, route)
            assert not core.product(lib, power(84), c, route)[0].any()
            fails(core.Fallback, core.product, lib, power(85), c, route)
    for unit, shift in ((1, 86), (half[-1], 7)):
        obj = SimpleNamespace(units=np.full((2, 64), unit, np.int64))
        for dot in (-(1 << 31), (1 << 31)-1):
            z = ((1 << 118)-1)*(-1 if dot > 0 else 1)
            out = np.empty((64, 64, 2), np.uint64)
            out[:] = [z % (1 << 64), (z >> 64) % (1 << 64)]
            dots = np.full((2, 64, 2, 64), dot, np.int32)
            e = -48-shift
            cell = 512*(z - (dot*unit*unit << shift))**2
            assert cell.bit_length() == 247
            expect = cell << (532+2*e)
            result = core.costs(lib, out, e, dots, obj, obj)
            assert np.asarray(result, object).shape == (1, 8, 2, 2)
            assert all(x == expect for x in np.asarray(result, object).flat)
            fails(core.Fallback, core.costs, lib, out, e-1, dots, obj, obj)
    print("Digit, signed lift, target shift, decoded shift and 247-bit sum boundaries passed")


def long_dots():
    for k in range(1, 8193):
        width = (53-(k-1).bit_length())//2
        assert 20 <= width <= 26 and k*((1 << width)-1)**2 < 1 << 53
    for k in (896, 4864, 8192):
        width = (53-(k-1).bit_length())//2
        w = np.full((1, k), 255/128, np.float32)
        w[0, 0] = -2.**(8-2*width)
        x = np.repeat(w, 64, axis=0)
        x[1::2] *= -1
        a, b = core.split(lib, w, 7), core.split(lib, x, 127)
        assert a.n == 1 and b.n == 64 and a.info[0, 1] == width
        expected = sum(v*v for v in integer_rows(w)[0])
        for route in ("compact", "repair"):
            pair, e, info = core.product(lib, a, b, route)
            assert info["used"] == route
            for j in range(64):
                assert core.at(pair[0, j]) << (266+e) == (-1)**j * expected
    print("Digit bound holds for k=1..8192 and both products match at k=896,4864,8192")


def functions(source, names, **context):
    tree = ast.parse(source)
    tree.body = [f for f in tree.body if isinstance(f, ast.FunctionDef) and f.name in names]
    scope = dict(globals(), **context)
    exec(compile(tree, "<synthetic>", "exec"), scope)
    return SimpleNamespace(**{n: scope[n] for n in names})


class Archive:
    def __truediv__(self, name):
        assert name == "layer-00.json.gz"
        return self

    def read_bytes(self):
        return gzip.compress(self.payload, mtime=0)


def replay():
    old = functions((CAL/"calibrate.py").read_text(), ["encoded", "order"])
    w = dict(first=matrix(tails=6), second=matrix(tails=7), third=matrix())
    w["third"][0, 0] = 2.**-133
    x = dict(bank=matrix(tails=4))
    old.PROJECTION = list(w)
    old.TASKS = [(0, n) for n in w]
    old.load_layer = lambda *args: (w, x, 0.)
    old.FOLDER = Archive()
    kernel = Kernel()
    rows, pins = {}, []
    for pos, (name, raw) in enumerate(w.items()):
        a, (qw, sw, _) = base.weights(raw)
        b, (qx, sx, _) = base.activations(x["bank"])
        y, e, _ = base.dy.exact_target(a, b)
        costs = base.costs(y, e, kernel.run(qw, qx, "dense"), sw, sx)
        pins.append(base.five(costs, *raw.shape)["hashes"][0])
        check, _, _, table, _ = base.measure(raw, x["bank"], kernel, "dense",
                                              "bank", {}, pins[pos], None)
        rows[name] = dict(check=check, blocks=table, bank="bank", pos=pos)
    old.FOLDER.payload = old.encoded(dict(number=0, rows=rows))
    prior = json.loads(old.FOLDER.payload)["rows"]["first"]["check"]
    for key in ("w", "x"):
        assert isinstance(prior[key]["counts"], list)
        assert isinstance(rows["first"]["check"][key]["counts"], tuple)
    current = (CAL/"repair_run.py").read_text()
    previous = current.replace("old.encoded(prior)==old.encoded(check)", "prior==check")
    assert sha256(previous.encode()).hexdigest() == (
        "fa8a6ef3d62ac5eca8dc4d896fcc2eafb920b19fd547f7ce52e495a30c0db644")
    def run(source):
        f = functions(source, ["measure", "operation", "same", "layer"],
                      old=old, poll=lambda: None)
        return f.layer(0, None, None, lib, kernel, pins)
    fails(AssertionError, run, previous)
    result = run(current)
    for pos, (name, row) in enumerate(result["rows"].items()):
        for r, pair in enumerate(row["passes"]):
            order = ["compact", "repair"][::(-1 if (pos+r) % 2 else 1)]
            assert [p["method"] for p in pair] == order
            for p in pair:
                action = (p["method"], "compact", "fallback")[pos]
                assert p["actual"] == action and p["cache_miss"] == (pos != 1)
                times = p["seconds"]
                assert ("rejected" in times) == (action == "fallback")
                assert isclose(times["through"] + times["direct_check"], times["total"])
                assert isclose(sum(v for k, v in times.items() if k not in {"through", "total"}),
                               times["total"])
    for broken in ("blocks", "packet"):
        obj = json.loads(old.encoded(dict(number=0, rows=rows)))
        entry = obj["rows"]["first"]
        if broken == "blocks":
            entry["blocks"][0][0][0][0] += 1
        else:
            entry["check"]["packets"]["hashes"][4] = "wrong"
        old.FOLDER.payload = old.encoded(obj)
        fails(AssertionError, run, current)
    print("Original replay fails, corrected loop passes both orders and all 12 calls")
    print("Changing one saved loss or a packet hash independently causes rejection")
    f = functions(current, ["measure", "operation", "same"])
    for p, q in ((66, 0), (-60, -61)):
        raw, inputs = [np.full((64, 16), 2.**r, np.float32) for r in (p, q)]
        a = core.split(lib, raw, 7)
        b = core.split(lib, inputs, 127)
        for route in ("compact", "repair"):
            if p == 66:
                fails(core.Fallback, core.product, lib, a, b, route)
            else:
                out, e, _ = core.product(lib, a, b, route)
                dots = kernel.run(a.words, b.words, "dense")
                fails(core.Fallback, core.costs, lib, out, e, dots, a, b)
            y, e, _ = base.dy.exact_target(raw.astype(float), inputs.astype(float))
            costs = base.costs(y, e, kernel.run(a.words, b.words, "dense"), a.units, b.units)
            pin = base.five(costs, *raw.shape)["hashes"][0]
            cache = ({}, {})
            _, rec, table, target = f.operation(raw, inputs, lib, kernel, route, "bank", cache, pin)
            assert rec["actual"] == "fallback" and rec["seconds"]["rejected"] > 0
            assert all("bank" in side for side in cache)
            assert f.same(y, target) and table == costs
    print("Both routes recovered exact targets and tables after lift and cost fallback")


if __name__ == "__main__":
    channels()
    for m, a, b, admit in ((64, 6, 4, True), (64, 7, 4, False), (128, 6, 7, True)):
        exact(matrix(m, a), matrix(tails=b), admit)
    limits()
    long_dots()
    replay()
