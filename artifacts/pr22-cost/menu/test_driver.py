"""Portable menu comparison and recovery checks using the original small fixtures."""
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch
import sys

HERE = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(HERE), str(HERE/"wide")]
import numpy as np
from test_study import Tiny, pin
from test_width import Inputs, _table
from test_menu import brute
from replay_menu import replay
import menu_trial as trial
from menu_rules import OPTIONS, DEN, Menu, schedule, d


def check(lib):
    data = Inputs()
    # Match the real down-projection width checked by the cut replay.
    data.layout = dict(data.layout, down=("b", "down", 64, 18944))
    for matrices in (data.x, data.w):
        matrices["down"] = np.pad(matrices["down"], ((0, 0), (0, 18944-8208)))
    ref = dict(maps={})
    for name, (_, group, m, k) in data.layout.items():
        cells = _table(data.w[name][:,:16].copy(), data.x[group][:,:16].copy())
        curve = d.checked(d.exact_curve(cells), cells)
        _, packet = d.transmit(cells, m, k)
        ref["maps"][name] = dict(table=cells, curve=curve, floor=curve[0][0],
                                load={}, cap=None, packet=sha256(packet).hexdigest())
    engines = [trial.CheckedEngine(lib, None, route) for route in ("repair", "compact")]

    def simulate():
        log = trial.Journal(root, {"test": 22})
        return trial.evaluate(data, 1, engines, ref, log)

    with TemporaryDirectory() as root, patch.object(trial, "Guard", Tiny):
        called = 0
        initial = Menu.initial

        def interrupt(self):
            nonlocal called
            if called == 51:
                raise InterruptedError
            called += 1
            return initial(self)

        with patch.object(Menu, "initial", interrupt):
            try:
                simulate()
            except InterruptedError:
                assert called == 51
            else:
                raise AssertionError("missed interruption")
        a, b = simulate(), simulate()
        assert a["resumed"] == 51 and b["resumed"] == 4*len(OPTIONS)*len(data.layout)
        assert pin(a["rows"]) == pin(b["rows"]) and a["x_bytes"] == b["x_bytes"]
        assert all(engine.lib.events is None for engine in engines)
    total = 0
    for name, row in a["rows"].items():
        truth = brute(ref["maps"][name]["table"])
        for r, seq in enumerate(row["passes"]):
            assert tuple(item["method"] for item in seq) == schedule(row["pos"], r)
            for item in seq:
                total += 1
                used, counts = replay(item, row["bounded"], ref["maps"][name],
                                      *data.w[name].shape, True, truth)
                assert used <= row["bounded"].keys() and counts["maps"] == 1
                assert item["cache_miss"] == (name != "v")
                assert item["elapsed_ns"] >= item["emit_ns"] > 0 and item["release_ns"] >= 0
                assert len(item["answers"]) == DEN+1
                if item["method"] != "float":
                    assert item["answers"] == truth
                if name == "down" and item["method"] == "compact":
                    assert item["calls"][0]["pieces"][0]["recuts"][0]["success"]
    sample = a["rows"]["q"]
    ref_q = ref["maps"]["q"]
    base = sample["passes"][0][0]
    for key, value in (("digest", "corrupt"), ("elapsed_ns", 0), ("route", "incorrect"),
                       ("answers", []), ("expanded", -1), ("terminal", "answers")):
        try:
            replay({**base, key: value}, sample["bounded"], ref_q, *data.w["q"].shape,
                   True, brute(ref_q["table"]))
        except AssertionError:
            continue
        raise AssertionError("accepted damaged receipt: " + key)
    # A slow poll outside the products can exceed the sum of product calls.
    # Keep only actual inner pieces for the direct-only sensitivity.
    extra = 4*base["elapsed_ns"]
    shifted = dict(base, poll_ns=base["poll_ns"]+extra, elapsed_ns=base["elapsed_ns"]+extra)
    args = sample["bounded"], ref_q, *data.w["q"].shape, True, brute(ref_q["table"])
    _, a0 = replay(base, *args)
    _, a1 = replay(shifted, *args)
    assert a0["core"] == a1["core"] and a0["free"] == a1["free"]
    for failure in ("limit", "answers", "empty", "construction", "constructor", "cells", "packet"):
        with TemporaryDirectory() as root, patch.object(trial, "Guard", Tiny):
            if failure == "limit":
                target = patch.object(d, "WORK", 0)
            elif failure == "answers":
                target = patch.object(trial, "audit_answers", lambda *_: ([0]*(DEN+1), [0]))
            elif failure == "empty":
                target = patch.object(Menu, "encode", return_value=b"")
            elif failure == "constructor":
                def failed(*args, **kwargs):
                    raise AssertionError("initialization")
                target = patch.object(Menu, "__init__", failed)
            elif failure == "construction":
                target = patch.object(Menu, "initial", side_effect=AssertionError)
            elif failure == "cells":
                target = patch.object(trial, "check_cells", side_effect=AssertionError)
            else:
                target = patch.dict(ref["maps"]["q"], packet="invalid")
            with target:
                first = simulate()
            expected = {"empty": "answers", "constructor": "construction"}.get(failure, failure)
            rec = list(first["rows"].values())[-1]["passes"][-1][-1]
            assert rec["release_ns"] >= 0 and rec["expanded"] >= 0
            assert first["terminal"] == expected, (first.get("terminal"), expected)
            assert pin(first["rows"]) == pin(simulate()["rows"])
    print(total, "menu visits, restart, release and terminal cases passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check(sys.argv[1])
