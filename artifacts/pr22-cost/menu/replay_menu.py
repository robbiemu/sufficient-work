"""Numerical replay and cost accounting for one complete relative sweep.

The stored oracle table defines the exact target. The independently checked
curve and the output byte stream are reconstructed for all eleven methods.
This module does not read checkpoints or call the timed product code.
"""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path
from types import SimpleNamespace
import sys

from menu_rules import DEN, DIRECT, EXTRA, OPTIONS, SCREENS, Menu
from inputs import capture, read
from ledger import Ledger
from replay import MODELS, layout, masks, path, read_ref, source_files
from transcript import Dimensions, pin, row_values

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/"wide"))
from replay_width import scan

ROUNDS = range(4)
ELIGIBLE = DIRECT + SCREENS


def reference(gold):
    # The complete curve was verified independently. Work directly with
    # cross-multiplied inequalities and the (first loss, unsigned mask) key.
    curve = gold["curve"]
    a = gold["floor"]
    b = min((price, m, cost) for cost, price, m in curve)[2]
    assert (a, b) == (curve[0][0], curve[-1][0])
    positions = [(DEN-j)*a + j*b for j in range(DEN+1)]
    choices = [min((p, m) for c, p, m in curve if DEN*c <= v)[1] for v in positions]
    return choices, sum(a < v//DEN < b for v in positions)


class Logged(Menu):
    def __init__(self, record, saved, gold, m, k, big):
        self.record, self.saved, self.truth = record, saved, gold["table"]
        self.counts, self.used = Counter(), set()
        engine = SimpleNamespace(weights=lambda x: x, inputs=lambda x: x)
        dims = Dimensions(64, k)
        cache = {} if record["cache_miss"] else {"x": dims}
        super().__init__(record["method"], engine, Dimensions(m, k), dims, cache,
                         "x", lambda: None, big)

    def products(self, mode="exact", side="both", mask=None):
        i = len(self.calls)
        call, code = self.record["calls"][i], self.record["cells"][i]
        assert mask is None
        assert (call["mode"], call["side"], call["mask"], call["request"]) == (mode, side, None, 1)
        pieces = call["pieces"]
        assert len(pieces) == len(self.w) and call["ns"] >= sum(z["ns"]["total"] for z in pieces)
        for ix, piece in enumerate(pieces):
            assert (piece["mode"], piece["side"], piece["choices"]) == (mode, side, 2)
            assert piece["n"] == (64 if side == "both" else 32)
            assert piece["fallback"] == (piece["route"] == "dyadic")
            if mode == "exact":
                assert piece["route"] in ("repair", "compact", "dyadic")
                assert self.variant != "compact" or piece["route"] != "repair"
            else:
                assert piece["route"] == "fp64"
            scan(piece, self.k, ix == 0, self.counts)
            stages = piece["ns"]
            assert all(t >= 0 for t in stages.values())
            assert stages["total"] >= sum(v for k, v in stages.items() if k != "total")
            self.counts[piece["route"]] += 1
            self.counts["arbitrary_ns"] += stages["fallback"]
            self.counts["pieces"] += stages["total"]
        exact = row_values(self.truth, side, None)
        if mode == "exact":
            cells = exact
        else:
            cells = self.saved[code["pin"]]
            self.used.add(code["pin"])
        assert code["pin"] == pin(cells)
        count = 0
        for row, x in zip(exact, cells, strict=True):
            for option, y in zip(row, x, strict=True):
                for (a, _), (c, e) in zip(option, y, strict=True):
                    assert type(c) is type(e) is int and min(c, e) >= 0
                    if mode == "float":
                        assert e == 0
                    else:
                        assert abs(a-c) <= e
                    count += 1
        assert count == code["compared"]
        self.counts["cells"] += count
        self.counts["products"] += call["ns"]
        self.calls.append(call)
        return cells


def replay(record, values, gold, m, k, big, truth):
    assert "terminal" not in record
    svc = Logged(record, values, gold, m, k, big)
    got = svc.initial()
    g = m // 64
    # Rebuild framing independently. Byte 1 denotes a feasible mask only.
    result = b"".join(b"\x01" + a.to_bytes((g+7)//8, "little") for a in got)
    assert result == svc.encode(got)
    assert record["digest"] == sha256(result).hexdigest()
    assert record["wire_bytes"] == len(result)
    assert record["answers"] == got and len(got) == DEN+1
    wrong = [j for j, (a, b) in enumerate(zip(truth, got, strict=True)) if a != b]
    assert wrong == record["wrong"] and (svc.variant == "float" or not wrong)
    assert record["route"] == svc.route and record["work"] == svc.stats
    assert len(svc.calls) == len(record["calls"]) == record["ordinary"] == len(record["cells"])
    assert svc.stats.get("pairs", 0) <= 50_000_000
    assert svc.stats.get("terms", 0) <= 50_000_000
    stats_limits = ("pairs", "terms", "relative_terms", "visits", "extensions")
    svc.counts.update({k: svc.stats.get(k, 0) for k in stats_limits})
    assert record["expanded"] == svc.meter["expanded"] <= 50_000_000
    assert record["packed_bytes"] == len(svc.frame or b"")
    if svc.frame is not None:
        assert sha256(svc.frame).hexdigest() == gold["packet"]
    stats = svc.counts
    ns = record["elapsed_ns"]
    assert 0 <= record["poll_ns"] <= ns and ns >= record["emit_ns"] + stats["products"]
    assert min(record["emit_ns"], record["release_ns"], record["audit_ns"]) >= 0
    raw = ns + record["release_ns"]
    stats.update(raw=raw, free=raw-record["poll_ns"]-record["emit_ns"],
                 core=stats["pieces"], release=record["release_ns"],
                 audit=record["audit_ns"], wire=len(result), wrong=len(wrong),
                 expanded=record["expanded"], maps=1)
    stats["route_" + svc.route] += 1
    if svc.route in {"second_only", "order", "endpoints", "bounds", "disagree", "plan"}:
        stats["refine"] += 1
    assert 0 <= stats["core"] <= stats["free"] <= raw
    return svc.used, stats


def block():
    return {k: [Counter() for _ in ROUNDS] for k in OPTIONS}


def input_bytes(trace, k):
    # Engine._Source.nbytes excludes raw. A half-bank preparation allocates
    # the same full activation arrays as a whole-bank preparation.
    exact, bounded = trace
    assert exact or bounded
    size = 64*(k+16)
    if exact:
        size += 64*(16*k+12)
    if bounded:
        size += 64*8*k
    return size


class Study:
    def __init__(self, root, plan, model):
        self.model = model
        self.arms = block()
        self.common = Counter()
        self.layers = {}
        self.families = defaultdict(block)
        self.starts = {}
        self.falls = []
        self.capture = capture(root, model, "refresh")[1]
        self.source = read(path(root, "trial", model, 1, "refresh"))[0]["source"]
        source_files(self.source, read(root/"build.json")[1])
        self.extra = {}
        for name in EXTRA:
            if plan is not None:
                src = plan/name
            elif name == "menu-plan.md":
                src = HERE/"plan.md"
            elif name == "box.py":
                src = HERE.parent/"rectangle"/name
            elif name == "routes.json":
                src = HERE.parent/name
            elif name in ("wide_trial.py", "wide_rules.py", "norm_split.py"):
                src = HERE.parent/"wide"/name
            else:
                src = HERE/name
            self.extra[name] = sha256(src.read_bytes()).hexdigest()

    def layer(self, root, line):
        i, pos0, groups = line
        model, summary = self.model, self.common
        self.layers[i] = totals = block()
        z = read(path(root, "menu", model, i, "refresh"))[0]
        gold, stamp = read_ref(root, model, "refresh", i, self.capture)
        assert "terminal" not in z and set(z["rows"]) == set(groups)
        assert (z["model"], z["cohort"], z["layer"], z["oracle"]) == (model, "refresh", i, stamp)
        assert z["source"] == self.source and z["extra"] == self.extra
        assert z["capture"] == self.capture
        assert self.starts.setdefault(z["started_unix_ns"], z["startup_ns"]) == z["startup_ns"] > 0
        assert z["elapsed_ns"] >= z["journal_write_ns"] + z["journal_read_ns"] >= 0
        assert 0 <= z["resumed"] <= 4*len(OPTIONS)*len(groups)
        for k in ("input_ns", "raw_release_ns", "common_poll_ns", "audit_setup_ns", "resumed",
                  "journal_write_ns", "journal_read_ns", "elapsed_ns"):
            assert z[k] >= 0
            summary[k] += z[k]
        summary["peak_kib"] = max(summary["peak_kib"], z["peak_kib"])
        seen, sizes = set(), defaultdict(dict)
        for pos, (name, (_, bank, m, k)) in enumerate(groups.items(), pos0):
            item, ref = z["rows"][name], gold["maps"][name]
            masks(ref, model, "refresh", pos, m, k)
            assert item["pos"] == pos and len(item["passes"]) == 4
            for tag in ("source", "converted", "bytes", "dtype"):
                assert ref["load"][tag] == item["load"][tag]
            truth, strict = reference(ref)
            summary.update(read_w=item["load"]["ns"], maps=1, knots=len(ref["curve"]),
                           varying=int(truth[0] != truth[-1]), labels=len(set(truth)),
                           interior=strict, positions=len(truth),
                           distinct=sum(m not in (truth[0], truth[-1]) for m in truth))
            used = set()
            for r, order in enumerate(item["passes"]):
                # Reconstruct the recorded order without calling schedule.
                offset = (pos + (5 if r >= 2 else 0)) % 11
                keys = OPTIONS[offset:] + OPTIONS[:offset]
                assert tuple(a["method"] for a in order) == (keys if r in (0, 2) else keys[::-1])
                for job in order:
                    key = job["method"]
                    assert job["cache_miss"] == (bank not in seen)
                    pins, stats = replay(job, item["bounded"], ref, m, k, model == "qwen7", truth)
                    used |= pins
                    flags = sizes[key, r].setdefault(bank, [False, False])
                    for call in job["calls"]:
                        flags[call["mode"] != "exact"] = True
                    for dest in (self.arms, totals, self.families[name]):
                        dest[key][r].update(stats)
                    summary["peak_w"] = max(summary["peak_w"], job["peak_w"])
                    if stats["refine"] and key == "intervals":
                        self.falls.append((r, i, name, job["route"]))
            assert used == set(item["bounded"])
            seen.add(bank)
        assert len(seen) == 4 and len(z["x_release_ns"]) == len(z["x_bytes"]) == 4
        widths = {bank: k for _, bank, _, k in groups.values()}
        for r, times in enumerate(z["x_release_ns"]):
            assert set(times) == set(z["x_bytes"][r]) == set(OPTIONS)
            for key in OPTIONS:
                actual = sum(input_bytes(trace, widths[tag]) for tag, trace in sizes[key, r].items())
                assert actual == z["x_bytes"][r][key] and times[key] >= 0
                summary["peak_x"] = max(summary["peak_x"], actual)
                for dest in (self.arms, totals):
                    s = dest[key][r]
                    s.update(raw=times[key], free=times[key], release=times[key])

    def finish(self, ledger):
        c = self.common
        c["starts"] = sum(self.starts.values())
        c["warm"] = c["read_w"] + c["input_ns"] + c["raw_release_ns"]
        c["shared"] = c["warm"] + c["starts"] + c["common_poll_ns"]
        c["capture"] = ledger.get(self.model, "capture", "refresh")
        c["cold"] = c["shared"] + c["capture"]
        c["wrapper"] = ledger.get(self.model, "menu")
        c["stopped"] = ledger.get(self.model, "menu", stopped=True)
        assert c["capture"] > 0 and c["wrapper"] > 0
        for key in OPTIONS:
            for r, s in enumerate(self.arms[key]):
                assert s["maps"] == c["maps"] and s["raw"] >= s["free"] >= s["core"] > 0
                c["sum"] += s["raw"]
                c["audit"] += s["audit"]
                c["cells"] += s["cells"]
                c["float" if key == "float" else "certified"] += c["positions"]
            assert len({v["wire"] for v in self.arms[key]}) == 1
        c["other"] = c["wrapper"] - c["shared"] - c["sum"] - c["audit"]
        assert c["other"] >= c["journal_read_ns"] + c["journal_write_ns"] + c["audit_setup_ns"]
        assert len({tuple(x[1:] for x in self.falls if x[0] == r) for r in ROUNDS}) == 1
        assert c["maps"] == {"pythia":40, "qwen":154, "qwen7":182}[self.model]
        assert c["positions"] == 65*c["maps"] and c["certified"] == 40*c["positions"]


def validate(root, plan=None, logfile=HERE.parent/"worker.json", *, fresh_stop_utc=None):
    reviews, expected = {}, set()
    ledger = Ledger(logfile, fresh_stop_utc=fresh_stop_utc)
    for model in MODELS:
        reviews[model] = result = Study(root, plan, model)
        for row in layout(model, "hold"):
            result.layer(root, row)
            expected.add((model, "refresh", "hold", row[0]))
        result.finish(ledger)
    ledger.completions(root, expected, "menu")
    return reviews


def parser():
    p = ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path, default=HERE.parent/"receipts")
    p.add_argument("--plan", type=Path)
    p.add_argument("--logfile", type=Path, default=HERE.parent/"worker.json")
    p.add_argument("--fresh-stop-utc", type=int,
                   help="authorized Unix stop for a separate future run, in seconds")
    return p


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    args = parser().parse_args()
    for name, job in validate(args.root, args.plan, args.logfile, fresh_stop_utc=args.fresh_stop_utc).items():
        print(name, dict(job.common))
        print("refined in order zero", [row[1:] for row in job.falls if row[0] == 0])
