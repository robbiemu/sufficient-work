"""Check acquisition receipts, byte limits and the two stored clock rotations."""
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from math import fsum, isclose
from statistics import median

from check import CAL, HASH_BYTES, PREFIX, read


PROJECTIONS = [
    ("q_proj", "qkv", 896, 896), ("k_proj", "qkv", 128, 896),
    ("v_proj", "qkv", 128, 896), ("o_proj", "o", 896, 896),
    ("gate_proj", "gate_up", 4864, 896), ("up_proj", "gate_up", 4864, 896),
    ("down_proj", "down", 896, 4864),
]
PHASES = ("activation", "weight", "original", "decision", "kernel", "losses", "packets")


def fixed_five(m, k):
    extra = 2 * (k - 1).bit_length()
    a = 1046 + (32 * m - 1).bit_length() + extra
    b = 517 + extra
    payload = (2 * a + 7) // 8 + (2 * (m // 64) * b + 7) // 8
    return 5 * (PREFIX.size + HASH_BYTES + payload)


def bank_sizes(layer, banks, activation_digests, widths):
    for name, group, m, k in PROJECTIONS:
        row = layer["rows"][name]
        pos = row["pos"]
        bank = f'b{layer["number"]:02}_{group}'
        assert row["bank"] == bank and row["shape"] == [m, k]
        assert row["census"]["activation"][1] == 64*k and row["census"]["weight"][1] == m*k
        for quantity, dim, price in (("x", 64, 8), ("w", m, 4)):
            block = row["check"][quantity]
            assert len(block["hashes"]) == len(block["counts"]) == 2
            for entry in block["counts"]:
                assert entry["gram_bits"] == price*k + 16 and 0 <= entry["zeros"] <= dim
        digests = tuple(row["check"]["x"]["hashes"])
        assert activation_digests.setdefault(bank, digests) == digests
        sizes = banks[bank]
        sizes["source"] = 64 * k * 2
        sizes["weight"] += m * (4*k + 16) // 8
        sizes["signal_bits"] += m * (4*k + 16) + 64 * (8*k + 16)
        sizes["fixed"] += fixed_five(m, k)
        sizes["actual"] += (CAL / "packets" / f"{pos:03}.q5").stat().st_size
        sizes["maps"] += 1
        width = row["check"]["arithmetic"]["digit_bits"]
        assert width == (53 - (k - 1).bit_length()) // 2
        assert k * ((1 << width) - 1)**2 < 1 << 53
        assert 2 * k * 7 * 127 < 1 << 31 and -266 <= row["check"]["unit"] <= -48
        widths[(m // 64, k, width)] += 1


def near(x, y):
    assert isclose(x, y, abs_tol=2e-10, rel_tol=1e-12), (x, y)


def pricing(rows, report, development):
    labels = ("dense", "activation", "weight") if development else ("dense", "guard")
    charges = defaultdict(list)
    smallest = {}
    wins = Counter()
    methods = Counter()
    observed = defaultdict(set)
    median_wins = Counter()
    common, blind = [], []
    for row in rows:
        pos = row["pos"]
        sol = read(CAL / "curves" / f"solve-{pos:03}.json.gz")
        common.append(sol["search_s"])
        blind.append(sol.get("blind_s", 0))
        for label, (n, total) in row["census"].items():
            assert 0 <= n <= total
            rate = Fraction(n, total)
            candidate = (rate, n, total, pos)
            smallest[label] = min(smallest.get(label, candidate), candidate)
        if development:
            times = row["bench"]["seconds"]
            for label in labels:
                assert len(times[label]) == 9 and min(times[label]) >= 0
                median_wins[label] += median(times[label]) < median(times["dense"])
                assert label == "dense" or median(times["dense"]) < median(times[label])
        paired = defaultdict(list)
        assert len(row["passes"]) == 2
        for rotation, trial in enumerate(row["passes"]):
            shift = pos % len(labels)
            order = labels[shift:] + labels[:shift]
            assert tuple(p["method"] for p in trial) == (order if rotation == 0 else order[::-1])
            for measurement in trial:
                label = measurement["method"]
                bank = row["bank"]
                visited = observed[(label, rotation)]
                assert measurement["cache_miss"] == (bank not in visited)
                visited.add(bank)
                fields = measurement["seconds"]
                assert set(fields) == set(PHASES) | {"through", "direct_check", "total"}
                assert min(fields.values()) >= 0
                near(fsum(fields[phase] for phase in PHASES), fields["through"])
                near(fields["through"] + fields["direct_check"], fields["total"])
                tests = {}
                selected = label
                if label == "guard":
                    selected = "dense"
                    for operand in ("activation", "weight"):
                        tests[operand] = row["census"][operand]
                        n, total = tests[operand]
                        if 400*n <= total:
                            selected = operand
                            break
                assert measurement["tests"] == tests and measurement["actual"] == selected
                methods[(label, selected)] += 1
                for category, value in fields.items():
                    charges[(label, rotation, category)].append(value)
                    paired[(label, category)].append(value)
                for category in ("census_s", "cross_check_s"):
                    charges[(label, rotation, category)].append(measurement[category])
        for label in labels:
            for category in ("through", "total", "kernel"):
                wins[(label, category)] += fsum(paired[(label, category)]) < fsum(paired[("dense", category)])
    group = "development" if development else "comparison"
    info = report[group]["time"]
    search = fsum(common)
    near(search, info["charges"]["search_s"])
    near(fsum(blind), info["charges"]["blind_s"])
    print(group, "maps", len(rows), "common search", format(search, ".9f"),
          "blind check", format(fsum(blind), ".9f"))
    print("Smallest changed-code counts", {k: (v[1], v[2], v[3]) for k, v in smallest.items()})
    print("Realized methods", dict(methods))
    for label in labels:
        data = info["methods"][label]
        assert observed[(label, 0)] == observed[(label, 1)]
        assert data["misses"] == 2 * len(observed[(label, 0)])
        for category in (*PHASES, "through", "direct_check", "total"):
            for rotation in (0, 1):
                near(fsum(charges[(label, rotation, category)]), data["charges"][category][rotation])
        for key, category in (("census", "census_s"), ("cross", "cross_check_s")):
            near(fsum(fsum(charges[(label, rotation, category)]) for rotation in (0, 1)), data[key])
        for category in ("through", "total", "kernel"):
            assert wins[(label, category)] == data["wins"][category]
        rotations = [fsum(charges[(label, i, "total")]) for i in (0, 1)]
        combined = fsum(rotations) + 2 * search
        near(combined, data["combined"])
        print(label, "checked construction", [round(x, 9) for x in rotations],
              "with search", format(combined, ".9f"))
        if development:
            assert median_wins[label] == data["median_wins"]
        else:
            print(label, "decision, through, direct check, census, cross-check",
                  [round(fsum(charges[(label, 0, k)] + charges[(label, 1, k)]), 9)
                   for k in ("decision", "through", "direct_check", "census_s", "cross_check_s")])
    if development:
        print("Development median wins over dense", dict(median_wins))


def main():
    assert __debug__
    report = read(CAL / "report.json")
    capture = read(CAL / "qwen-capture.json")
    pin = read(CAL.parent / "plans/qwen-pins.json")
    assert pin["validation"] == capture["banks"]
    assert [task["rows"] for task in capture["inputs"]] == [32, 32] and capture["threads"] == 1
    prior = CAL.parents[1] / "tc-overnight"
    source_dirs = [CAL.parent / "plans", CAL.parent / "worker", prior / "t", prior / "shared"]
    for name, expected_hash in capture["scripts"].items():
        source, = [d / name for d in source_dirs if (d / name).is_file()]
        assert sha256(source.read_bytes()).hexdigest() == expected_hash
    assert read(CAL / "clip-choice.json")["thresholds"] == [["activation", 1, 400], ["weight", 1, 400]]
    banks = defaultdict(Counter)
    widths, digests = Counter(), {}
    layers = [0, 12, *(i for i in range(24) if i not in (0, 12))]
    batches = [[], []]
    setup, reads = [set(), set()], [[], []]
    for slot, index in enumerate(layers):
        layer = read(CAL / "clipping" / f"layer-{index:02}.json.gz")
        assert layer["number"] == index
        assert set(layer["rows"]) == {name for name, *_ in PROJECTIONS}
        assert layer["code"]["inputs"] == capture["digest"]
        assert ((index in (0, 12) and layer["plan"] is None)
                or layer["plan"] == [["activation", 1, 400], ["weight", 1, 400]])
        group = int(slot >= 2)
        expected = range(slot*7, slot*7 + 7)
        rows = [layer["rows"][name] for name, *_ in PROJECTIONS]
        assert [r["pos"] for r in rows] == list(expected)
        setup[group].add(layer["setup"])
        reads[group].append(layer["read"])
        batches[group].extend(rows)
        bank_sizes(layer, banks, digests, widths)
    assert set(banks) == set(pin["validation"])
    total = Counter()
    for name, sizes in banks.items():
        stored = report["all"]["banks"][name]
        assert all(sizes[k] == stored[k] for k in stored)
        assert sizes["actual"] <= sizes["fixed"] < sizes["source"]
        total.update(sizes)
    print("Banks", len(banks), "bytes and signal bits", dict(total))
    print("Group count, inner width and digit size", dict(sorted(widths.items())))
    for key in ("fixed", "actual"):
        fraction, name = max((Fraction(v[key], v["source"]), k) for k, v in banks.items())
        print("Largest bank fraction", key, name, str(fraction), f"{float(fraction):.6f}")
    for group, (rows, setup_values, input_reads) in enumerate(zip(batches, setup, reads, strict=True)):
        assert len(setup_values) == 1
        print("One phase setup and layer reads", round(next(iter(setup_values)), 9), round(fsum(input_reads), 9))
        pricing(rows, report, development=(group == 0))
    build = read(CAL / "kernel-build.json")
    assert sha256((CAL / "tiles.cpp").read_bytes()).hexdigest() == build["source"]
    print("Capture including forward, verification and model load", round(capture["all_s"], 9))
    print("Kernel build and self-check", round(build["time"], 9))


if __name__ == "__main__":
    main()
