"""Small independent checks for the scope of the local PR 22 handoff."""

import csv
import gzip
import json
import re
from fractions import Fraction
from itertools import combinations
from math import factorial
from pathlib import Path


SWEEP = Path(__file__).resolve().parents[2]
REPO = SWEEP.parent.parent


def read_json(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as stream:
        return json.load(stream)


def exchange():
    # At unit scale the five parameter gradients share a positive scalar.
    # In units of 1/1024, the query is (1024, 0, 512, 0, 0).
    y = [*range(1, 15), -105, 256, 512]
    for j in range(1, 24):
        y.extend((-(768 + j + 23), 768 + j))
    y.append(1024 + 529)
    head = sorted(range(64), key=lambda i: abs(y[i]))
    assert len(set(map(abs, y))) == 64
    norms = []
    for sign in (1, -1):
        rows = []
        for i, value in enumerate(y):
            v, z = (0, 128) if i == 15 else (64, 0)
            rows.append((1024, value, v + sign * z, z, z))
        squared_norms = [sum(a * a for a in row) for row in rows]
        norms.append(squared_norms)
        dots = [1024 * row[0] + 512 * row[2] for row in rows]
        assert min(dots) > 0
        keys = [Fraction(dot * dot, norm) for dot, norm in zip(dots, squared_norms)]
        assert len(set(keys)) == 64
        full = sorted(range(64), key=keys.__getitem__, reverse=True)
        discord = sum(keys[i] < keys[j] for i, j in combinations(head, 2))
        assert discord == (0 if sign == 1 else 1)
        centered = []
        for order in (head, full):
            ids = set(order[:16])
            centered.append(tuple(sum((3 if i in ids else -1) * row[k]
                                      for i, row in enumerate(rows)) for k in range(5)))
        head_update, full_update = centered
        assert any(full_update)
        multiple = 1 if sign == 1 else -3
        assert all(x == multiple * z for x, z in zip(head_update, full_update))
        common = len(set(head[:16]) & set(full[:16]))
        print(f"Exchange sign {sign:+d}, inversions {discord}, shared winners {common}, "
              f"centered updates differ by factor {multiple}")
    assert norms[0] == norms[1]


def saved_orders():
    with (SWEEP / "query-orientations/prices.csv").open() as stream:
        rows = [row for row in csv.DictReader(stream) if row["query"] == "1"]
    head = [r for r in rows if r["method"] == "head"]
    suffix = [r for r in rows if r["method"] == "suffix"]
    paired = [r for r in head if r["group"] == "paired"]
    lines = [r for r in rows if r["method"] == "key"]

    def good_ranks(group):
        return sum(int(r["disc"]) <= 504 for r in group)

    assert (len(head), good_ranks(head), len(suffix), good_ranks(suffix)) == (104, 4, 104, 104)
    assert (len(paired), good_ranks(paired), len(lines), good_ranks(lines)) == (32, 3, 32, 32)
    assert sum(float(r["cosine"]) >= 0.8 for r in lines) == 29
    print("Archived first queries, good rankings 4/104 readout and 104/104 suffix")
    print("Paired first queries, 3/32 readout and 32/32 with key lines, 29/32 centered")


def pilot():
    counts = []
    for size in (70, 160):
        results = read_json(SWEEP / f"selection/results/fresh-{size}.json")
        rows = results["rows"]["single"]
        times = []
        rotation_counts = []
        for rotation in ("first", "second"):
            direct_time = policy_time = 0
            good = approved = full_count = partial_count = 0
            for panel, row in sorted(rows.items()):
                prefix = SWEEP / "selection/fresh" / f"{size}-{panel}-{rotation}"
                direct = read_json(Path(f"{prefix}-full.json.gz"))
                policy = read_json(Path(f"{prefix}-policy.json.gz"))
                full_keys, proxy_keys = policy["full"], policy["proxy"]
                assert all(v == direct["full"][k] for k, v in full_keys.items())
                assert len(direct["full"]) == 64
                sample = [str(i) for i in policy["sample"]]
                assert len(set(sample)) == 32
                # Descending score and ascending ID give each numerical key.
                head_rank = lambda k: (-proxy_keys[k], int(k))
                full_rank = lambda k: (-full_keys[k], int(k))
                inversions = sum(full_rank(a) > full_rank(b)
                                 for a, b in combinations(sorted(sample, key=head_rank), 2))
                assert policy["discord"] == inversions
                chosen = row["methods"]["chosen"]
                assert policy["pilot"] == chosen["pilot"] == (inversions <= 48)
                if policy["pilot"]:
                    assert sorted(map(int, proxy_keys), key=lambda i: head_rank(str(i))) == policy["order"]
                    assert chosen["target"]["m"] <= 504
                else:
                    assert policy["order"] == direct["order"]
                good += chosen["target"]["m"] <= 504
                approved += policy["pilot"]
                full_count += len(full_keys)
                partial_count += len(proxy_keys.keys() - full_keys.keys())
                direct_time += direct["cost"]
                policy_time += policy["cost"]
            rotation_counts.append((good, approved, full_count, partial_count))
            times.append((direct_time, policy_time))
        assert rotation_counts[0] == rotation_counts[1]
        counts.append(rotation_counts[0])
        saved = [100 * (1 - p / d) for d, p in times]
        direct_total, policy_total = map(sum, zip(*times))
        percent = 100 * (1 - policy_total / direct_total)
        print(f"Fresh {size}M savings by rotation {saved[0]:.2f}% and {saved[1]:.2f}%, "
              f"pooled {percent:.2f}%")
    total = tuple(map(sum, zip(*counts)))
    assert total == (8, 7, 288, 224)
    print("Per pass across eight first queries, 8 good, 7 approvals, "
          "288 full and 224 partial candidates, 512 direct")


def calibration():
    groups = 76
    # Ceiling of log2 of an integer n equals the bit length of n-1.
    lower = 2 * (1038 + 488 * groups) + (factorial(groups) - 1).bit_length()
    width_log = (896 - 1).bit_length()
    upper = 2 * (1046 + (32 * 4864 - 1).bit_length() + 2 * width_log
                 + groups * (517 + 2 * width_log))
    assert (lower, upper) == (76622, 83792)
    with (SWEEP / "cell-access/fixed.csv").open() as stream:
        rows = list(csv.DictReader(stream))
    sums = tuple(sum(int(r[k]) for r in rows) for k in ("minimum", "paid", "full", "knots"))
    assert len(rows) == 168 and sums == (71135, 71555, 76032, 540)
    print(f"BF16 extreme family lower {lower}, full-domain payload {upper}")
    print(f"Trained cell minimum, online purchases, available cells and knots {sums}")


def fusion():
    receipts = SWEEP / "frontier/receipts"
    row_files = sorted(receipts.glob("row-*.json"))
    assert len(row_files) == 7
    new_points = sum(read_json(p)["result"]["points"] for p in row_files)
    separate, fused = (read_json(receipts / f"{name}.json")["result"]["points"]
                       for name in ("separate", "fused"))
    minimum = Fraction(read_json(receipts / "penalty.json")["result"]["minimum"]["delta"])
    assert (new_points, separate, fused) == (784791, 29974, 29650)
    assert minimum > 0
    print(f"Seven row receipts {new_points}, separate {separate}, fused {fused}, "
          f"minimum fusion penalty {float(minimum):.6f}")


def outer_map_boundary():
    identity = ((1, 0), (0, 1))
    source = ((1, Fraction(3, 5)), (0, Fraction(4, 5)))
    outer = ((1, Fraction(-3, 4)), (0, Fraction(5, 4)))
    product = tuple(tuple(sum(a * b for a, b in zip(row, col)) for col in zip(*source))
                    for row in outer)
    assert product == identity
    a, b = source[0][1], source[1][1]
    assert a * a + b * b == 1 and a * b == Fraction(12, 25)
    print("Unit columns give a Gram commutator entry of 12/25. "
          "An invertible outer shear sends the columns to the identity.")


def status():
    questions = ("b5b93d2d-6e5b-4679-92be-417d295592cf",
                 "6a4393e6-ff85-476e-85d5-4e6aa305c9b8",
                 "c6996cc8-c36b-422c-881b-dab42beecb1e",
                 "8d2dccc7-231e-44d5-8065-3aa7d1186a84")
    decisions = read_json(REPO / "catalog/investigation.json")["decisions"]
    assert all(q not in decisions for q in questions)
    page = (SWEEP / "README.md").read_text()
    links = set(re.findall(r"\]\(([^)\s]+)\)", page))
    delegated = {"checks/README.md", "reviews/fixed-menu/review.md", "address-bit/README.md"}
    assert delegated <= links
    local = {p for p in links if "://" not in p} - delegated
    assert all((SWEEP / p.split("#")[0]).is_file() for p in local)
    print(f"Checked {len(local)} distinct local destinations, "
          "three destinations have separate owners, zero adopted decisions for the four nodes")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for this verification")
    exchange()
    saved_orders()
    pilot()
    calibration()
    fusion()
    outer_map_boundary()
    status()
