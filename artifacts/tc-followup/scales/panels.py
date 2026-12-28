"""Exact decisions for retained binary64 summaries. Standard library only."""
from fractions import Fraction
import gzip
from hashlib import sha256
import json
from math import copysign, isclose, sqrt
from pathlib import Path

X = Path(__file__).resolve().parents[1]
SEL = X / "selection"
IDS = range(64)
TAGS = {"single": 1, "average": 4}
FRESH = ("bool", "math", "extract", "same")
TRANSFER = tuple(k+str(i) for i in (1, 2, 3) for k in ("common", "quartz", "wiki", "program"))
TASKS = tuple(model+"-"+key for model in ("70", "160") for key in FRESH+TRANSFER)
REPORT = SEL / "results/depth-report.json.gz"


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def load(path):
    data = path.read_bytes()
    return json.loads(gzip.decompress(data) if path.suffix == ".gz" else data)


def paths(task):
    _, key = task.split("-")
    reference = (SEL / "fresh" / (task+"-reference-reference.json.gz") if key in FRESH
                 else SEL / "transfer" / (task+".json.gz"))
    return SEL / "depth" / (task+".json.gz"), reference


def fixed(value):
    num, den = value.as_integer_ratio()
    assert (1 << 192) % den == 0
    return num * ((1 << 192) // den)


def unpack(row):
    a = [[0]*68 for _ in range(68)]
    assert len(row) == 68*69//2
    k = 0
    for i in range(68):
        for j in range(i, 68):
            a[i][j] = a[j][i] = fixed(row[k])
            k += 1
    return a


def combine(parts):
    # list of (integer weight, matrix)
    return [[sum(w*g[i][j] for w, g in parts) for j in range(68)] for i in range(68)]


class Panel:
    def __init__(self, task, report):
        model, key = task.split("-")
        source, reference = paths(task)
        depth, ref = load(source), load(reference)
        family = "fresh" if key in FRESH else "transfer"
        rec = report[model][family]["rows"][key]
        assert rec["source"] == digest(source) and rec["reference"] == depth["reference"] == digest(reference)
        assert depth["tag"] == model and depth["task"] == key and depth["fresh"] == (family == "fresh")
        assert ref["model"] == model and ref["key"] == key and ref["ids"] == list(range(68))
        assert depth["names"] == ["key", "control", "query"] and ref["groups"][0] == "head"
        assert len(depth["grams"]) == {"70": 6, "160": 12}[model]
        assert len(ref["grams"]) == 3+2*len(depth["grams"])
        self.task = task
        self.draw = load(X/"plans"/(family+"-draws.json"))
        self.rec = rec["queries"]
        self.layers = [(unpack(k), unpack(q)) for k, _, q in depth["grams"]]
        self.full = combine([(1, unpack(m)) for m in ref["grams"]])
        self.head = unpack(ref["grams"][0])
        self.key, self.query = (combine([(1, z) for z in group]) for group in zip(*self.layers))
        self.base = combine([(1, self.full), (-1, self.key), (-1, self.query)])
        self.components = (self.key, self.base, self.query)

    def check(self):
        key = self.task.split("-")[1]
        scaled = combine([(1, self.key), (256, self.base), (65536, self.query)])
        for tag, n in TAGS.items():
            priorities = self.draw[key][tag] if key in FRESH else self.draw[key+"-"+tag]["kendall"]
            assert sorted(priorities) == list(IDS)
            sample = set(priorities[:32])
            a = order(self.head, n)
            ref = order(self.full, n)
            for name, g in (("head", self.full), ("scale", scaled)):
                b = order(g, n)
                check = self.rec[tag]["test"][name]
                assert check["first"] == a[:16] and check["reference"] == b[:16]
                assert check["ties"] == check["target_ties"] == 0
                assert check["sub"] == discord([i for i in a if i in sample], [i for i in b if i in sample])
                assert check["unfit"] == (check["m"] > 504)
                for u, v, mat, values in [(a, b, g, check)] + (
                        [(b, ref, self.full, check["intact"])] if name == "scale" else []):
                    m, hits, c, raw = compare(u, v, mat)
                    assert (m, hits, hits == 16) == (values["m"], values["overlap"], values["perfect"])
                    for x, field in [(c, "cos"), (raw, "raw"), (1-m/1008, "tau")]:
                        assert isclose(x, values[field], abs_tol=2e-12, rel_tol=2e-12)
                        assert (x >= .8) == (values[field] >= .8)


def query(g, n):
    return sum(sum(row[64:64+n]) for row in g[64:64+n])


def scores(g, n):
    return [(sum(g[i][64:64+n]), g[i][i]) for i in IDS]


def order(g, n):
    points = scores(g, n)
    assert query(g, n) > 0 and all(k > 0 for d, k in points)
    values = [Fraction(d*abs(d), k) for d, k in points]
    assert len(set(values)) == 64
    return sorted(IDS, key=lambda i: (-values[i], i))


def discord(a, b):
    assert set(a) == set(b)
    rank = {i: k for k, i in enumerate(a)}
    seen = count = 0
    for i in b:
        r = rank[i]
        count += (seen >> r).bit_count()
        seen |= 1 << r
    return count


def forms(g, a, b, centered=True):
    a, b = a[:16], b[:16]
    def project(row, z):
        total = sum(row[i] for i in z)
        return 4*total-sum(row[:64]) if centered else total
    x = [project(row, a) for row in g[:64]]
    y = [project(row, b) for row in g[:64]]
    return project(x, a), project(y, b), project(x, b)


def cosine(x, y, z):
    assert x > 0 and y > 0 and z*z <= x*y
    c = copysign(sqrt(z*z/(x*y)), z)
    assert (c >= .8) == (z >= 0 and 25*z*z >= 16*x*y)
    return c


def compare(a, b, g):
    return (discord(a, b), len(set(a[:16]) & set(b[:16])),
            cosine(*forms(g, a, b)), cosine(*forms(g, a, b, False)))


def verify():
    assert __debug__
    report = load(REPORT)
    for task in TASKS:
        Panel(task, report).check()
    print(f"{len(TASKS)} paired panels x {len(TAGS)} queries x 2 scales verified. No score ties.")


if __name__ == "__main__":
    verify()
