"""Serial Lean build, kernel replay, theorem dependencies and exact fixtures."""
from fractions import Fraction as F
import os
from pathlib import Path
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parent
PARTS = ("Challenge", "Source", "Loss", "Rows", "Coordinates", "LeastSquares",
         "Prices", "Lower", "Probability", "Kernel", "Endpoints", "Approach", "Proof")


def build():
    with tempfile.TemporaryDirectory(prefix="positive-lean.") as tmp:
        env = dict(os.environ, LEAN_PATH=tmp, LEAN_NUM_THREADS="1")

        def run(*args):
            result = subprocess.run(args, cwd=ROOT, env=env, text=True,
                                    stdout=subprocess.PIPE, check=False)
            if result.returncode:
                print(result.stdout, end="")
                result.check_returncode()
            return result.stdout

        if run("lean", "-V").strip() != "4.36.0":
            raise RuntimeError("use Lean 4.36.0")
        print(run("lean", "--version"), end="")
        lean = ("lean", "-j1", "-M512", "-DautoImplicit=false", "-DwarningAsError=true")
        (Path(tmp) / "Positive").mkdir()
        public = []
        for name in PARTS:
            source = Path("Positive") / (name + ".lean")
            public.extend("Positive." + line.split()[1]
                          for line in (ROOT/source).read_text().splitlines()
                          if line.startswith("theorem "))
            print(run(*lean, "-o", Path(tmp)/source.with_suffix(".olean"), source), end="")
            print(run("leanchecker", "--verbose", "Positive." + name), end="")
        source = Path("ReplayPositive.lean")
        names = [line.split()[-1] for line in (ROOT/source).read_text().splitlines()
                 if line.startswith("#print axioms ")]
        if names != public or len(set(names)) != len(public):
            raise RuntimeError("axiom queries disagree with theorem list")
        replay = run(*lean, "--run", source)
        print(replay, end="")
        return names, replay.splitlines()


def expected():
    def line(*values):
        return "\t".join(map(str, values))

    def product(cols, v):
        return tuple(a*v[0] + b*v[1] for a, b in zip(*cols, strict=True))

    def det(a, b):
        return a[0]*b[1] - a[1]*b[0]

    def loss(pred, target):
        return sum((x-y)**2 for a, b in zip(pred, target, strict=True)
                   for x, y in zip(a, b, strict=True))*F(1, 4)

    # Cancel E in the two products and account for its determinant in X.
    g, z = (1, 1), (1, 2)
    s0, s1 = (g, z), (g, (3, 6))
    det_e = 1 - F(1, 20)**2
    first, second = [], []
    for name, s, v, w in (("L1", s0, (1, 0), (0, 2)), ("L2", s0, (2, 0), (0, 2)),
                          ("H1", s1, (1, 1), (0, 1)), ("H2", s1, (2, 3), (0, 1))):
        a, b = product(s, v), product(s, w)
        first.append(a)
        second.append(b)
        yield line(name, det(*s)/det_e, *a, *b, det(a, b))

    yield line("separate", 0, loss([(3, 3)]*2 + second[2:], second))

    # Joint rows and the optimal shared word for each cross-row pairing.
    p = (first[0], first[3])
    q = (first[2], first[1])

    def fit(u, v):
        def dot(x, y):
            return sum(a*b for a, b in zip(x, y, strict=True))

        x, y, t = p[0]+q[0], p[1]+q[1], u+v
        a, b, c = dot(x, x), dot(x, y), dot(y, y)
        d, e = dot(x, t), dot(y, t)
        return F(c*d-b*e, a*c-b*b), F(a*e-b*d, a*c-b*b)

    r, s = fit(second[0], second[2]), fit(second[3], second[1])
    j = loss([product(p, r), product(q, s), product(q, r), product(p, s)], second)
    yield line("joint", 0, j)
    for cap in (16, 17, 32, 64, 128, 512, 1024):
        epsilon = F(12, cap**2)
        low = (g, (epsilon, 2*epsilon))
        pred = [product(low, (1, 1)), product(low, (2, 3))] + first[2:]
        yield line("cap-" + str(cap), loss(pred, first), 0)

    # Compute directly by draw, including a zero-probability message.
    x = loss(list(p + q), first)/3
    y = (loss([product(p, r)]*2 + [product(q, s)]*2, second) + 2*j)/3
    yield line("kernel", x, y)
    yield line("table", 3**4, 1, x, y)


def main():
    names, lines = build()
    for name, line in zip(names, lines[:len(names)], strict=True):
        if line == f"'{name}' does not depend on any axioms":
            continue
        prefix = f"'{name}' depends on axioms: ["
        if not line.startswith(prefix) or not line.endswith("]"):
            raise RuntimeError(line)
        if set(line[len(prefix):-1].split(", ")) - {"propext", "Quot.sound", "Classical.choice"}:
            raise RuntimeError(line)
    fixtures = list(expected())
    if lines[len(names):] != fixtures:
        raise RuntimeError("rational fixtures disagree")
    print(f"Checked {len(PARTS)} modules, {len(names)} axiom reports "
          f"and {len(fixtures)} exact fixture lines.")


if __name__ == "__main__":
    main()
