"""Build and kernel-check the pure Lean project in a clean temporary folder."""
from fractions import Fraction as F
from pathlib import Path
import os
import subprocess
import tempfile

PARTS = ("Challenge", "Basic", "ZeroFirst", "ZeroSecond", "Randomization",
         "Witness", "Probability", "Proof")


def build():
    root = Path(__file__).resolve().parent
    with tempfile.TemporaryDirectory(prefix="word-lean.") as tmp:
        env = dict(os.environ, LEAN_PATH=tmp, LEAN_NUM_THREADS="1")

        def run(*args):
            return subprocess.check_output(args, cwd=root, env=env, text=True)

        if run("lean", "-V").strip() != "4.36.0":
            raise RuntimeError("use Lean 4.36.0")
        print(run("lean", "--version"), end="")
        (Path(tmp) / "WordBudget").mkdir()
        lean = ("lean", "-j1", "-M512", "-DautoImplicit=false", "-DwarningAsError=true")
        for name in PARTS:
            stem = Path("WordBudget") / name
            print(run(*lean, "-o", Path(tmp)/stem.with_suffix(".olean"),
                      stem.with_suffix(".lean")), end="")
            print(run("leanchecker", "--verbose", "WordBudget." + name), end="")
        source = Path("ReplayWordBudget.lean")
        names = [line.split()[-1] for line in (root/source).read_text().splitlines()
                 if line.startswith("#print axioms ")]
        transcript = run(*lean, "--run", source)
        print(transcript, end="")
        return names, transcript.splitlines()


def expected():
    def means(name, u, v, w):
        def loss(private, targets):
            return sum((a*b-z)**2 for a,b,z in zip(u,private,targets,strict=True))*F(1,4)
        return f"{name}\t{loss(v,[0,4,8,8])}\t{loss(w,[0,0,4,8])}"

    yield means("separate-z", [0,0,4,4], [2,4,2,2], [1,1,1,2])
    yield means("separate-c", [0,1,1,1], [8,4,8,8], [2,2,2,8])
    yield means("joint-z", [1,1,1,2], [F(10,3),F(10,3),8,F(10,3)], [0,0,4,4])
    yield means("joint-c", [1,1,2,2], [0,4,4,4], [F(4,3)]*3 + [4])
    for j in range(9):
        t = F(1,2**j)
        yield means(f"approach-{j}", [t,t,4,4], [2,4/t,2,2], [1,1,1,2])


def main():
    names, lines = build()
    if len(names) != 35 or len(set(names)) != 35:
        raise RuntimeError("missing axiom queries")
    for name, line in zip(names, lines[:len(names)], strict=True):
        if line == f"'{name}' does not depend on any axioms":
            continue
        prefix = f"'{name}' depends on axioms: ["
        if not line.startswith(prefix) or not line.endswith("]"):
            raise RuntimeError(line)
        if set(line[len(prefix):-1].split(", ")) - {"propext", "Quot.sound", "Classical.choice"}:
            raise RuntimeError(line)
    if lines[len(names):] != list(expected()):
        raise RuntimeError("rational fixtures disagree")
    print("Checked eight modules, 35 axiom reports and 13 exact fixture lines.")


if __name__ == "__main__":
    main()
