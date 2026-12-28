"""Enumerate deterministic encoders and solve both exact faces by projection."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import re

STATES = ((0, 2, 0), (1, 4, 0), (4, 2, 1), (4, 2, 2))
TARGETS = tuple(tuple(s[0] * s[j] for s in STATES) for j in (1, 2))


def maps(observations):
    distinct = sorted(set(observations))
    for values in product((0, 1), repeat=len(distinct)):
        lookup = dict(zip(distinct, values, strict=True))
        yield tuple(lookup[x] for x in observations)


def fit(weights, bits, target):
    """Minimize over two independent private words, allowing empty cells."""
    residual = F(sum(y * y for y in target))
    for k in (0, 1):
        cell = [i for i, bit in enumerate(bits) if bit == k]
        norm = sum(weights[i] ** 2 for i in cell)
        if norm:
            dot = sum(weights[i] * target[i] for i in cell)
            residual -= F(dot ** 2, norm)
    return residual / len(STATES)


def face_and_other(u, private, face):
    target = TARGETS[face]
    a, b = target.index(4), target.index(8)
    same_u = u[a] == u[b]
    same_private = private[face][a] == private[face][b]
    # Sharing both bits forces 4 = 8. Sharing neither leaves no zero.
    if same_u == same_private:
        return None
    # Scale the weight at 4 to one. A shared weight at 4 and 8
    # forces the other weight to zero. A shared private bit forces ratio two.
    other = 0 if same_u else 2
    weights = tuple(1 if bit == u[a] else other for bit in u)
    if fit(weights, private[face], target) != 0:
        return None
    return fit(weights, private[1 - face], TARGETS[1 - face])


def audit(mode, expected_count, expected_minima):
    observations = zip(*STATES) if mode == "separate" else (STATES,) * 3
    tables = list(product(*(maps(t) for t in observations)))
    if len(tables) != expected_count or len(set(tables)) != expected_count:
        raise ValueError("bad encoder table count")
    for face, expected in zip((1, 0), expected_minima, strict=True):
        other = [face_and_other(u, (v, w), face) for u, v, w in tables]
        answers = [x for x in other if x is not None]
        if min(answers) != expected:
            raise ValueError((mode, face, min(answers), expected))
        print(f"{mode} L{face + 1}=0   tables {len(answers)}/{len(tables)}   "
              f"minimum L{2 - face}={min(answers)}   ties {answers.count(expected)}")


def check_reports():
    word = Path("artifacts/tc-overnight/shared/word")
    declared = sorted("WordBudget." + name
                      for source in (word / "WordBudget").glob("*.lean")
                      for name in re.findall(r"^theorem (\S+)", source.read_text(), re.M))
    replay = (word / "ReplayWordBudget.lean").read_text()
    requested = sorted(re.findall(r"^#print axioms (\S+)", replay, re.M))
    if declared != requested or len(set(requested)) != 35:
        raise ValueError("axiom queries disagree with public theorem declarations")
    print("35 public theorem declarations match the axiom queries.")


if __name__ == "__main__":
    check_reports()
    audit("separate", 256, (F(4), F(2)))
    audit("joint", 4096, (F(10, 3), F(4, 3)))
