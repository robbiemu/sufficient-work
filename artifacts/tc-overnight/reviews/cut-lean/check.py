"""Review the sequential search from the project root. Use --lean for the proof checks."""
import argparse
from collections import Counter
from contextlib import redirect_stdout
from hashlib import sha256
from io import StringIO
from itertools import product
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
T = Path("artifacts/tc-overnight/t")
PROJECT = T / "cutorder"


def run(packet, replies):
    n = len(packet[0])
    calls = []

    def read(batch):
        i, = batch
        assert 0 <= i < n and i not in calls
        calls.append(i)
        return [bool((replies >> i) & 1)]

    output, trace = cut_order.search(packet, read)
    assert trace == [(i,) for i in calls] and len(calls) <= n.bit_length()
    return output, tuple(calls)


def signs(rows, numerator, denominator):
    return sum(1 << i for i, (a, b) in enumerate(rows)
               if a * denominator + b * numerator > 0)


def small():
    # Include ties at 0, 1/2 and 1, all constant signs and duplicate rows.
    grid = ((-1, 0), (0, 0), (1, 0), (0, -1), (0, 1),
            (1, -2), (-1, 2), (1, -1), (-1, 1))
    banks = cases = agree = changed = 0
    for n in range(4):
        for rows in product(grid, repeat=n):
            banks += 1
            packet = cut_order.build(rows)
            ids, flips = packet
            assert sorted(ids) == list(range(n))
            assert flips == tuple(rows[i][1] < 0 for i in ids)
            runs = [run(packet, q) for q in range(1 << n)]
            for j in range(5):
                direct = signs(rows, j, 4)
                bits = [((direct >> i) & 1) ^ flip for i, flip in zip(ids, flips, strict=True)]
                assert bits == sorted(bits, reverse=True)
                assert runs[direct][0] == direct
                for q, (_, path) in enumerate(runs):
                    cases += 1
                    if all(((direct ^ q) >> i) & 1 == 0 for i in path):
                        agree += 1
                        changed += q != direct
                        assert runs[q] == runs[direct]
    print(f"{banks} banks and {cases:,} combinations of bank, parameter and reply function")
    print(f"{agree:,} exact on the observed path, including {changed:,} with errors elsewhere")


def boundary():
    rows = ((1, -2), (-1, 2), (0, 0))
    packet = cut_order.build(rows)
    wrong = ((1, 0, 2), (False, True, False))
    assert signs(rows, 1, 2) == 0
    assert run(packet, 0) == run(packet, 4) == (0, (1, 0))
    assert not cut_order.verify(rows, wrong)
    assert run(wrong, 0) == (2, (0, 2))
    print("At 1/2 the probes (1, 0) give mask 0. Reversing equal roots gives mask 2.")

    for n in (0, 1, 2, 3, 4, 7, 8, 15, 16, 31, 32, 63, 64, 65):
        order = [*range(1, n, 2), *range(0, n, 2)]
        rows = [None] * n
        for rank, i in enumerate(order):
            sign = -1 if rank % 3 == 0 else 1
            rows[i] = (-sign * (2 * rank + 1), sign * 2 * (n + 1))
        packet = cut_order.build(rows)
        assert list(packet[0]) == order
        histogram = Counter()
        outputs = set()
        for k in range(n + 1):
            direct = signs(rows, k, n + 1)
            output, path = run(packet, direct)
            assert output == direct
            outputs.add(output)
            histogram[len(path)] += 1
        assert len(outputs) == n + 1 and max(histogram) == n.bit_length()
        if n == 64:
            assert histogram == {6: 63, 7: 2}
            print("64 rows, one request per cut, 63 paths of length 6 and 2 of length 7")


LEAN = """\
import CutOrder.Examples

open Std Lean.Grind CutOrder

namespace Audit

theorem path64 {R : Type} [Field R] [LT R] [DecidableLT R]
    [LE R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R]
    (rows : Fin 64 → Row R) (t : R) (q : Fin 64 → Bool)
    (ok : ∀ i b, (i, b) ∈ ((plan (prepare rows)).run q).probes →
      (b = true ↔ 0 < (rows i).score t)) :
    let r := (plan (prepare rows)).run q
    r.probes.length ≤ 7 ∧ (r.probes.map Prod.fst).Nodup ∧
    ∀ i : Fin 64, r.answer.bits[i.val] = true ↔ 0 < (rows i).score t := by
  obtain ⟨cost, out⟩ := certified rows t q ok
  rw [budget_64] at cost
  exact ⟨cost, (plan_cost (prepare_permutation rows) q).2, out⟩

def altered (i : Fin 3) : Bool := decide (i.val = 2)

theorem offPath :
    let r := (plan (prepare tied)).run altered
    r.probes = [(1, false), (0, false)] ∧
    r.answer.cut = 1 ∧ r.answer.bits.toList = [false, false, false] ∧
    ¬Exact tied (1/2) altered ∧ ¬(prepare tied).Prefix altered r.answer.cut ∧
    (∀ i b, (i, b) ∈ r.probes → (b = true ↔ 0 < (tied i).score (1/2))) := by
  simp only [Exact, Cache.Prefix, prepare, List.mergeSort_of_pairwise tied_sorted]
  decide +kernel

#print axioms Audit.path64
#print axioms Audit.offPath
end Audit
"""


def proof_checks():
    import verify

    # The supplied build uses clean temporary sources and checks the Lean commit.
    recorded = StringIO()
    with redirect_stdout(recorded):
        lines = verify.build()
        verify.compare(lines, reference=cut_order)
    expected = (PROJECT / "verification.txt").read_text()
    report = "All 6827 packets, masks and probe traces matched the Python search.\n"
    assert recorded.getvalue().count(report) == 1
    actual = recorded.getvalue().replace(report, "")
    # The first line includes the platform. The supplied verifier checks Lean's commit.
    assert actual.splitlines()[1:] == expected.splitlines()[1:]
    print("Clean build and kernel replay passed. All 40 axiom reports and replay results matched.")
    print(report, end="")

    # Check the extra statements independently of Lake, one module at a time.
    with tempfile.TemporaryDirectory() as temp:
        root = Path(temp)
        env = dict(os.environ, LEAN_PATH=str(root), LEAN_NUM_THREADS="1")
        lean = ["lean", "-j1", "-M512", "-DwarningAsError=true", "-DautoImplicit=false"]
        (root / "CutOrder").mkdir()
        for part in verify.PARTS:
            path = Path("CutOrder") / f"{part}.lean"
            shutil.copyfile(PROJECT / path, root / path)
            subprocess.run([*lean, "-o", path.with_suffix(".olean"), path],
                           cwd=root, env=env, check=True)
        (root / "Path.lean").write_text(LEAN)
        output = subprocess.check_output([*lean, "Path.lean"], cwd=root, env=env, text=True)
        assert output.splitlines() == [
            f"'Audit.{name}' depends on axioms: [propext, Classical.choice, Quot.sound]"
            for name in ("path64", "offPath")]
        print(output, end="")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lean", action="store_true")
    args = parser.parse_args()
    for line in (HERE / "inputs.sha256").read_text().splitlines():
        digest, path = line.split("  ", 1)
        assert sha256(Path(path).read_bytes()).hexdigest() == digest, path
    sys.path[:0] = [str(T / "theory"), str(PROJECT)]
    import cut_order

    small()
    boundary()
    if args.lean:
        proof_checks()
