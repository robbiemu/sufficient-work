# Independent review of the cyclic cover

**Reproduced on 24 December 2026 UTC.** I found no blocking defect in
[`CyclicCover.cover_iff`](../../shared/cyclic/CyclicCover/Proof.lean)
or `CyclicCover.solve`. For all natural numbers $d,m,a,b$ with $d>0$, a
layout of $m$ cyclic rectangles covers all $d^2$ pairs exactly when

$$
d\le a\lfloor mb/d\rfloor,\qquad d\le b\lfloor ma/d\rfloor.
$$

The executable functions are `feasible`, `design` and `locate`.
The theorem `solve` certifies that one layout and one selector for fixed
$d,m,b$ work simultaneously for every feasible $a$. Infeasible inputs
carry no selector guarantee. Use coordinates below $d$.

## Lean review

- **Accuracy.** The [challenge](../../shared/cyclic/CyclicCover/Challenge.lean)
  requires a single mode for both coordinates. The proof counts the modes
  meeting each fiber, bounds total incidences by $mb$, and exchanges axes.
  With $k=\lfloor mb/d\rfloor$ and $q=\lceil d/b\rceil$, the grid fits
  when $kq\le m$. Otherwise the stepped layout allows fewer than $k$
  horizontal skips because $m\le kq$. The residual gap is less than
  $qd\le am$ on the refined cycle. These are the two constructions in the
  [circle argument](../../shared/theory/charged-circles.md), with a further
  projection argument for rounding starts.
- **Correctness.** [`CyclicReview.finite_iff`](Extras.lean) derives the
  same equivalence from `solve` and `inside_iff` using layouts
  `Fin m → Fin d × Fin d` and explicit forward steps indexed by `Fin a`
  and `Fin b`. This checks the interpretation of the unrestricted functions
  in the challenge. Starts wrap, labels can repeat, and unused modes are
  allowed. Zero modes or either zero width make a cover impossible.
  Widths at least $d$ cover the entire axis, even if $k>m$ causes repeated
  indices in the step argument. No coprimality or divisibility is needed.
- **Elegance.** The two directions of necessity share `fiber_bound`.
  The two constructive branches share `project_hit`. Its last-subcell
  sample forces the two remainders to sum to $n-1$ without a carry.
  The core-only proof isolates finite sums and projection in small modules.

For $(d,m,a,b)=(5,3,2,5)$ the horizontal starts are $0,1,3$.
At $x=3$ using the first subcell would give $\lfloor9/5\rfloor=1$,
whose interval covers only cells $1,2$. The actual selector uses
$\lfloor11/5\rfloor=2$ and covers $3,4$. In the stepped case
$(7,5,5,3)$, the mode for $(6,0)$ is 4, starting at $(2,5)$ and
wrapping through rows $5,6,0$. Reducing $a$ to 4 leaves total area
$60>49$, yet $3\lfloor20/7\rfloor=6<7$.

## Relation to real phases

Lean's $m$ is the paper's shared label count $M$. For $0\le a,b\le d$
the normalized widths are $g=a/d$ and $h=b/d$. Lifting each selected
cell to its closed interval yields a continuous cover. Conversely choose
a shifted grid of $d$ samples on each axis avoiding all endpoints of the
finitely many closed rectangles. Each width-$a/d$ arc contains exactly
$a$ consecutive samples, and likewise for $b$. This gives the discrete
criterion for rational-width torus rectangles with arbitrary real starts.

For the paper's construction with $K=\lfloor Mh\rfloor\ge1$ and
$q=\lceil1/h\rceil$, taking $h_0=\max(K/M,1/q)\le h$ preserves both
integers. Choose $d=\operatorname{lcm}(M,K,q)$. Then $d h_0$ and
$d g_*$ are integers for $g_*=\max(1/K,q/M)$, and all used phases
are aligned. Translating by $(-g_*/2,-h_0/2)$ puts the lifted rectangles'
centers at the stated phases. Widening the second interval to $h$ keeps
coverage. In the five-bit case the translation is $(-3/16,-3/16)$.

These bridges are written arguments. The formal proof stops at finite
cyclic rectangles. The converse for arbitrary unions of private arcs
still uses the paper's measure argument. The analytic losses, polygon
implementation, message costs and runtime also remain outside Lean.
This supports a structured part of [GaugeFloors](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md).
The general finite-rate problems including correlated rounding, arbitrary
codebooks and nested lattices remain open under that criterion.

## Reproduction

The clean serial verifier matched `verification.txt` byte for byte.
All nine modules passed kernel replay. The 24 axiom reports used only
`propext`, `Classical.choice` and `Quot.sound`, or no axioms. I found no
proof holes, new axioms or native proof shortcuts. The supplied verifier
agreed with 516 exhaustive cases and 10 named cases and checked 3,153
selected pairs.

The [independent replay](audit.py) copies the pinned sources to a fresh
directory, runs `lake --no-cache --wfail build CyclicCover` (20 jobs),
and kernel-replays the additional finite-type theorem. For $d=5,6,7,8$,
$m=0,\ldots,6$ and $0\le a,b\le d+1$, it branches on all placements
containing an uncovered cell, pruning by remaining area. All 2,058
decisions agreed. Ten further inputs use $n=2^{127}+1$ to test threshold
pairs, singleton cells and oversized widths. The [output](audit.txt)
records 27,711 complete closed cell pairs inside the returned rectangles
across 600 feasible cases. Every small pair and 25 pairs per feasible
large input were checked.

I used OpenAI GPT-6 in Codex, Python 3.11.15 and Lean 4.36.0 commit
`611c117bfaf7b7ae1cfcf246ce6fba31e8f509e9` on arm64 macOS. From the
repository root with the pinned toolchain first on `PATH`, run

```sh
set -eu
export LEAN_NUM_THREADS=1
src="$PWD/artifacts/tc-overnight/shared/cyclic"
review="$PWD/artifacts/tc-overnight/reviews/cyclic"
out=$(mktemp -d)
(
  cd "$src"
  shasum -a 256 -c SHA256SUMS
  python3.11 -B verify.py > "$out/verification.txt"
  diff -u verification.txt "$out/verification.txt"
)
python3.11 -B "$review/audit.py" "$src" > "$out/audit.txt"
diff -u "$review/audit.txt" "$out/audit.txt"
```

Both diffs were empty. The first verifier line includes the platform.
SHA-256 digests below identify the reviewed files relative to
`artifacts/tc-overnight` and the supplemental files in this directory.

```text
b707a700cc2cb7d8a94dc2f62ed87f35e8a37fc10954571b7adde92c0615c95f  shared/cyclic/SHA256SUMS
39ae9b14126340210c6256dc2dac539306b151d76b9e839df41ec76216e60bf8  shared/theory/charged-circles.md
e7f8e9ac5b38d875c60d81dbf49412f32e8635c9bd214299a43406202e82027d  Extras.lean
5eafe32a8317e9b0df40f39fde1a8399d043a2adee4194459afa10966497e62f  audit.py
68688ae7086317bb27b1e4cbf7830d8583c95a0df592f6b3c8e28f0eee3661a3  audit.txt
```
