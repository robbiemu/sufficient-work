# Cyclic rectangles on a finite grid

For positive `d`, each coordinate has cells `0,…,d−1`. A mode selects one
start per coordinate. Its intervals take the next `a` and `b` cells
respectively, starting at those cells and wrapping modulo `d`. A pair must
be covered by **the same mode** on both coordinates.

[`CyclicCover.cover_iff`](CyclicCover/Proof.lean) proves that a cover by
`m` modes exists exactly when

$$
  d\le a\lfloor mb/d\rfloor \quad\text{and}\quad
  d\le b\lfloor ma/d\rfloor .
$$

All four inputs are natural numbers. Starts are interpreted modulo `d`,
indices below `m` are available, and repetitions are allowed. Zero modes
or a zero width give infeasibility. Widths at least `d` cover a whole axis.
There is no divisibility hypothesis.

[`CyclicCover.solve`](CyclicCover/Proof.lean) satisfies the separately stated
[challenge](CyclicCover/Challenge.lean). The Boolean `feasible d m a b`
decides existence. Whenever it returns true, `design d m b i` gives the
starts of mode `i` and `locate d m b x y` returns a valid covering index.
For fixed `d,m,b` the same layout and selector work for every feasible `a`.

## Correspondence with the paper

The reference is the lower bound and attaining cover in
`shared/theory/charged-circles.md`. Lean's `m` is the paper's shared mode
count `M`, and the compressed widths are `g = a/d` and `h = b/d`.
The original evidence has SHA-256
`140fef7774db146845d5c799b9601a6b788840ebba20203e20d86d4e62cd4946`.
The same argument is present at
`39ae9b14126340210c6256dc2dac539306b151d76b9e839df41ec76216e60bf8`.

| Argument | Lean declarations in `CyclicCover` |
| --- | --- |
| Consecutive cells modulo `d` | [`inside_iff`](CyclicCover/Projection.lean), [`visit_count`](CyclicCover/Necessity.lean) |
| Count incidences on a fiber and exchange axes | [`total.average`](CyclicCover/Sum.lean), [`fiber_bound`, `necessary`](CyclicCover/Necessity.lean) |
| Round the phase starts | [`project_hit`](CyclicCover/Projection.lean) |
| Use the regular grid when `k*q ≤ m` | [`grid_selects`](CyclicCover/Grid.lean) |
| Otherwise use the stepped phases | [`vertical`, `skip_lt`, `horizontal`, `step_selects`](CyclicCover/Step.lean) |
| Convert the bounds and choose a branch | [`rows_spec`, `sufficient`](CyclicCover/Construction.lean) |
| Characterize existence and verify the algorithm | [`cover_iff`, `solve`, `feasible_iff`](CyclicCover/Proof.lean) |

For a fixed second cell `y`, let `count y` be the number of modes meeting
that cell. The first coordinate needs `a * count y ≥ d` on every fiber.
There are at most `m*b` such incidences in all. If the first floor bound
failed, each fiber would need at least `floor(m*b/d)+1` modes. This exceeds
the available total. Exchanging the axes gives the other bound.

Set `k = floor(m*b/d)` and `q = ceil(d/b)` on feasible inputs. The grid
uses phases `(i/k, j/q)`. The stepped layout uses `(q*i/m, i/m)` modulo one.
Its second coordinate supplies `k` consecutive cyclic indices, possibly
repeating modes if `b>d`. The selector
skips as many full horizontal steps as fit in the forward gap to the target.
It skips fewer than `k` because `m ≤ k*q`, and the remaining gap is shorter
than one step. The second floor bound gives `q*d ≤ a*m`.

### Why rounding works

For a phase of denominator `n`, subdivide each cell into `n` subcells.
The start `j/n` of a turn becomes the fine index `S = j*d`. Test coarse
cell `x` at its **last** subcell `n*x+n−1`. If the offset `r` from `S`
hits that subcell modulo `d*n`, then `S+r` has remainder `n−1` modulo `n`.
Thus the remainders of `S` and `r` add without a carry. Their floor
quotients add to the floor quotient of `S+r`. In particular,
`floor(S/n) + floor(r/n) ≡ x (mod d)`, and `r < w*n` implies
`floor(r/n) < w`. This proves that rounding **each start down** preserves
coverage. The auxiliary subdivision never changes the required grid.

For example `(d,m,a,b) = (7,5,5,3)` has `k=2` and `q=3`. The last
stepped mode starts at `(2,5)`. Its second interval visits cells `5,6,0`,
and the selector uses this mode at `(6,0)`. This tests rounding and wrap.

### Scope and five-bit example

In the [five-bit fixture](CyclicCover/Examples.lean), `d=m=8` and
`a=b=3`. Then `k=q=3` and the starts are `(3*i mod 8, i)`. Translating
all rectangles by `(−3/16,−3/16)` in the continuous interpretation puts
their centers at the phases used in the paper. The area test alone fails at widths `8/24,9/24`.
There the total area is one, yet the second inequality requires
`24 ≤ 9*2`. The fixtures also check a second width of `11/32`, at which
a first width of `16/32` succeeds and `15/32` fails.

The following connection to continuous rectangles is a written argument.
For rational widths in `[0,1]` with common denominator `d`, let each
cell stand for its half-open interval of length `1/d`. A discrete cover
then covers the corresponding torus, including after closing the intervals.
Conversely, given finitely many closed rectangles, choose a shifted set of
`d` equally spaced samples on each axis avoiding every endpoint on that axis.
Each arc of width `a/d` meets `a` consecutive samples, and likewise for
`b/d`. A continuous cover therefore induces a grid cover. The formal result
concerns discrete cyclic rectangles. It leaves real analysis, private
polygons, radii, distortions, message accounting and runtime to other work.

## Verification

Use Lean 4.36.0, commit `611c117bfaf7b7ae1cfcf246ce6fba31e8f509e9`,
with its `leanchecker` on `PATH`. No Mathlib or external package is needed.
From this directory run

```sh
shasum -a 256 -c SHA256SUMS
LEAN_NUM_THREADS=1 python3 -B verify.py
```

[`verify.py`](verify.py) builds all nine modules serially in a clean
temporary directory with `lean -j1 -M512 -DwarningAsError=true -DautoImplicit=false`.
It replays each module with `leanchecker --verbose` and invokes
`lean` with the same flags and `--run ReplayCyclicCover.lean`.
The [recorded output](verification.txt) used Python 3.9.6. Of 24 axiom
reports, none included dependencies outside `propext`, `Quot.sound` and
`Classical.choice`. The proof uses neither native evaluation nor placeholders.

The replay compares feasibility with exhaustive placement for `d=1…4`,
`m=0…5`, and both widths from `0` through `d+1`. The oracle forms rectangle
sets by enumerating their cells. It tries subsets of distinct rectangles
of size `min(m, number of distinct rectangles)`. Adding rectangles preserves
coverage and duplicate labels fill extra slots. It never uses the floor
bounds to decide these 516 cases. Ten larger or named fixtures have separate
expected outcomes. For every feasible case, the replay checks the starts
against exact rational phases and tests the returned index by direct set
membership on every pair of cells, 3,153 pairs in total.

## Local review

- **Accuracy.** Both branches use the paper's phase placements up to
  the proved rounding and a common translation from centers to starts.
- **Correctness.** The challenge specifies the domain, the full existential
  converse, and a covering index for every cell pair. Kernel replay checked
  the proof from those definitions.
- **Elegance.** The branches share a single projection lemma and the
  necessity proof uses the same fiber bound on both axes.
