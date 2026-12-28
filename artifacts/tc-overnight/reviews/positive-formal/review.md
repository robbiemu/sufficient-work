# Independent review of the positive one-bit example

**Verdict — reproduced.** [Positive.solution](../../shared/positive/Positive/Proof.lean) supports the four equally weighted draws in [the written example](../../shared/theory/positive-vectors.md) under the fixed product decoder with one bit per field. The review used the sprint based at `40977a9` and the exact [input hashes](inputs.sha256). An independent Codex agent checked the argument and replay.

With unrestricted real books the first loss has infimum zero at every nonnegative second budget. The threshold for attaining zero is **1 for separate senders** and **1565/7252 for a joint sender**. Equality is included. A negative budget is infeasible.

## Accuracy

[Challenge](../../shared/positive/Positive/Challenge.lean) fixes the observations, two products, three Boolean indices and a single set of books shared across draws. The definitions multiply each mean loss by four to compare it with the sum over draws. The source theorem checks every source entry in $[1/20,7]$, both products and determinant lower bounds of one for the weight and paired outputs.

[Approach](../../shared/positive/Positive/Approach.lean) expands the paper's change of basis with $t=1/A$. For every $A\ge16$ it supplies a deterministic local encoder, strictly positive entries at most $A$, both weight determinants positive, $D_1=1800/A^4$ and $D_2=0$. At $A=16$ the two low errors are $12(1,2)/256$ and $36(1,2)/256$. Averaging their squared lengths with the two exact highs gives $225/8192$. The sharp threshold witnesses in [Endpoints](../../shared/positive/Positive/Endpoints.lean) allow zeros and signed entries.

## Correctness

The theorem quantifies over linearly ordered fields. The usual reals satisfy these assumptions. The replay instantiates `Rat`. The proof of arbitrary accuracy works even without an Archimedean axiom. For each positive tolerance it selects a reciprocal cap sufficiently small. Nonnegativity and this approximation establish the infimum. `Positive.no_minimum` gives strict feasible improvement at every nonnegative budget below the applicable cutoff.

Exact first predictions use all four cells. One row must have independent columns, forcing a common first-private basis. If the lows share a row, its second predictions lie on the diagonal. Projecting $(2,4)$ to $(3,3)$ twice costs $4/4=1$. A joint sender can split the lows. [Prices](../../shared/positive/Positive/Prices.lean) bounds all four split layouts. In the winning layout the two paired costs total $(845+720)/1813$ before averaging. Ignoring reassignment would overstate the joint cutoff.

[Kernel](../../shared/positive/Positive/Kernel.lean) forms a distribution on complete tables preserving additive losses, allowing arbitrary dependence between the three bits within each draw. [Probability](../../shared/positive/Positive/Probability.lean) handles zero masses separately. The local theorem uses mixtures of tables induced by functions of the three actual observations. The reduction from shared or private input-independent coins is written. Fixing all tapes selects one of finitely many such tables.

## Elegance and scope

The shared basis change, squared excess identity and two possible matchings make the finite proof easy to audit. The sixteen rational witnesses certify a common lower bound. Only the winning layout needs a matching upper bound in Lean. The sharper capped asymptotic constant, the moving-budget limit, other alphabet sizes and exact minima for each losing layout lie outside `Positive.solution`.

## Independent checks

[check.py](check.py) uses exact Gram–Schmidt projection, including singular rows and unused slots. All 384 deterministic assignments compatible with zero first error were priced, including 32 local assignments. The [results](check.txt) reproduce both thresholds and all six layout minima after fixing the first cell. The probe also checks the two endpoints, a randomized kernel with a zero-mass wrong cell, and the positive construction at three caps.

With Lean 4.36.0 and Python 3.11.15 the [verification transcript](../../shared/positive/verification.txt) matched exactly. All 13 modules passed `leanchecker`. The 41 public theorem reports used only `propext`, `Classical.choice` and `Quot.sound` or no axioms. All 15 rational fixture lines matched. A separate clean Lake build with warnings fatal and replay also passed.

Run from the repository root with the pinned toolchain on the path. The transcript's first line identifies the build platform.

~~~bash
set -eo pipefail
r=artifacts/tc-overnight/reviews/positive-formal
(cd "$r" && shasum -a 256 -c SHA256SUMS)
shasum -a 256 -c "$r/inputs.sha256"
python3.11 -B "$r/check.py" | diff -u "$r/check.txt" -
scratch=$(mktemp -d)
cp -R artifacts/tc-overnight/shared/positive "$scratch/positive"
cd "$scratch/positive"
export LEAN_NUM_THREADS=1
python3.11 -B verify.py | diff -u verification.txt -
lake --no-cache --wfail build Positive
lake env lean -j1 -M512 -DautoImplicit=false -DwarningAsError=true --run ReplayPositive.lean |
  diff -u <(sed -n '15,$p' verification.txt | sed '$d') -
~~~
