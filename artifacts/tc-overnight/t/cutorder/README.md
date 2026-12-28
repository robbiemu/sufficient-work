# Seven exact probes for 64 affine decisions

For any fixed list of $n$ rows, prepare one permutation of the candidate IDs
and one direction bit per ID. For a request with parameter $t$, the only
information needed from a probed row is whether $a_i+t b_i>0$. The executable
returns **all** decisions in original ID order after at most
$\lceil\log_2(n+1)\rceil$ probes. No ID is probed twice. The empty list uses
zero probes. At 64 rows the cap is seven.

[CutOrder.upper](CutOrder/Proof.lean) proves the sequential upper bound in
[the cut-order note](../theory/cut-order.md). The theorem allows arbitrary
coefficients, including zero slopes, equal roots and roots outside the
query interval. Its parameter can be any element of the same ordered field,
including both endpoints of $[0,1]$. [CutOrder.certified](CutOrder/Proof.lean)
requires correctness only for replies on the actual path. If those replies
agree with the fixed rows at one common $t$, every unprobed decision follows.

## Proof and executable

The namespace is `CutOrder`. All ranks and IDs are zero-based.

| Step | Checked declarations |
| --- | --- |
| Define the cached ID and direction vectors, an adaptive decision tree, its recorded run and the required guarantees | [Cache, Tree.run, Challenge](CutOrder/Challenge.lean) |
| Classify the oriented sign at every parameter, including equality, and order the keys | [Row.test_key, Key.total, Key.trans, Key.earlier](CutOrder/Key.lean) |
| Merge-sort all IDs, prove the permutation, set each direction, and derive a prefix of true tests | [prepare_permutation, prepare_negative, prepare_sorted, prepare_monotone](CutOrder/Prepare.lean) |
| Limit the possible prefix length to the inclusive interval from lo to hi and preserve previously classified positions | [Window.halves, Window.advance, Window.finish](CutOrder/Window.lean) |
| Prove the logarithm formula and the prefix length returned by the binary search | [budget_iff, budget_64, search_answer, plan_correct](CutOrder/Search.lean) |
| Undo the orientation and write every result at its original ID | [Cache.write_correct, Cache.decode_correct](CutOrder/Decode.lean) |
| Prove trace fidelity, invariance under changes to unvisited replies, the probe cap and distinctness | [Tree.recorded, Tree.run_eq_of_agree, plan_cost](CutOrder/Cost.lean) |
| Combine preprocessing and search for arbitrary banks and for 64 rows | [solution, upper, certified, upper_64](CutOrder/Proof.lean) |

Positive constants go first and nonpositive constants last. A negative
slope complements the strict sign, giving $t\ge -a_i/b_i$. A positive
slope gives $t>-a_i/b_i$. At equal roots the closed condition goes first.
Only the offline sort uses root values. The online planner takes the two
vectors and produces a tree with a single ID at each query node. Its
interpreter calls the Boolean oracle once there and passes the reply to
the continuation. No oracle is available to the output routine.

The search starts with possible lengths $0,\ldots,n$. For $\ell<h$ it
queries position $j=\lfloor(\ell+h-1)/2\rfloor$. A true oriented bit
raises the minimum length to $j+1$. A false bit lowers the maximum to $j$.
If $h-\ell<2^{d+1}$, either update leaves a difference below $2^d$.
Once the bounds coincide the decoder writes each ID's bit from its rank
and direction. The fuel limit cannot cut off an unresolved interval.

**Why ties matter.** For $1-2t,2t-1,0$ at $t=1/2$, the raw decisions are
all false. In order $0,1,2$ the oriented tests are true, false, false.
Probing ID 1 and then ID 0 fixes the prefix length at one. Reversing the
equal roots gives the valid permutation $1,0,2$ and oriented tests false,
true, false. Search then returns the wrong answer for ID 1.
[The two exact runs](CutOrder/Examples.lean) use kernel reduction.

## Scope and local review

- **Accuracy.** The theorem starts with affine coefficients and exact
  strict signs. The reduction from fixed gradients and an interpolated
  query to affine scores is a written argument. The proof checks the sort
  itself, so it needs no assumption that a supplied cache is valid.
- **Correctness.** Lean's field, linear order and ordered ring structures
  with decidable strict comparison suffice. The result is generic over
  such fields. The standalone replay instantiates `Rat`. A concrete
  Mathlib instantiation for the reals and floating-point error bounds
  are outside the checked result.
- **Elegance.** The online proof uses only an ordered Boolean prefix and
  a permutation. Its cost theorem also covers inconsistent answers.
  A separate trace lemma transfers correctness to replies certified only
  where the tree actually queried.

The cost unit is one exact row query. Setup, sorting comparisons, bit
packing, machine allocation, output writes and runtime are outside that
count. The lower bounds, parallel round tradeoff, orientation compression,
and nonzero cosine results in the note are outside this formalization.

## Reproduction

The checkout base was `40977a929f31b931c4372f2c9e1d462c6d3c5b1b`.
[SHA256SUMS](SHA256SUMS) identifies this project. Use Lean 4.36.0 at
commit `611c117bfaf7b7ae1cfcf246ce6fba31e8f509e9` with the matching Lake
and leanchecker on the path. Lean core and the Python standard library
suffice. The [recorded output](verification.txt) used Python 3.9.6 and
includes the Lean platform string. From this directory run

```sh
set -eo pipefail
shasum -a 256 -c SHA256SUMS
python3 -B verify.py | diff -u verification.txt -
```

[The verifier](verify.py) copies only the project sources to fresh
temporary storage. It runs `lake --no-cache --wfail build` serially
in dependency order and checks the default target. The Lean options
include `-j1 -M512 -DwarningAsError=true -DautoImplicit=false`.
It runs `leanchecker --verbose` on all nine modules and executes
[ReplayCutOrder.lean](ReplayCutOrder.lean). All 40 public theorem
reports from `#print axioms` use at most `propext`, `Classical.choice` and `Quot.sound`.

Python independently regenerates the rows and parameters. It compares
direct fraction signs, the sorted order, every direction bit and the
returned prefix and output. It eliminates impossible prefix lengths after
each reported probe, checking the queried ID and raw reply. Lean also
repeats each run with every unvisited reply complemented.

| Bank | Requests | Coverage |
| --- | ---: | --- |
| Empty | 1 | Zero probes and no output bits |
| One row | 33 | Eleven coefficient pairs at zero, one half and one |
| Three rows | 6,655 | All ordered triples from the same eleven pairs at five quarter-grid parameters |
| Twelve rows | 9 | Rational coefficients, endpoint ties, repeated roots, constants and requests outside the unit interval |
| 64 rows | 129 | Every prefix length from 0 to 64 and all 64 roots. Four requests use seven probes and 125 use six. |

For a separate check against the [saved Python search](../theory/cut_order.py)
use Python 3.11 from this directory. Lean stores directions by ID and Python
stores them by rank. After reindexing, all 6,827 packets, result masks and
sequential probe traces matched at source SHA-256
`890e14aa961bfafc7be9acbb59f14bdec0632ee8e7bfc89fb1b6baf827e03b40`.

```sh
PYTHONPATH=../theory python3.11 -B - <<'PY'
import cut_order
import verify

verify.compare(verify.build(), reference=cut_order)
PY
```
