# Independent Lean review of the sequential affine cutoff bound

**Verdict.** The proofs and replay support the sequential upper bound in the [cut-order note](../../t/theory/cut-order.md). For a fixed bank of 64 affine rows and exact replies on the search path, seven probes suffice for every strict decision by ID. After preprocessing, this saves at least 57 exact row evaluations per request compared with scoring all 64 rows.

The checkout base was `40977a929f31b931c4372f2c9e1d462c6d3c5b1b`. The reviewed [project manifest](../../t/cutorder/SHA256SUMS) has SHA-256 `e281894bb37a8965d05730684eb1aa7b1b23a6bfbd7e243029c0013078d609e4`. [Input hashes](inputs.sha256) also pin the note, Python oracle and [T criterion](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md).

## Statement and proof

**Accuracy.** [Preparation](../../t/cutorder/CutOrder/Prepare.lean) sorts the IDs of all rows once and stores one bit per ID indicating whether the slope is negative. The [key proof](../../t/cutorder/CutOrder/Key.lean) covers constants and roots anywhere in the ordered field. Complementing the sign test of a negative-slope row makes its oriented test true at equality. Placing these closed tests before open tests at a shared root gives a true prefix. [Search](../../t/cutorder/CutOrder/Search.lean) consumes only the cache and Boolean replies. Each split excludes the queried rank from both remaining branches. The final cut determines all output bits, including those of skipped IDs.

**Correctness.** The [main theorems](../../t/cutorder/CutOrder/Proof.lean) use Lean core field and linear order structures, a lawful strict order with decidable comparison and ordered ring compatibility. All rows use the same parameter. The executable replay uses `Rat`.

| Declaration in `CutOrder` | Hypothesis and conclusion |
| --- | --- |
| `upper` | Global `Exact` for the strict tests $0<a_i+t b_i$ gives a prefix for the supplied oracle, every decision, the probe cap and no repeated IDs. |
| `certified` | Exact replies just on the observed path give the cap and the correct decision for every ID. `Tree.run_eq_of_agree` identifies the entire run with the one using exact tests everywhere. |
| `upper_64` | Global `Exact` gives all decisions and a cap of seven. The separate proof `Audit.path64` in [check.py](check.py) combines `certified`, `budget_64` and `plan_cost` for the path hypothesis and distinctness. |

[Cost](../../t/cutorder/CutOrder/Cost.lean) holds even for inconsistent replies on a permutation. The cap is the least $d$ with $n+1\le 2^d$, including zero for the empty bank. The trace counts one requested sign at each query node. The main theorems build the cache from the fixed rows. A caller reusing an external packet must establish its validity.

**Elegance.** The proof separates ordered-field reasoning from Boolean search, trace accounting and the final write by ID. The same trace lemma handles every completion of the observed replies. No additional library was needed for the two review proofs.

## A boundary at a tied root

Take $1-2t,2t-1,0$ at $t=1/2$. All three strict signs are false. The order $0,1,2$ gives oriented bits $1,0,0$. The search probes IDs 1 and 0 and returns cut 1. Changing the reply for skipped ID 2 to true leaves the run unchanged. The altered oracle gives $1,0,1$ after orientation and has no true prefix representation. `Audit.offPath` checks the observed replies, the cut, the output and the failure of global exactness and of the prefix predicate at that cut. Separately, [reversing the tied roots](../../t/cutorder/CutOrder/Examples.lean) retains the permutation property and incorrectly marks ID 1 positive even with perfect replies.

## Reproduction

Run from the project root. The first replay needs only Python 3.11 and its standard library. The last command also requires Lean 4.36.0 at `611c117bfaf7b7ae1cfcf246ce6fba31e8f509e9` with matching Lake and leanchecker on the path.

```sh
set -eo pipefail
r=artifacts/tc-overnight/reviews/cut-lean
export LEAN_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
(cd "$r" && shasum -a 256 -c SHA256SUMS)
shasum -a 256 -c "$r/inputs.sha256"
python3.11 -B "$r/check.py" | diff -u "$r/check.txt" -
python3.11 -B "$r/check.py" --lean
```

- The [independent checks](check.txt) exercised the [Python search](../../t/theory/cut_order.py) with every reply function on all banks of up to three rows from nine coefficient pairs and five quarter-grid parameters. Of 30,875 cases, 7,880 were exact along their own path, including 3,780 with errors elsewhere. All 7,880 agreed with the direct run. One request per cut on a separate 64-row bank gave 63 paths of length six and two of length seven.
- With Python 3.11.15 the [verifier](../../t/cutorder/verify.py) built all nine modules serially from fresh sources using `lake --no-cache --wfail build`. Kernel replay passed for each module. The 40 public theorem reports and both additional proofs used at most `propext`, `Classical.choice` and `Quot.sound`. The [saved replay](../../t/cutorder/verification.txt) matched. All 6,827 rational requests agreed with the Python order, orientations after reindexing by rank, output mask and sequential probes. The supplied 129 requests on 64 rows gave 125 six-probe and four seven-probe paths.

## Scope for T

A fixed checkpoint, fixed gradient metric and a query interpolating two losses with an externally chosen weight give affine scores after subtracting fixed cutoffs. That reduction is a written step. A reusable permutation and direction bits then certify every strict decision while saving at least $n-\lceil\log_2(n+1)\rceil$ exact row evaluations per request compared with a full scan. Setup can require two endpoint contractions per row plus sorting. Output writes, bit packing, runtime, numerical error, changing checkpoints, lower bounds and other round schedules are outside this review. A useful follow-up is to count how many requests repay setup and output costs against caching numerical roots.
