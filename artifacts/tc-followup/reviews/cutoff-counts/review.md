# Cutoff and progressive count audit

**Reproduced after two table corrections.** This internal Codex review covers the numerical evidence for [T](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md). The original cutoff and progressive manifest digests were `0457df0d9a157ecb3bb7d6d684c8bff4dfc81fdbcac112a3259d152314bad941` and `cecce3827f264be65f47ac607a59e803eba5d6d150e6face6f74d32154d5c930`. [Inputs](inputs.sha256) pin the corrected manifests and both earlier tables. The scripts and serialized results stayed unchanged.

* [Deferred key lines](../../cutoff-first/README.md#acquisition-and-reuse) copied the warm 360,750 visits. The [corrected charge](../../cutoff/README.md#acquisition-and-reuse) is 276,480 projected plus 3,397 full passes at six blocks and 6,332 at twelve, totaling **372,846**. Of 9,729 full passes, 1,960 installed new records.
* [Hindsight](../../progressive-first/README.md#which-strategy-saves-work) listed 6,016 comparisons. On `openbook5-letter`, restart costs in depth order are 384, 448, 386, 426, 484, 542 and 384. The tie goes to depth zero, which still requires 64 comparisons. Ten such panels bring the [total](../../progressive/README.md#which-strategy-saves-work) to **6,656**. Neither correction changes full evaluations.

## Checks and scope

[Independent reconstruction](paths.py) read the packed Grams by group name and rebuilt all 15 query subsets. Integer tests checked the full scores and all 2,856,960 no-record decisions. For angle fields I used trigonometric extrema and a separate dynamic program over feasible chords between interval endpoints. All tested limits cleared the thresholds by more than $10^{-10}$ in this numerical comparison. The original integer enclosures supply the certificates. [Additional exact checks](witness.py) reused the study's routines to verify positive definiteness of all 848 successive stage Grams and strict witnesses for all 295,849 continuations among 391,554 current-field checks. The original ledger required strict witnesses for all 286,990 continuations with all fields.

[Individual charges](counts.py) matched both detailed reports and all 30 numerical README rows. The [controls](../../progressive/controls.txt) matched, including equality, missing reports and narrow-cell fallback. At the fixed 90% suffix, three supplied bits settled 460 positives and 3,140 negatives on the 64 primary first queries. The other 496 needed completion.

At a strict quarter the no-record scan across all 104 first queries certified 5,576 negatives early and completed 912 positives plus 168 negatives. Skipping impossible exits left 10,348 comparisons from 33,772 visits including heads. The same requests at zero saved nothing. [Candidate block counts](counts.txt) were 28,196 with continuation, 50,464 with restart and 47,616 direct. Add 744 validation blocks to each.

On the first query of `openbook5-letter`, ID 2 has $16(\max(a,0)^2+vd)/(Qd)$ about 3.366 at depth one and 0.500 at depth two. Only the latter permits rejection. This saves four blocks on a continuing tape even though no common depth beats direct on restart cost for this panel.

The first-query all-field result of 154 full rows assumes 142,848 bits already installed. Across 15 calls the cold policy paid 6,656 initially and 3,027 later, with 315,972 resumed or 725,566 restarted visits against 714,240 direct. Query work adds 23,808 blocks, or 2,976 with four shared queries. A known request list can instead store 15 answers per row after one pass.

This supports T's conditional count under ordered disjoint blocks, exact saved arithmetic and the specified retained information. The replay itself reads all scores. It establishes no elapsed-time saving, network precision guarantee, optimality with extra history or downstream benefit. I did not run Lean, time a model or audit the general proofs.

## Reproduce

Run from the repository root with Python 3.11.15 and NumPy 2.3.5. The numerical replays matched byte for byte.

~~~sh
set -eo pipefail
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 ARROW_NUM_THREADS=1
x=artifacts/tc-followup
r="$x/reviews/cutoff-counts"
d="$x/cutoff"
p="$x/progressive"
shasum -a 256 -c "$r/inputs.sha256"
for dir in "$d" "$p"
do
  shasum -a 256 -c "$dir/inputs.sha256"
  (cd "$dir" && shasum -a 256 -c SHA256SUMS)
done
(cd "$d/lean" && shasum -a 256 -c SHA256SUMS)
(cd "$r" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$d/bank.py" | cmp - "$d/split.txt"
python3.11 -B "$d/run.py" --raw | cmp - <(gzip -dc "$d/masks.json.gz")
python3.11 -B "$d/summary.py" | cmp - "$d/counts.txt"
python3.11 -B "$p/controls.py" | cmp - "$p/controls.txt"
python3.11 -B "$p/replay.py" --raw | cmp - <(gzip -dc "$p/paths.json.gz")
python3.11 -B "$p/report.py" | cmp - "$p/counts.txt"
python3.11 -B "$p/tables.py" | cmp - "$p/tables.txt"
for test in paths witness counts
do
  python3.11 -B "$r/$test.py" | cmp - "$r/$test.txt"
done
~~~
