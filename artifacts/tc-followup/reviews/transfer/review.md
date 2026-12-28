# Transfer of the Kendall pilot

This internal AI review reproduced both [70M](../../selection/results/transfer-70.json) and [160M](../../selection/results/transfer-160.json) summaries byte for byte with the [archived verifier](../../selection/verify_transfer.py). An [independent scalar check](check.py) matched all 96 resident clocks and the decisions in all 34 compressed Gram receipts. The [162 inputs](inputs.sha256) pin the reviewed revision. The comparison supports the [planned](../../plans/transfer.md) ranking measurements on these requests. The [T criterion](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md) still requires deterministic decisions at an individual score cutoff.

## Paired resident requests

Each model repeats eight first-query requests in two rotations using the same saved draws. Releases and faster calls count repetitions. Each baseline total covers the same pairs as its route. [Per-rotation and per-request checks](check.txt)

| Model | Rule | Full seconds | Rule seconds | Full / rule | Faster | Releases | Full candidate evaluations |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 70M | Attention pilot | 108.750 | 97.824 | 1.1117× | 12/16 | 10/16 | 704 |
| 70M | Adaptive | 108.750 | 96.831 | 1.1231× | 13/16 | 10/16 | 704 |
| 160M | Attention pilot | 334.554 | 335.151 | 0.9982× | 7/16 | 0/16 | 1,024 |
| 160M | Adaptive | 334.554 | 326.389 | 1.0250× | 7/16 | 2/16 | 960 |

At 70M both gates selected attention on the same five distinct requests. Adaptive releases took 55.678 seconds against 67.849 for full, while the six refusals took 41.153 against 40.902. At 160M the two runs of `program0` accounted for 7.886 of the 8.165 seconds saved. The 14 refusals took 292.597 against 292.875 and only five were faster. These clocks give little evidence for a general 160M advantage.

For [160M program0](../../selection/transfer/160-program0.json.gz), summing each metric's group Grams gives keys $G_{i,64}/\sqrt{G_{ii}G_{64,64}}$. Enumerating the 496 sampled pairs gives 247, 205 and 15 disagreements with full for head, attention and suffix. The thresholds 25, 40 and 25 select suffix. Its 92 disagreements among 2,016 pairs give $\tau=1-92/1008=0.908730$ and all 16 winners agree. In contrast, `wiki0` has 95 suffix disagreements overall but 29 on the sample, forcing full completion. For 70M `wiki1`, attention passed with 11 sampled disagreements and had 42 overall, yet only 15 winners agreed.

## What the timers cover

The [runner](../../selection/transfer_clock.py) shares the checkpoint, tokenized rows, causal loss, full query, FP64 contractions and candidate-ID tie priority across methods. Direct full contracts the groups for 64 rows and forms only full keys. A gate pays for a [representative fresh shuffle](../../selection/timed.py) and uses the archived permutation. It reuses each of 32 full probes to compute all requested keys, even for depths skipped by early acceptance. Refusals finish the other 32 full rows. Releases finish 32 partial rows with a full forward pass. Attention cuts reverse propagation to the last two blocks and scores readout plus attention and input norms. Suffix uses the last third of blocks plus final norm and readout. Head-only completion saw no timed release. All methods pay for sorting. Each gate also pays for its own decisions.

Full processes candidates in ID order. Gates visit sampled IDs first. Only full and pilot run the SciQ warmup. The code cycles method order and reverses it on repetition. Receipt resumption and missing timestamps prevent independent chronology checks. Forced guard polling before each method, model loading, panel verification, warmup and receipt writing sit outside the timer. Row polling is inside. The saved final-panel acquisition components sum to 247.460 and 855.020 seconds respectively, including 7.851 and 21.478 seconds of explicit audits. Cold initialization and total worker usage cannot be inferred from these components. Timings end at ranking, before update computation.

## Transfer and risk

Each row below covers 16 distinct panels. The first two counts are proxies meeting $\tau\ge0.5$ on the whole panel. The last two count adaptive refusals with and without an eligible proxy. All adaptive releases met the Kendall target.

| Model and query | Attention | Suffix | Adaptive releases | Eligible refusal | None eligible |
| --- | ---: | ---: | --- | ---: | ---: |
| 70M first | 15 | 15 | 12 attention | 3 | 1 |
| 70M mean | 15 | 15 | 13 attention | 2 | 1 |
| 160M first | 5 | 15 | 2 suffix | 13 | 1 |
| 160M mean | 3 | 16 | 1 suffix | 15 | 0 |

Head met the target on zero panels. Mean first-query energy shares for attention and suffix were 91.61% and 92.48% at 70M, then 38.93% and 74.65% at 160M. At 160M the separate suffix-only pilot at cutoff 48 released 9 first-query and 8 mean-query panels. Its resident runtime was unmeasured. The [gate transcript](check.txt) preserves two false exact-membership passes on the same 70M `common0-average` draw. Attention and suffix each shared 15 winners with full, and their 16-insider, 46-outsider clean checks each had pass probability 1/24. These separate gates carry no timing claim.

The [hinge review](../risk/review.md) supplies the finite bound for 505 or more disagreements. Dividing the stored hinge sums by $\binom{64}{32}(r-t)$ at radii 31, 60, 31 and summing gives an adaptive false-assurance bound below 4.812213%. The separate attention pilot uses radius 61 and cutoff 48, giving less than 4.974234%. Both require fixed total orders before a uniform draw without replacement and exact restrictions through scoring and completion. The bounds concern one request. Conditional error after release, simultaneous claims, membership and direction require separate arguments.

## Verification limits and replay

The scalar check verified input metadata against pinned transfer files, tokenizer digest equality, retained index order, draw structure, proxy energies, centered and raw cosines, gates, sampled restrictions, decisions and completed orders. Every common timed key agreed exactly across policies and rotations. Maximum absolute timed key error against the independent Gram replay was below $3\times10^{-15}$. There were no ties. Explicit FP32 gradient comparisons cover just four candidates and all queries on index zero and SciQ. All restricted orders agreed for both query choices. Maximum scaled Gram discrepancies were $4.25\times10^{-8}$ and $4.29\times10^{-8}$ rounded up. These samples give no general numerical envelope. This review used stored evidence only. It did not regenerate inputs, load models, retime requests or verify acquisition chronology.

Run from the repository root with Python 3.11.15 and NumPy 2.3.5. The scalar check uses only the standard library.

```sh
set -e
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
x=artifacts/tc-followup
r="$x/reviews/transfer"
shasum -a 256 -c "$r/inputs.sha256"
(cd "$r" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$r/check.py" | cmp - "$r/check.txt"
python3.11 -B - "$x" <<'PY'
from pathlib import Path
from subprocess import run
from sys import argv, executable
from tempfile import TemporaryDirectory
x = Path(argv[1])
s = x / "selection"
with TemporaryDirectory(dir=x / "reviews/transfer") as out:
    run([executable, "-B", s / "verify_transfer.py", s, out], check=True)
    for name in ("transfer-70.json", "transfer-160.json"):
        assert (Path(out) / name).read_bytes() == (s / "results" / name).read_bytes()
PY
```
