# Common-rate clock profiles on the first-entry decoder panel

All 256 six-head calls use the hashed seventh-panel inputs and frozen
first-entry stop levels at revision
`cd2a99f71a3226c7a119c3f5137653f484e9cf67`. The recomputed union of
sampled rows matches the signed reader's SHA-256 on every call and arm.
The two workloads each contain 128 calls from four prompts, two layers, two
groups and eight offsets. Rank 7 supplies the paired fifth percentile and
rank 122 the 95th. Calls within a prompt are correlated.

The chronological forest uses maximal aligned dyadic roots and eight-row
leaves. Each profile is fixed before the current call's marks. For every
region the screen grants the exact current-score coefficient
\(C_{Rh}=\max_{i\in R} w_{ih}/v_i\). A best-first heap finds the
exact pool-and-window maximum, caching each exact leaf across all six
heads. At the frozen terminal levels the screen computes the original
weighted-clock minima from the same frozen per-row uniforms. Monotonicity
of a head's requests makes the union of their terminal envelopes equal to
the union over all earlier requests. The program checks that every hit
passes its leaf filter and all triggered descendants pass their ancestors.
It counts roots and both children of every distinct internal split by
either the pivot search or perturbation search.

The raw selective bill charges 256 bytes for each distinct pivot or
candidate key and every exact tail key. The alternative whole-leaf
bill opens all eight key rows whenever a leaf is reached by the pivot
or passes the weighted-clock test. Each arm produces the same sampled
values. The comparison subtracts this raw key bill from the matched
signed reader's charged key bytes. A positive difference is the budget
available to fund the granted caps, rates, their construction, and other
state or temporary traffic. The output guarantee applies to the original
first-entry estimator under its ideal-mark assumptions.

## What varies across profiles

* `flat` uses implicit unit row rates. Exact regional ratio caps reduce
  to ordinary live per-head maxima.
* `current_root` uses each dyadic root's single-region mass-optimal
  profile, computed from all current scores, and shares those rates at
  every descendant.
* `current_tree` approximates the simultaneous all-region optimum with
  40 fixed iterations of the operator in [the proof](proof.md).
  The lower and upper bounds on optimal distortion per call can have
  different gaps; their respective per-workload p95 values are reported.
* `cold_tree` uses the first query's fitted tree profile and keeps it
  fixed. For rows newly joining the sealed pool at a subsequent offset,
  it appends rates fitted on the new block under the first query, retaining
  the original rates. Each new block normalizes on its own dyadic roots.
  Even this arm grants the best current-query ratio cap at every node.
* The sparse tap starts at uniform integer rates of 256. It uses only
  exact scores of the raw pivot and candidate rows its own previous call
  read, with new pool rows starting at the uniform rate. For each head its
  already available denominator estimate equals exact window mass plus
  \(\sum_{i\ {\rm sampled}}\max(w_{ih},\tau_h)\). An exact row receives
  \(\max(1,\mathrm{round}(256n\max_h w_{ih}/\widehat D_h))\) after the
  call, and all other rates persist. The eight replayed offsets update
  the profile in chronological order. No observations from intervening
  unmeasured calls enter the state.

The sparse tap stores one uint32 rate per row and aligned per-level arrays
of 16-byte records containing uint64 additive sums and uint32 maxima.
The first query uses implicit uniform rates, then publishes the complete
backing. Later appends initialize new row and node records, reading a
partially replaced header line and old child summaries as required.
For each subsequent query the ledger reads 128-byte lines containing
reached member rates or visited headers. After the query it writes
only lines with a changed rate, sum or maximum. Every partially
updated line was already reached during that query. The final call
also pays to maintain state for another call. Cap generation, exact
arithmetic and query scratch still have their own costs.

## Paired margins

Each entry is the fifth percentile of signed-reader key bytes minus the
indicated arm's key charges, divided by that call's number of pool rows.

| Arm and charges | PG-19, B/row | RULER, B/row |
| --- | ---: | ---: |
| Uniform, raw selected rows | −18.24 | −0.75 |
| Live root, raw selected rows | 58.93 | 61.81 |
| Live tree fit, raw selected rows | 54.44 | 54.74 |
| Frozen first query, raw selected rows | −12.42 | −10.28 |
| Sparse tap, raw selected rows | −24.70 | −18.13 |
| Sparse tap, raw selected rows plus state writes | −32.71 | −26.13 |
| Sparse tap, raw selected rows plus all state transfers | −40.71 | −34.13 |
| Live root, raw whole leaves | −63.40 | −54.24 |
| Live root with sum-only traversal and pivot, raw selected rows | 58.93 | 61.80 |
| Live root with sum-only traversal and pivot, raw whole leaves | −77.84 | −69.67 |

The live root oracle uses p95 22.36% of dense raw K on PG-19 and
19.81% on RULER with row refinement. It beats the tree-fitted raw
bill on 128 and 123 calls respectively. The numerical p95 bounds for
optimal simultaneous distortion are 12.83769464–12.83769486 and
13.05214073–13.05214142. Root-only rates have much larger worst-node
distortions. The workload p95 upper ratios for those actual rates exceed
280,000 and 243,000. The result motivates a cap and state cost test for a
query-adaptive source of rates that has sufficient coverage on unreached
rows. It supplies neither an indexed implementation of the live oracle nor
a growing-length scaling result.

With sum-only nodes, p95 visited header counts for the live root rise from
7,598 to 7,838 on PG-19 and 7,255 to 7,566 on RULER. Computing new cap
values for the query remains the material missing cost in both profiles.

## Reproduction

Use the seventh operands bound by the manifest at
`artifacts/rekv-engineering/panel/pins/manifest.json`. Use Python 3.12.10 and NumPy 2.5.5 for the three array replays. Set REPO to the checkout, CAPTURES to the pinned seventh captures, PYTHON to the replay environment and OUT to a scratch output directory. [Native capture instructions](../../rekv-engineering/README.md) · [Independent review](review/README.md)

~~~sh
packet="$REPO/artifacts/kv-lazy-tree/mass-only"
rtk proxy mkdir -p "$OUT"
run_profile() {
  rtk proxy env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 "$PYTHON" -B "$@"
}
run_profile "$packet/profile_replay.py" "$REPO" "$CAPTURES" "$OUT/full.json"
run_profile "$packet/profile_replay.py" "$REPO" "$CAPTURES" "$OUT/sum-only.json" --sum-only
run_profile "$packet/sparse_tap.py" "$REPO" "$CAPTURES" "$OUT/sparse.json"
for name in full sum-only sparse; do
  rtk proxy cmp "$OUT/$name.json" "$packet/$name.json"
done
rtk proxy "$PYTHON" -B "$packet/check_boundaries.py"
~~~

The boundary tests without `--lp` use only the standard library.
The optional SciPy HiGHS check was run using Python 3.9.6 and SciPy
1.13.1. The 5,184 rational probability checks, 35 dyadic ring
allocations, and 300 independent linear feasibility checks all pass.
