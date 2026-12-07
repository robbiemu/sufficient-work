# Pairing earlier attention stops with paid key retrieval

On the pinned near-32K panel, a sampled row's first exact inclusion level supplies a lower weight for the variance-aware stopping test. A packed BF16 reader recovers the same nested samples with deterministic score intervals and selective exact suffix reads. This packet keeps the proof, the paired replay and the read accounting. [K3 criterion](../../investigation/4a3f1fea-5093-48ff-9bec-50b9d2affce3.md) · [Parent question](../../investigation/6ff60e91-f7a4-4257-ba96-5232ea94e392.md) · [Li's sampler](https://arxiv.org/html/2610.24991v1#S4)

## Stopping at 5% value RMS

Hold each query, its BF16 operands and its shared row draws fixed while comparing methods. Test the same 161 levels (	au_j=2^{-j/4}) with failure probability at most 0.05 per head and call. Dense exact attention is the fallback. The test operates on positive total known weight, as supplied by the nonempty exact window here. An empty pool returns the exact window. [Bennett proof](proof.md) · [First-entry argument](first-entry.md) · [Independent proof and mask audit](stop-audit.md)

| Stop rule | PG-19 sampled pool rows, p95 | RULER sampled pool rows, p95 |
| --- | ---: | ---: |
| Li, original grid | 7,526 | 6,655 |
| Li, every fourth level | 8,460 | 7,499 |
| Bennett, exact light weights | 5,741 | 4,943 |
| Bennett, first-entry lower weights | 5,741 | 5,006 |
| Bennett, zero light lower weights | 6,344 | 5,462 |

There are 128 six-head calls per workload from four prompts, layers 0 and 27, two KV groups and eight fixed offsets. P95 is rank 122 of 128 within each workload. The independent first-entry rule reduced sample counts on all 256 calls, with no fallbacks and maximum observed RMS-scaled errors of 1.130% and 1.255%. The probability guarantee applies to ideal uniforms and exact arithmetic. The NumPy replay tests group decisions and reads, with dense truth supplied for reference. Future serving work needs a finite-precision certificate and measured execution. [Original stops](levels.json) · [Independent first-entry stops](direct-all.json)

## Paid reader

The original and first-entry stops use the same lossless packed key reader and the same permission to skip exact keys for confirmed light rows. Every call pays the aligned directory, high prefixes, exponent escapes, raw pages if any, exact tail, and the union of key refinements for sampling, heavy membership and pivot discovery. A 128-byte exact suffix line covers two rows. The K+V totals add the BF16 values of the sampled union and exact window and one 128-byte transaction for the outward prefix value-norm bound. The bound costs one eight-byte scalar per append-sealed 128-row tile and a running norm update per row. Using the outward field preserved all 3,072 compared head/arm stops. [Packed replay](progressive_first_entry.json.gz) · [Norm-field replay](scope.json) · [Byte audit](bytes-audit.md)

| P95 read measure | PG-19 Li | PG-19 first entry | RULER Li | RULER first entry |
| --- | ---: | ---: | ---: | ---: |
| Keys, share of full BF16 key scan | 65.88% | 63.56% | 66.24% | 64.08% |
| Keys, share of full packed key scan | 82.45% | 79.70% | 82.61% | 79.81% |
| Keys and values, share of dense BF16 K+V | 43.23% | 39.56% | 42.89% | 39.14% |

The first-entry rule reduces paid totals on all 256 matched calls. The p95 of each call's ratio to matched Li is 98.17% on PG-19 and 98.49% on RULER. Fetching whole suffix pages raises p95 key reads to 80.30% and 80.33% of dense BF16 keys, close to the full packed key scan. The key-side excess above the BF16 key floor for the true sampled union and exact window is 136.36 and 136.75 bytes per pool row at p95. All calls exceed Li's modeled fixed overhead of 84 bytes per pool row. Adding that modeled overhead to the first-entry raw K/V sample floor with ideal candidate recovery gives 34.24% and 32.34% of dense K+V at p95. The 84-byte figure includes materialized draw traffic and excludes the exact refinements of Li's implementation. Charging our reader an extra eight bytes per pool row for materialized draws puts its total at 41.12% and 40.70% of dense K+V. These are modeled unique reads. They exclude scratch, transaction replays and time. [Li's accounting](https://arxiv.org/html/2610.24991v1#S4.SS5) · [Paid summary](summarize_paid.py)

The lossless format stores the high and low key planes and exponent data in one exact representation. At seal it derives bit widths, encodes the exponent escapes, packs both planes and writes a directory entry. The full packed scan is the exact-byte control for this format. In a separate arm the chronological four-bit Lloyd code adds 71,936 bytes per 1,024-row seal to the BF16 backing, including the codebook and outward row radii. Each seal sorts its key channels and fits the scalar codebooks with eight Lloyd iterations. With Bennett it needs 81.37% and 80.10% of dense BF16 K using direct row reads, or 126.64% and 127.25% using whole 128-row key tiles. The four-row coordinate box has excessive slack even with exact BF16 endpoints. In the free score-max control the exact maximum of four scores is granted, and two-byte member indices and the unfinished seal are charged. There the Bennett p95 falls to 34.49% and 31.14%. [Pointwise cap replay](joint.json.gz) · [Packed source and seal](https://github.com/robbiemu/sufficient-work/blob/b8cfa9896a969b7dba3adb365ce7827de0de1aee/scripts/replay_kv_progressive_key_mass.py)

## Boundary tests

Even granting each head every value sampled by its group, the p95 worst-head ordinary mass of unread values is 38.29% on PG-19 and 36.62% on RULER. Every call exceeds 5% for at least one head. This is an offline mass calculation from dense scores. The paired reader recovers the exact members of a randomized sample and certifies an output estimate. K3 still requires a deterministic missed-mass bound and the published question still requires a sublinear candidate generator. The packed prefix reads remain linear in context length. [Ordinary mass check](check_scope.py) · [Scope receipt](scope.json) · [Published question](https://arxiv.org/html/2610.24991v1#S7)

**Page summaries as a control variate.** Split each weight \(w=b+r\) with \(0\le b\le w\). Grant the exact per-region base mass, weighted value and weighted squared norms, and apply Li's stop to the residual. At 32 rows the constant floor cuts p95 sample unions to 7,180 and 6,264, but its charged K+V reaches 51.52% and 48.38% of dense. That includes 520 bytes per value summary and ideal pointwise residual maxima. An immediately preceding-query profile with a free oracle floor cuts samples further on the eligible subset, but its six weighted summaries cost more. The screen grants construction and score-cap traffic, so those totals are optimistic for these layouts. [Regional anchor result](../../records/79c84b1d-1025-4105-bc52-f5b7f0628e7a.md) · [Residual replay](residual_stop.py) · [Receipt](residual-stop.json.gz)

**Existing compact guard at RMS scale.** The engineering reader certifies error in units of the largest value norm. Converting by a maintained lower bound on RMS using the smallest visible value norm admits all six heads on 13 of its 64 native-reader calls. Even substitution of the dense weighted RMS admits 23 of 64 with the same issued pressure. The dense-RMS substitution is an offline diagnostic. Stronger RMS lower bounds alone leave the other 41 calls beyond the existing guard's pressure budget. [Engineering reader](https://github.com/robbiemu/sufficient-work/blob/b8cfa9896a969b7dba3adb365ce7827de0de1aee/artifacts/rekv-engineering/README.md) · [Pressure conversion](guard_screen.py) · [Receipt](guard-screen.json)

The next comparison is a smaller first pass over packed key bits with later planes fetched only for ambiguous entry and heavy tests. The current packed reader exceeds the modeled overhead by about 52 bytes per pool row at p95. A revision should measure how much prefix traffic it saves after any additional exact suffix reads. Its all-region pass still needs a separate route to sublinear work.

## Reproduce

Use Python 3.12 with NumPy 2.5.5 and the seventh BF16 capture pinned by revision `b8cfa9896a969b7dba3adb365ce7827de0de1aee`. The proof and reader receipt sources are stored together here. The capture archives themselves can be recreated with the engineering capture wrapper. Set `seventh_bf16` to that directory, and `replay_python` to the Python binary. The shell commands start at the checkout root. [Capture and pinned inputs](https://github.com/robbiemu/sufficient-work/blob/b8cfa9896a969b7dba3adb365ce7827de0de1aee/artifacts/rekv-engineering/README.md#reproduce)

~~~sh
set -o pipefail
bridge_rev=b8cfa9896a969b7dba3adb365ce7827de0de1aee
bridge_tmp=$(rtk proxy mktemp -d)
bridge_src="$PWD/artifacts/kv-bridge"
bridge_prior="$PWD/artifacts/kv-lazy-tree/seventh-leaf-width.json.gz"
rtk proxy git archive "$bridge_rev" scripts \
  artifacts/kv-summary-sprint/replay_li_levels.py \
  artifacts/kv_decoder_exact_exponents_16k.json \
  artifacts/rekv-engineering/panel/pins/manifest.json \
  artifacts/rekv-engineering/panel/results/heldout-native-reader.jsonl.gz \
  | rtk proxy tar -x -C "$bridge_tmp"
bridge_panel="$bridge_tmp/artifacts/rekv-engineering/panel"
bridge_pin="$bridge_panel/pins/manifest.json"
bridge_imports="$bridge_tmp/scripts:$bridge_tmp/artifacts/kv-summary-sprint:$PWD/artifacts/kv-lazy-tree"
bridge_run() {
  rtk proxy env VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
    PYTHONPATH="$bridge_imports" "$replay_python" -B "$@"
}
bridge_run "$bridge_src/replay_stop.py" \
  "$seventh_bf16" "$bridge_pin" "$bridge_prior" "$bridge_tmp/levels.json"
bridge_run "$bridge_src/check_stop.py" \
  "$seventh_bf16" "$bridge_pin" "$bridge_tmp/levels.json"
bridge_run "$bridge_src/direct.py" \
  "$seventh_bf16" "$bridge_pin" "$bridge_tmp/levels.json" "$bridge_tmp/direct-all.json" --all
rtk proxy gzip -dc "$bridge_src/stops_v1.json.gz" > "$bridge_tmp/stops_v1.json"
rtk proxy gzip -dc "$bridge_src/stops_first_entry.json.gz" > "$bridge_tmp/stops_first_entry.json"
bridge_run "$bridge_src/join_first_entry.py" \
  "$bridge_tmp/stops_v1.json" "$bridge_tmp/direct-all.json" "$bridge_tmp/joined-stops.json"
bridge_run "$bridge_src/replay_join.py" \
  "$seventh_bf16" "$bridge_pin" "$bridge_prior" "$bridge_tmp/joint.json.gz" \
  --stops "$bridge_tmp/stops_v1.json" --methods oracle-4 box-4-16 box-4-4 lloyd-4
bridge_run "$bridge_src/replay_lower_join.py" \
  "$seventh_bf16" "$bridge_pin" "$bridge_tmp/levels.json" "$bridge_tmp/first-hit-join.json.gz"
rtk proxy env VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  PYTHONPATH="$bridge_imports" sh -c 'cd "$1" && shift && exec "$@"' bridge \
  "$bridge_tmp" "$replay_python" -B "$bridge_src/replay_progressive_li.py" \
  "$seventh_bf16" "$bridge_pin" "$bridge_prior" "$bridge_tmp/stops_first_entry.json" \
  "$bridge_tmp/progressive_first_entry.json.gz"
bridge_run "$bridge_src/summarize_paid.py"
bridge_run "$bridge_src/check_scope.py" \
  "$seventh_bf16" "$bridge_pin" "$bridge_tmp/levels.json" "$bridge_tmp/direct-all.json" \
  "$bridge_tmp/scope.json"
bridge_run "$bridge_src/residual_stop.py" \
  "$seventh_bf16" "$bridge_pin" "$bridge_prior" "$bridge_tmp/residual-stop.json"
bridge_run "$bridge_src/guard_screen.py" \
  "$seventh_bf16" "$bridge_pin" "$bridge_panel/results/heldout-native-reader.jsonl.gz" \
  "$bridge_tmp/guard-screen.json"
bridge_run "$bridge_src/check_boundary_screens.py" \
  "$bridge_tmp" "$bridge_panel/results/heldout-native-reader.jsonl.gz" \
  "$seventh_bf16" "$bridge_pin" "$bridge_tmp/boundary-audit.json"
rtk proxy mkdir -p "$bridge_tmp/caps"
rtk proxy cp "$bridge_tmp/stops_first_entry.json" \
  "$bridge_tmp/progressive_first_entry.json.gz" "$bridge_tmp/caps/"
rtk proxy env VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  PYTHONPATH="$bridge_imports" sh -c 'cd "$1" && shift && exec "$@"' bridge \
  "$bridge_tmp" "$replay_python" -B "$bridge_src/paid_retrieval_check.py" \
  "$seventh_bf16" "$bridge_pin" "$bridge_tmp"
~~~

The published joint and packed receipts retain their original invocation paths. Compare per-call rows and summaries when repeating them from another directory. The earlier [packed receipt](progressive.json.gz) can be repeated by using `stops_v1.json` instead of `stops_first_entry.json`. The latter differs by the joined entry stages and the provenance fields. For a per-call comparison using the archived number of exact value bytes before the norm-read charge, use [compare_first_entry.py](compare_first_entry.py) and its [receipt](compare_first_entry.json). The Lloyd first-entry variant uses exact weights for the already-read unfinished seal. The packed first-entry variant uses only first-entry weights across the entire pool.

The independent audit identified that the Lloyd error-printing helper used a sampled estimate on a hypothetical fallback. The published helper measures dense output on that branch. All recorded calls had a certified stop, so the numerical rows in the comparison reproduce the reviewed run.
