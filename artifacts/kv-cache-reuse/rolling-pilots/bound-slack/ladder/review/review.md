# Independent audit of the addressed maximum grant ladder

Both six-call receipts reproduced byte for byte with assertions enabled, CPython 3.12.10, NumPy 2.5.5 and single-threaded BLAS. The aligned 128-byte operand-line ledger and the directed FP32 stopping path agree on all 12 SmolLM3 layer-17 group-0 endpoints.

## Lookup and manufacture

At width \(s=16,32,\ldots\), there are \(\lfloor m/s\rfloor\) complete chronological blocks. Each record stores four binary64 caps. Its address is \(32\sum_{t<s}\lfloor m/t\rfloor+32(a/s)\), with the sum taken over the smaller stored widths and \(a\) the block start. Every record lies entirely in one 128-byte line. The 10–12 eight-byte depth offsets fit in one separate directory line.

At the PG-19 64K starting endpoint, \(m=65{,}024\). Width 16 has 4,064 records. The first width-32 record starts at byte 130,048, the first byte of line 1,016. The 8,121 records across depths occupy 259,968 bytes including padding. The traversal acquired 1,165 cap lines, the directory line, and 710,400 bytes of distinct raw key rows including the suffix, for 859,648 bytes. The matched split and signed ledgers charge 3,609,984 and 4,611,840 key bytes. Computing the grants for this input reads 16,646,144 sealed key bytes and writes 260,096 bytes. Adding the 16,640-byte exact suffix alone reaches the 16,662,784-byte full BF16 key scan before any grant traffic. Reusing raw operands between the phases cannot avoid that initial scan.

| History | Offset | Hierarchy lookup K bytes | Split K bytes | Signed K bytes | Full BF16 K scan |
| --- | ---: | ---: | ---: | ---: | ---: |
| PG-19 16K | 0 | 1,099,008 | 1,348,736 | 1,384,960 | 4,079,872 |
| PG-19 16K | 383 | 412,672 | 1,206,784 | 1,299,584 | 4,177,920 |
| PG-19 32K | 0 | 341,376 | 1,833,088 | 2,372,480 | 8,274,176 |
| PG-19 32K | 383 | 495,488 | 2,052,992 | 2,457,728 | 8,372,224 |
| PG-19 64K | 0 | 859,648 | 3,609,984 | 4,611,840 | 16,662,784 |
| PG-19 64K | 383 | 385,280 | 3,418,240 | 4,534,272 | 16,760,832 |
| RULER 16K | 0 | 394,880 | 1,148,672 | 1,260,928 | 4,079,872 |
| RULER 16K | 383 | 579,456 | 1,257,728 | 1,332,992 | 4,177,920 |
| RULER 32K | 0 | 795,904 | 2,047,488 | 2,461,056 | 8,274,176 |
| RULER 32K | 383 | 469,376 | 2,138,368 | 2,482,816 | 8,372,224 |
| RULER 64K | 0 | 645,376 | 3,612,928 | 4,583,808 | 16,662,784 |
| RULER 64K | 383 | 497,920 | 3,488,896 | 4,571,520 | 16,760,832 |

The hierarchy acquires 6,976,384 K bytes in total, compared with 27,163,904 split and 33,353,984 signed bytes. It beats the cheaper comparator on each call by 18.52%–88.73%. The value bill equals the reference on all calls and counts the union of selected value rows and the exact suffix at 256 bytes per row. The query ledger assumes a maintained 128-byte norm line. The diagnostic computes the norm from the entire sealed V prefix before serving, which requires input charges if run for the current query. The cap backing also requires resident chronological raw K rows plus the serialized grant and directory.

These are modeled unique operand-line acquisitions from retained byte streams. The program loads complete NPZ arrays and the accounting counts the rows and serialized lines the query requests. The modeled counts assume retained cap lines, exact K and selected V for the call. There are 5,572–14,107 materialized clock states per call and sampling-frontier peaks of 1,632–4,366 entries. The peaks omit the separate pivot queue. Score, mark, frontier, V, retained cap line, and audit-path storage coexist in the Python prototype. A device implementation would need a workspace and traffic budget for those data and a matched model on the comparators to compare latency.

## Pivot, masks, and certificates

I decoded the BF16 inputs independently to a common exact integer scale, verified a signed 64-bit overflow bound, and took dense integer dot maxima. Every winning pivot was unique and had been acquired. Every serialized cap bounded the true block maximum by an integer squared comparison, including the sign when the score is negative. The pivot queue only discards a region whose cap is strictly below the incumbent lower endpoint. Sampling can tighten a parent cap with a child cap because both enclose the child's scores. Below width 16 the sampler inherits the enclosing leaf cap.

The completed tape hashes equal the physical reference and every materialized minimum matches the complete tape. Independent directed MPFR weight enclosures recovered the hit and heavy sets at all 1,762 reached head-level checks from the exact dot differences and directed grid and mark endpoints. The first entries, stops and terminal transcript hashes matched. For PG-19 64K the emitted word hashes below agree with the frozen original directed receipt and the separate original-estimator comparison, covering 512 words at each endpoint and 151 and 147 head-level checks.

    f3c87a124df54e28af6bb0177cb2204cc20c34cdfb8e939ff46055b96192c979
    75d5cc4210793272aed7f478fa89ff0c33735304f07cc0c43ee63f2b71329e02

The audit independently checked 5,286 logarithmic budget endpoints, 7,048 Poisson inversion endpoints and 1,762 Bennett radii using directed 256-bit MPFR. It checked the exact final scalar comparison at each reached level. At all 48 issuing levels the full original mass and energy computed from outward quantized MPFR weights meet the gate's stated population bounds. An exact signed integer interval reduction of the sampled numerator residual using the actual FP32 output also lies below each gate bound.

The maximum issued bound was 4.994671% of full attention-weighted value RMS. The largest observed error against the dense BF16 operands was 0.927620%. Dense validation observed up to 5.733864% ordinary unopened mass. The K3 settlement criterion calls for a maintained append-only index, an issued ordinary missed-mass bound or exact completion, and a paid p95 comparison with separate append costs. This reader records ordinary unopened mass only after reconstructing the dense operands. Its result establishes the lookup comparison for these endpoints conditional on upper caps supplied before lookup. Grant maintenance and how the result scales across inputs remain open.

The original risk proof conditions on fixed original operands and uses independent ideal uniform row marks. The anchor depends on the original heavy plus suffix mass. Its 161 base spends total 0.005 per head and at most 32 bonus spends total 0.045. The probability of issuing an invalid FP32 vector is at most 0.05 per head and at most 0.20 across the four shared-mark heads by union bound. The discrete BLAKE2b tape is an empirical adapter whose exposed words enclose its own minima. The probability statement requires an oracle with the ideal joint distribution and the predecessor/successor delivery contract. The replay aborts on indeterminate classification, a failed arithmetic precondition, or grid exhaustion. Paid fallback and joint-across-call error remain unmeasured.

## Reproduction

The grant source SHA-256 is ef419c95c6b4c78fbfd61423a06023e3c080ca2309dff2ce5f5feb6a1e1e09a5. The PG-19 and RULER receipt hashes are a1f73cbee454b4651a2bd47e11d6fcabd9cfcac320c1ce6a4854ebbc886afde0 and 698e7b929064b3a6b98b286a70ff95db5428d09f62617ec0ebf7afe697a47e97. Their baseline ledger hashes are 88a6c0b3cfb90be19a8ee1a06f0ee393134be2b655ff6ec682f8fe7e780f8e48 and e97e0a3abc692cd30499e655fd5f74347fce7c229dac330ceb68279fd7cf6d7c. All six NPZ hashes agree with the respective baseline ledger entries.

Run from the research checkout root. Set `LADDER` to the parent `ladder` packet, `RAW` to the verified raw capture directory, `OUT` to a writable scratch directory, and `PYTHON` to the pinned interpreter. The second check needs the MPFR headers and libraries. The flags shown use Apple Silicon Homebrew.

~~~sh
REVIEW=artifacts/kv-cache-reuse/rolling-pilots/directed-sampled-output/review
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
rtk proxy "$PYTHON" -B "$LADDER/hierarchical_grant.py" "$PWD" "$RAW" "$LADDER/ladder-pg19-v2.json" "$OUT/pg19-new.json"
rtk proxy "$PYTHON" -B "$LADDER/hierarchical_grant.py" "$PWD" "$RAW" "$LADDER/ladder-ruler.json" "$OUT/ruler-new.json"
rtk proxy cmp "$OUT/pg19-new.json" "$LADDER/hierarchical-pg19.json"
rtk proxy cmp "$OUT/ruler-new.json" "$LADDER/hierarchical-ruler.json"
rtk proxy cp "$LADDER/review/check.py" "$OUT/check.py"
rtk proxy cc -O2 -I/opt/homebrew/include -L/opt/homebrew/lib -dynamiclib "$REVIEW/weight.c" -lmpfr -lgmp -o "$OUT/weights.dylib"
rtk proxy cc -O2 -I/opt/homebrew/include -L/opt/homebrew/lib -dynamiclib "$REVIEW/scalars.c" -lmpfr -lgmp -o "$OUT/scalars.dylib"
rtk proxy "$PYTHON" -B "$OUT/check.py" "$LADDER" "$RAW" "$LADDER" > "$OUT/independent-again.jsonl"
rtk proxy cmp "$OUT/independent-again.jsonl" "$LADDER/review/independent-mpfr.jsonl"
~~~
