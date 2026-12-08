# Independent review of the total-weight grant

I reproduced both endpoint receipts from the initial source and checked the corrected reader. The base checkout was `2e303809e9fbe9b1aa55c6bdba654558aacabc8d`; the newer helpers in that checkout have their own hashes below. Independent integer BF16 dots and 160-bit directed MPFR exponentials verified all 32,608 unshifted four-head region totals against the native archive. Exact dyadic ranking and cutting recovered every region count. Each paid subset contained the full native pivot. Positive unshifted regional sums upper-bound every contained row, so the strict test against the paid pivot lower endpoint proves the full pivot, including under inflation. The table, tail and pivot must use the same known scale.

The retained exact keys supply a directed interval for their ordinary total including the tail. The actual FP32 numerator residual, Bennett event, and the worst distance to the sampled-normalizer endpoints give a numerator-error upper bound. Testing both retained-mass endpoints suffices by concavity of the tolerance times the square root minus that residual bound. Each accepted omitted mass fits the direct original-norm transfer or the retained-RMS Cauchy transfer. Both apply to the actual FP32 estimator. The revised precheck clips the statistical energy lower bound at the deterministic upper `D_hi V_ret²`, with the tail included in the norm cap. Then the maximum direct allowance is at most `0.05 D_hi V_ret/V_pool`, and the Cauchy allowance is at most `0.05² D_lo`. Without clipping, a positive-probability overhit tape passed the old numerical allowance after its precheck rejected. The scalar BF16 fixture below reproduces the issue. Downward publication of the allowance corrects 84 reported last-bit roundings.

For a fixed input, mask, and head, the retained schedule spends 0.004 base plus at most 0.036 bonus across 161 levels. At each fixed level, omitted lights have Bernoulli hits and heavies always contribute their full weight. The ordinary upper bound thus gives the zero-exposed-minimum Chernoff bound. The implementation uses the lower threshold in the intensity, the upper threshold to recover HT mass, and floors the outward dimensionless bound for count. The actual missed pool HT fraction uses a lower bound on retrieved pool HT. Spending 0.01 over the whole grid covers adaptive selection of the attained level. The resulting per-head probability of a false sparse word or omission certificate is at most 0.05 with iid ideal marks and valid numerical enclosures. This is an unconditional false-issuance statement for a fixed policy; the 0.01 is a failure budget. Ignored sibling and ancestor states can be marginalized, and a conditional-on-retained-observations claim additionally requires local mark delivery independent of omitted rows. The fixed BLAKE2b archive gives reproducible sample membership. Comparing masks afterwards gives no joint guarantee across masks.

| Quantity | Offset 0 | Offset 383 |
| --- | ---: | ---: |
| Four-head sparse issuances / variants | 21/36 | 22/36 |
| Last tested passing multiplier at split K budget | 2 | 4 |
| Last tested passing multiplier at signed K budget | 3 | 8 |
| One-percent-cut K + V at unit slack | 3,719,680 B | 1,227,264 B |
| Saving against split K + V | 38,528 B | 2,288,512 B |
| Dense completion K including grant | 16,792,832 B | 16,891,648 B |
| Dense completion V | 16,662,784 B | 16,760,832 B |

The independent tape and original tensors reproduced all 43 sparse group output hashes, paid V unions and missed counts. The 172 issued head cases have observed RMS errors 0.1474–0.9277%. There are 132 cases with nonzero misses and three with heavy misses. At offset 0 on head 0, the one-percent cut at 2× stops at 71, missing 3,947 accepted rows including 1,285 heavies. It loses 0.027251 HT against a cap of 0.056138. Every issued head met both its HT and count caps on this tape. Adding the common 128 B norm line leaves the price margins above unchanged. The split-K-budget policy at unit slack spends 48,256 B and 128 B more than split once its V reads are included. The other 29 variants complete the full raw K and V scans under in-call retention. Dense output is cached between diagnostic arms and charged in full for each deficient arm.

The profile names describe cuts in the granted tables. A retained region with upper 200 and true mass 1, an omitted region with true and upper mass 1/2, and a unit tail give a granted ratio below 1% with true omission 20%. The repaired reader separately reports the valid ceiling `B/(B+D_lo)`. For the one-percent profile at 1× those ceilings stay below 0.999224% and 0.999399% at the respective endpoints. The full table grant costs 130,048 and 130,816 B to read. Computing it here uses every native pool key. Four binary64 totals per 16 growing rows still cost linear work and bytes. This supports a two-endpoint grant sensitivity result. A paid append-only summary, its publication cost, broader p95, and native latency remain open.

Independent MPFR weight intervals and exact integer numerator and energy bounds recover both dense fallback output hashes. They bound the worst observed dense FP32 error by 1.303 × 10⁻⁸ and 1.983 × 10⁻⁸ of original weighted RMS. Every independently bounded dense head lies below its reported directed ceiling. The corrected source reproduced the two v2 receipts byte for byte, including the tighter energy clipping.

## Reproduction and pins

Run from the repository root with assertion-enabled Python 3.12.10, NumPy 2.5.5, mpmath and one BLAS thread. `PACKET` is the parent approximate packet, `OUT` a writable scratch directory, and `ARCHIVE` the authenticated PG-19 64K layer-17 NPZ. The independent program can use the unchanged upper-cap helper from the corrected source when it reads the initial receipts. The build flags use the Homebrew MPFR installation on Apple Silicon.

```sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
rtk proxy cp "$PACKET/review/"*.py "$PACKET/review/"*.c "$PACKET/review/replay-0.json" "$PACKET/review/replay-383.json" "$OUT/"
rtk proxy cp "$PACKET/approximate_slack.py" "$OUT/candidate-pinned.py"
rtk proxy "$PYTHON" -B "$PACKET/approximate_slack.py" "$PWD" "$ARCHIVE" "$OUT/corrected-0.json" --offset 0
rtk proxy "$PYTHON" -B "$PACKET/approximate_slack.py" "$PWD" "$ARCHIVE" "$OUT/corrected-383.json" --offset 383
rtk proxy cmp "$PACKET/approximate-0.json" "$OUT/corrected-0.json"
rtk proxy cmp "$PACKET/approximate-383.json" "$OUT/corrected-383.json"
rtk proxy cc -O2 -I/opt/homebrew/include -L/opt/homebrew/lib -dynamiclib "$OUT/signed_weight.c" -lmpfr -lgmp -o "$OUT/weights.dylib"
rtk proxy "$PYTHON" -B "$OUT/independent_checks.py" "$ARCHIVE"
rtk proxy "$PYTHON" -B "$OUT/boundary.py"
rtk proxy "$PYTHON" -B "$OUT/corrected_check.py" "$ARCHIVE"
```

| Object | SHA-256 |
| --- | --- |
| Archive | `539513c095e67b09f93d491e54ae78cad258966fd43eecc6d3a289ef64753495` |
| Initial protocol | `4b20d6d172800699f5d1553dbf459970648e7dcb6a1670ab47fa2fda9c0bb79a` |
| Initial source | `ff2bb6ae0ee9b9abe175e1e8f6bc12f5df9900a24fcd1f150135d7b9d679c649` |
| Corrected source | `d22ee3b73525d65014562ad7fa9e7a243b5cf50ee0bec524422ad245adc8c0da` |
| Initial receipts 0 / 383 | `a253768d640a35da0ede064be16ecf32f61c6483b5a62e642d8fdbac7053dd71` / `fc8a240c73c83057d085d17d0c2eafd9ea0156febeb7634afa16595b00de9eaa` |
| Corrected receipts 0 / 383 | `aa0a03e97181ce8fd1438de681e2ca8ba898a4f7949d9f51ccce8e6179cf0176` / `5473b7be657a3caa851b8043bd119f4548e15cafeecba51751e0fc75386166c8` |
| Gate / sampled word emitter | `a55ebdd8dc567d1a340be9722375a44e032b9dfa649977683e255bd4e11c4e4b` / `e19eb22e98d36443f24e72e77e08751867768f64eaa13a9fec0e88a8bd4416c7` |
| BF16 interval library | `982a33387972c98d1aff4d1bd6744f6d94d6d38594d53945f053b5e2997e3f5c` |
| Independent checker / signed MPFR helper | `b099e5483e85e77d0519d9e00dc0a1cb5f4b3e8b786206667a30d7f57bc4b072` / `fa2bfed00750a802ec4c13c893a0234065aafe2afef30c7aeb2ea6b5baf47945` |
| Shared independent dense helpers | `c372d6fc8100122d29a87a9dedc0f55306ce08acd0661f3124839abcd5c3b2a5` |
| Independent receipt / boundary program | `24893a8788b7c22ccf4e8ac982477e1720cb009e56ea90ef4c67a3b3bb5775f4` / `6d9f8d80360406fe2c7d67186706c28b3495b18287e8b8c1ecd7b9ff0cf3043f` |
| Corrected receipt and dense output checker | `6b97061188d3789bb50acabbc00d7fe8c4da2f4c6dd97271d9eb6febbb395876` |
