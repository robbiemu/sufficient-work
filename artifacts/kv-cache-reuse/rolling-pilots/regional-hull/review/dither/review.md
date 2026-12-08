# Independent review of the dithered complement reader

The paid reader issued all eight FP32 vectors on the two archived SmolLM3 PG-19 calls. Rebuilding the vectors from the original keys, values, and Li marks reproduces both group hashes. The maximum error in original weighted RMS was below 0.375593% cold and 0.574526% at the final seal. Under the fixed-seed replay's cache-line accounting the query saved 221,440 B and 260,736 B against split. Each endpoint scanned 59,024 packed records. [Independent reconstruction](verify.py) · [Results](verified.json)

## Probability and rounding

Fix the input, complement, and paid pivot independently of the rounding digits. For a nonempty complement let `λ_i=exp(s_i)/D` and `r=z‖√v λ‖₂`. The weighted lower-tail Chernoff bound gives `Σ λ_i(s_i−x_i) ≤ r` except with probability δ. The displacement parallel to `√v λ` with length z reaches exactly this upper in weighted logit units. Jensen then lower-bounds the displaced observable exponential sum by D. Each coordinate of that displacement lies between 0 and z. Bounding its linear exponential term by Cauchy and its higher-order terms by their value at z times squared relative displacement gives the stated sum, spread, and largest remainder. Zero variance gives the direct sum bound. An empty complement has zero mass. A separate one-row Chernoff test on the fixed true maximizer proves the largest-individual cap.

For N=65,536, grid phase residue ρ and uniform digit u, the coordinate error about the snapped point is `Δ(N−1−2((ρ+u) mod N))/(2N)`. This is a permutation of the centered grid for every fixed ρ. Its midpoints are conditional means of a continuous uniform draw. Its MGF is therefore bounded by the continuous uniform MGF, and `sinh(x)/x ≤ exp(x²/6)` gives variance proxy Δ²/12. Independent coordinates add variances after multiplying by the signed query coefficients and dividing by √128. The true projected coordinate exceeds its snapped point by less than Δ/N. The absolute correction for this gap and the signed native-rail correction for query reconstruction give the required upper score. Zero-span rails give exact decode.

With one row the three terms sum to `a exp(z√v)`. Keeping rows based on their rounding errors changes the conclusion. For 100 selected negative observations of independent ±1 logit errors on unit weights, the formula with δ=1/800 gives 62.770920 against true mass 100. A lookup that removes additional paid rows can start from a previously certified fixed region and subtract their exact lower mass on the original good event.

The combined false-issuance allowance is 0.05 **per fixed input, head, and policy**. It spends 1/800 each for total mass and the maximum, 1/25 on the retained word, and 3/400 over the entire 161-level omitted HT/count grid. Conditioning on the dither fixes the upper used with the independent Li marks. The acquired-level decisions require valid adjacent-word mark enclosures. The archived Philox dither and BLAKE2b marks witness pointwise outcomes. Choosing a policy after inspecting those outcomes, or choosing a future native query in response to the reused seed, requires additional justification for a probability claim.

## Native and cost checks

Independent calibration used the five listed external query histories, RULER 64K key widths, and the model configuration authenticated by the PG-19 manifest. Undoing RoPE at the recorded external positions and applying it at 65,088 and 65,471 reproduced the basis, integer widths, and phased anchor hashes. Ranking original K against those fixed anchors reproduced both 6,000-ID lists and all six 12-ID append lists. The 384 newest rows were purchased at seal.

For each successful query the review unpacked all 7,555,072 coordinate codes. It reconstructed each centered error exactly as a dyadic number, tested all 236,096 signed logit endpoints with integer inequalities, and checked the corresponding exponentials using directed 160-bit MPFR. Exact dyadic sums check the two moments, individual cap, and nonlinear remainder against the published components. A separately generated original Li tape matched its archived hash. Original MPFR weights and the stopped tape verified the ordinary mass, heavy status, missed HT/count, sampled V union, and FP32 word hashes together. Independent 100-digit Chernoff calculations checked the HT, count, and fraction ceilings. Full original integer numerator and energy enclosures verified the reported word errors.

| Quantity | Cold | Final seal |
| --- | ---: | ---: |
| Four per-head stops | 54, 45, 32, 44 | 33, 41, 33, 47 |
| Original missed sample rows | 377, 21, 3, 26 | 3, 20, 1, 21 |
| Original missed heavy rows | 0, 0, 0, 0 | 0, 0, 0, 0 |
| Head index with a statistical no-heavy-omission certificate | 2 | 2 |
| Purchased V rows including the tail | 1,945 | 460 |
| Purchased K / V bytes | 3,038,848 / 497,920 | 3,137,280 / 117,760 |
| Dithered pages with an unselected row | 506 | 508 |
| Used / generated uint16 dither digits | 7,555,072 / 8,290,304 | 7,555,072 / 8,323,072 |

Head indices start at zero. Both comparators also purchase a 128 B norm record. Cold metadata writes are 2,687,104 B including the persistent row-zero anchor scores. Each seal writes 6,272 B, and reads the prior 512 B native rails and 128 B anchor line. The common V-norm pass and line are separate. A cold writer can reload 41,088 B of basis, widths, and anchors.

The 16-bit digits have to be shared for this subtractive decoder. Supplying just the addressed ideal iid tape from memory adds 15,110,144 B per successful query, exceeding the reported joint margin. A memory fetch for every generated page digit adds 16,580,608 B cold and 16,646,144 B at seal. The small fixed-seed generator reproduces the measured words. The ideal-law confidence bound with the smaller byte bill relies on access to shared public randomness outside those charged transfers.

## Corrected boundaries and next question

The initial sparse gate asserted when retained energy was unknown. Its dense fallback also asserted on all-zero original V. In a three-row BF16 fixture, q has unit coordinates, the keys are 0, −64e₁, 0, row 1 is omitted, and a valid ordinary cap is 0.004. With V=e₁ only on the omitted row the corrected sparse gate abstains and the dense original-RMS ceiling is 4.114×10⁻¹². With all V zero the corrected fallback proves the exact zero absolute inequality. Each costs 896/768/128 B for K/V/norm including the attempted setup. The separate common-dot 2¹⁰⁰ fixture certifies the correct first FP32 coordinate 0.613714695. Turning off the three recent raw runs takes dense completion at seal. Doubling the cold mass bound exhausts the grid and charges the original remaining K and V. Both native fallback hashes match an independent dense reconstruction. [Small fixture](boundary.py)

The weighted theorem transfers to a sublinear producer that certifies the three observable aggregates on a fixed complement. A maximum-weight certificate also needs its own upper. Equal packed codes can decode differently under the current subtractive dither. With L=y=0 and Δ=1 the code is always zero, while the two endpoint digits give decoded values ±65535/131072. A finite reconstruction dictionary with writer-only independent unbiased rounding could admit histograms, subject to charging dictionary size, page parameters, and word-gate reads. Establishing a practical sublinear total and its native latency remains open.

## Reproduction

Use the pinned evidence worktree at `2e303809e9fbe9b1aa55c6bdba654558aacabc8d`, its existing checked interval and gate helpers, the authenticated layer-17 raw archives, and the reference Python 3.12.10 / NumPy 2.5.5. Run from the repository root. Set `CFG` to the authenticated config. Set `REVIEW` to this review's directory, `PACKET` to the candidate directory, `RAW` to authenticated raw/smollm3, and `OUT` to a fresh scratch directory. The exact native views of the query and value bounds come from the independent prior dense helper.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
export K_SMOLLM3_CONFIG="$CFG"
HELPERS=artifacts/kv-cache-reuse/rolling-pilots/bound-slack/approximate/review
rtk proxy cp "$REVIEW/verify.py" "$REVIEW/dense_support.py" "$OUT/"
rtk proxy cc -O2 -I/opt/homebrew/include -L/opt/homebrew/lib -dynamiclib "$HELPERS/signed_weight.c" -lmpfr -lgmp -o "$OUT/weights.dylib"
rtk proxy "$PYTHON" -B "$OUT/verify.py" "$PWD" "$RAW" "$PACKET" "$OUT/verified.json" --paid-name paid-final.json --boundary-name recent-boundary-final.json
rtk proxy "$PYTHON" -B "$REVIEW/boundary.py" "$PWD" "$PACKET/dither_mass.py"
~~~

| Object | SHA-256 |
| --- | --- |
| Initial protocol | `81918ec67b46d141bb02d1f2729f050ac5f580fbec4c909c41270d4763182dc9` |
| Initial source | `bba9aebbfb852cc409911af9c7e88c078278e3c144bb3071e67381a7ceed57b3` |
| Checked source | `8953fb4f5dc6fad66ba2ef93c623aaaba16c563ae03350a19fdb2fc1a63d11ca` |
| Checked paid / recent-boundary receipts | `3c636a8032c9633874e7246970a21cb8a17897b0bdca6081ce12abb914fad5c8` / `4e970f7b8b173962901e5afa8a03bf0ea643ddb84d4d443c435fe6af26e8c66c` |
| Checked boundary receipts | `3e239fea76671fa852ba9dcb6d20f8222a5c347a178aac55c73fb46f9387ff26` |
| Original native archive | `539513c095e67b09f93d491e54ae78cad258966fd43eecc6d3a289ef64753495` |
| Independent verification / receipt | `e94ad9c350a7f79efd76414fe8788e9ff04309969612e88d15a28e584c32a1e9` / `99dfb8e4891bd8cd0afca05dbd82b59f90d785e4a638071e9ed6504fa77baa53` |
| Boundary fixture | `34f2b7521e18fe7a672663b14042e8ebeb8d93bf32217ec30fe9f7ce5552e9ce` |
| Original-population helper / signed MPFR helper | `c372d6fc8100122d29a87a9dedc0f55306ce08acd0661f3124839abcd5c3b2a5` / `fa2bfed00750a802ec4c13c893a0234065aafe2afef30c7aeb2ea6b5baf47945` |
