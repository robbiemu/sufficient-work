# Signed K/V and exact head-mask refresh

The [frozen replay](joint_freeze.py) issues one BF16 output per head from a common set of opened pages. Each 32-row page starts with minimum and maximum BF16 channel values, 7- or 8-bit key codes, 4-bit value codes, and outward residual norms. Verifying the openings uses exact BF16 words.

## Certificate

Use a common pivot from the exact suffix. Let $u^*$ be the exact exponential weights from proxy keys, $u\ge u^*$ their computed upper endpoints, $w$ the weights from the true keys, and $E\ge\lVert u-u^*\rVert_1$. For a matrix $X$, write $M(X)$ for its maximum row norm and $S(X)$ for its operator norm. Upper bounds $d,D$ on the infinity and two norms of the key score residual give

$$
B_0=\min\left((e^d-1)\lVert u\rVert_1,\frac{e^d-1}{d}D\lVert u\rVert_2\right),
\quad B=B_0+E.
$$

The fraction has limit one. Termwise exponential bounds and Cauchy--Schwarz show that $B$ bounds the error in page mass. For true and proxy page values $V,V'$ a numerator error bound is

$$
A=\min(M(V-V')\lVert u\rVert_1,S(V-V')\lVert u\rVert_2)
+\min(M(V)B_0,S(V)(e^d-1)\lVert u\rVert_2)+M(V)E.
$$

The three terms bound the value residual at $u$, the score residual from $u^*$ to $w$, and the computed weight guard. Let $n,z$ be the mixed numerator and mass, $a,b$ the remaining $A,B$ totals with numerical radii, $y$ the represented BF16 output, and $t$ a lower bound on one twentieth of the maximum true value norm. The guard $\lVert n-zy\rVert+a+(\lVert y\rVert+t)b\le tz$ implies $\lVert N_*-Z_*y\rVert\le t(z-b)\le tZ_*$ for the dense numerator and positive mass. It applies to each query head.

The implementation encloses score reduction and exponentials with binary64 intervals and uses upward residual norms. For $G\approx XX^T$ and $H\approx GG^T$ the Frobenius error of each product is bounded using a per-entry dot error and 32-by-32 shape. Taking two square roots supplies an operator norm upper bound. At most $2^{20}$ arithmetic depth with ordinary binary64 accumulation, optional FMA and gradual underflow permits a relative budget of $2^{-28}$ times all signed-update weight magnitudes. Exact suffix and opened weights also include their exponential enclosure widths. Each restricted replay verifies the outward guard on the represented BF16 output. Selected cases check it against the independent integer-dot and Decimal dense enclosure.

## Selection and costs

When a head retires, a page whose winning head remains active has the same maximum. The optimized selector rescans the affected pages and merges their new keys into the stable order. If a head returns, the cached selector reranks all pages. A related prefix optimization can stop checking stale keys as soon as the best possible remaining key falls below the chosen batch boundary. The same optimization applies to fixed plans that predict head retirements from the initial state.

The resident ledger counts sidecar scans, the exact suffix and openings, coefficient and index traffic, ranking work buffers, append, output, and amortized sealing. A separate spill case charges transfers of running state. Unsupported inputs raise in this CPU replay. A deployed implementation needs an exact completion path.

On the first 32-group panel, 7+4 eager re-ranking used 211,509,961 bytes across all queries. Cached refresh used 207,493,475 bytes, with the same 3,535 openings and BF16 outputs. It rescored 3,192 of 21,987 page entries presented at retirements. The deferred exact prefix used 207,321,132 bytes. Its savings over a single fixed policy selected from development were 495,011 bytes. Across both layouts and all 32 queries, none of the adaptive methods beat the per-query minimum of the expanded fixed controls and dense together. That minimum is a hindsight comparison across eligible fixed policies.

## Reproduction

Run from the checkout root. `$fresh` points to the generated-token captures from the [summary sprint](../../kv-summary-sprint/README.md). `$first` points to the first teacher-forced panel rebuilt from the [capture instructions](../README.md).

```sh
evidence=artifacts/rekv-solve/joint
python3 -B "$evidence/sanity.py"
python3 -B "$evidence/refresh_frozen.py" "$fresh" --kb 7 --gr 128
python3 -B "$evidence/refresh_frozen.py" "$first" --holdout --kb 7 --gr 128 --audit --i 10
python3 -B "$evidence/refresh.py" "$first" --holdout --kb 7 --gr 128 --audit --i 8 \
  --modes full/vno3 prefix/vno3 full/v2 prefix/v2 stream/repair1
python3 -B "$evidence/summary.py"
```

Omit `--kb 7 --gr 128` for the 8+4 layout. Saved `s` and `h` receipts refer to generated and first teacher-forced groups. The `sense` and `prefix` receipts add virtual retirement forecasts and give fixed controls the same prefix optimization. The [aggregate receipt](summary.json.gz) can be regenerated from these files alone.
