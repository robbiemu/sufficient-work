# Independent ordinary-mass audit

I support the finite [K3 comparison](../../../../../../../investigation/4a3f1fea-5093-48ff-9bec-50b9d2affce3.md) for SmolLM3 layer 17, KV group 0. The [extra pass](../../ordinary.py) starts after issuance and covers every row lacking a native K read, including prefix-only rows. It can read every key. [Li's missed sample weight](https://arxiv.org/html/2610.24991v1#A1.SS9), FP32 error and sublinear discovery are separate claims.

## Why the check works

Fix a head. Let $x>0$ and $y\ge0$ lower-bound mass on the initial and additional raw sets. The origin contributes one. The binary64 price rounds $39T/x$ up, with $T=2^{40}$. Nearest rounding and gradual underflow make the successor of a rounded price-times-cap product an upper bound. Every accepted tick cost $c$ thus covers weight at most $cx/(39T)$, even after minimizing across valid depths. The sentinel $T+1$ cannot pass.

Each of $N$ outstanding rows can retire cheaply only once at cost at most $\lfloor(T-1)/N\rfloor$ per head. The final stable prefix fits all four remaining budgets, including equality. Even $2^{20}$ sentinels sum below $2^{61}$. Larger pools take a full read if the initial gate fails. The omitted rows partition by chronological node. Summing their charges gives a disjoint cover with per-head total $t<T$, so

\[
 U=xt/(39T),\qquad
 \frac{D_{\rm unread}}{D}\le\frac{U}{x+y+U}
 \le\frac{T-1}{40T-1}.
\]

Even rounded up this is below $1/40$. The code checks the rendered word against the exact rational. This is simultaneous and deterministic on valid outward endpoints.

## Reconstruction

The [audit](audit.py) decoded the two PG-19 64K interiors from BF16 fields. Checked integer dots, an integer square-root enclosure and widened 46-digit [Decimal exponentials](https://docs.python.org/3.12/library/decimal.html#decimal.Decimal.exp) reproduced all eight MPFR mass observations. I checked the caps used in refinement, reconstructed the scalar tick decisions, traced the actual backing gathers and matched both frozen primary logs. The [command-line replay](../../mass_walk.py) reproduced the detailed mass files byte for byte with unchanged outputs, source bits and V requests.

| Seal | Without native K | Of those, first prefix decoded | Whole nodes untouched | Cumulative K bytes | Largest cap | Largest observed upper |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 127 | 60,221 | 56,927 | 410 | 5,123,072 | 2.379684% | 0.879633% |
| 255 | 61,997 | 61,981 | 2 | 4,928,768 | 2.421585% | 0.738948% |

An untouched node has no raw K or prefix purchases. The sink opens node zero. The cumulative bill includes the index and assumes retention through the extra pass. Local arrays and CPU cache traffic are outside this model.

## Full histories

I matched the output hashes, stops, source bits and K bills across 3,456 paired records and checked the 36 detailed mass checkpoints. The original-key Decimal check covers the two interiors. Nearest-rank p95 in bytes includes cold calls and dense exits. The sensitivity adds the 128 B norm and source bits rounded to 128 B lines per call.

| Length | PG-19 p95 K | RULER p95 K | Nested p95 K | Dense p95 K |
| ---: | ---: | ---: | ---: | ---: |
| 16K | 2,265,472 | 2,387,456 | 2,379,136 | 4,173,056 |
| 32K | 3,621,760 | 3,423,104 | 3,343,104 | 8,367,360 |
| 64K | 6,126,720 | 5,738,752 | 5,302,528 | 16,755,968 |

On six separate histories, 2,295 of 2,304 calls beat dense even with norm and source charges. Nine completed the dense primary path. Only 306 skipped a whole node, including none on RULER at 16K or 32K. The nested trajectory has 1,152 calls, 5 primary dense exits and 274 calls with whole skips.

I reconstructed index writes, boundary reads, the nested width change at 16,384 sealed rows and final index space. The [receipt](receipt.json) lists append costs and active index space separately from query traffic. This pass adds no published storage.

## A limit of this format

Let $R$ count native K rows, $m>0$ the sealed rows and $a=n-m+1$ the sink and suffix. Every selective path buys both 32 B strings for every additional native key. Each line holds four strings at one depth. I checked the resulting payload floor on every selective call after subtracting the index.

\[
 256R + 256\left\lceil (R-a)/4 \right\rceil
 \ge 256R+64(R-a).
\]

**One uniform head** forces $R\ge39n/40$. Thus the floor is at least $248n+64(m-1)>256n$, since page width $P$ satisfies $m\ge P\ge128$ and $n<m+P+64\le2m+64$. Exact completions already buy every key.

At 1,088 equal weights, 26 rows remain unopened and no whole region survives. K costs 381,568 B against 278,528 B dense. A forced late exit at 192 rows retains the 75,136 B primary bill, 512 B of new prefixes and 73 more raw keys, totaling 94,336 B. I reproduced a zero-width reporting failure at 1 and 191 rows. The corrected reporter uses the primary region count and passes both. The receipt pins both revisions.

## A separate oracle with all weights granted

Freeze the primary native set $B$ and let $J$ be its complement. Grant all weights for selection and certification. Adapt the [earlier K3 mass floor](../../../../../../../records/ddb1f54f-727b-45f8-b067-38d6df3c8813.md) using endpoints $l_{hi},u_{hi}$ shifted by each paid origin. Write $g_{hi}=39l_{hi}+u_{hi}$ and $d_h=39\sum_J l_{hi}-\sum_B u_{hi}$. Bounding both sides of $39D_{\rm unread}\le D_{\rm read}$ gives $\sum_{i\in S}g_{hi}\ge d_h$ for every feasible additional set $S\subseteq J$.

The largest $k-1$ values of $\alpha^\top g_i$ over $J$ sum to less than $\alpha^\top d$ for the nonnegative multipliers below. Thus at least $k$ more rows are necessary.

| Seal | Individual floors | Dual $\alpha$ | Necessary $k$ | Ordering $\beta$ | Extra K bytes |
| ---: | --- | --- | ---: | --- | ---: |
| 127 | 723, 44, 0, 50 | (16,1,0,0) | 724 | (4,1,0,0) | 185,344 |
| 255 | 187, 0, 0, 0 | (1,0,0,0) | 187 | (1,0,0,0) | 47,872 |

Both minima are attainable. Among remaining rows whose two prefix lines were already bought, take the largest $k$ values of $\beta^\top u_i$, breaking ties by increasing address. On each set, 39 times the upper missing sum fits the lower retained sum for all four heads. The receipt gives exact dual deficits and SHA-256 hashes of ascending little-endian uint64 IDs. A [second MPFR check](../../check_optimum.py) uses a different necessary inequality and [matches both sets and prices](../../evidence/optimum.json). The coefficients were chosen after inspecting the pilots. This oracle supplies no paid selection policy.

## Reproduce

Run at repository root with the [pinned CPU settings and paths](../../reproduce.md#native-operands-and-exact-score-checks). Only the PG-19 64K raw archive is needed alongside the deposit and MPFR helper.

```sh
rtk proxy timeout -k 5 240 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  "$Y" -B "$P/review/mass/audit.py" "$P" "$RAW" "$MPFR" > "$OUT/checked-mass.json"
rtk proxy timeout -k 5 10 cmp "$OUT/checked-mass.json" "$P/review/mass/receipt.json"
```
