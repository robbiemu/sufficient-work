# How much prefix fits in the FD16 budget?

For [C2a](../investigation/e43f7303-397c-41ae-b761-b8ff66e7d86e.md) we can retain a triangular table of 230 **certified** columns in 107,188 bytes. FD16 has 107,536 bytes on these inputs. On all ten banks every one of 16 weight rows reached the cap, including the four banks from the two layers reserved for the integer method. FD16's shortest prefix was one. **The prefix is useful information, but it did not repay construction on a single bank.** With the [same checked suffix](tc-complete-prefix.md), starting at 230 instead of 1 reduced the median remaining work in time from 46.83 to 34.62 ms and increased median total time from 47.16 to 47.91 ms. Those numbers are medians of panel medians on the reused inputs.

[Plan](../artifacts/tc-decision-sprint/plan.md) · [Directional freeze](../artifacts/tc-decision-sprint/freeze.md) · [Integer freeze](../artifacts/tc-decision-sprint/packed-plan.md) · [Later controls](../artifacts/tc-decision-sprint/extensions.md) · [Integer construction](../scripts/replay_tc_c2_packed.py)

## The weight-independent certificate

Use the [exact integer decoding and normal equations](tc-rounding-audit.md). For $X=A/S$, $C=50d$, $E=\|A\|_F^2>0$, write $F,T$ for the preceding columns and free suffix of $A$, with column $a_j$ first in $T$. Use zero-based indices. The true correction to the weight in grid units is $g^\top f$, where $f$ is the vector of previous code residuals and
$$
 B=E I+C T T^\top,\qquad y=C B^{-1}a_j,\qquad g=-F^\top y.
$$
For any proposed $h/D$ with integral $h$, positive integer $D$, compute
$$
 z=A^\top h,\qquad r=E h+C(T z_T-Da_j).
$$
For a trial on the original $X$ with dyadic denominator $H$, use $D=H S$. The untrusted solver is a reverse rank-one inverse sweep. With $U=2^{27}$, choose integer coefficients $t_i$ close to $-U z_i/D$ for $i<j$. Store an integer allowance
$$
 e=\left\lceil\sqrt{\sum_{i<j}(Dt_i+Uz_i)^2}/D\right\rceil
   +\left\lceil\sqrt{U^2 r^\top r/(E D^2)}\right\rceil .
$$
The ceilings are integer square-root comparisons. Since $B\succeq E I$ and $\|F\|_2\le\sqrt E$,
$$
 \|t-Ug\|\le\|t+Uz_F/D\|+U\|F^\top B^{-1}r\|/D\le e.
$$
No property of the convergence of the trial solve is needed. A poor trial yields a larger error or a shorter table. The [faster construction](tc-fast-prefix.md) proves the same inequality with a different trial and a fixed-order binary64 residual check.

For weight integers $b_i$ on a shared lattice let $W$ be their maximum magnitude or one on a zero row, $a_i'=Wq_i-3b_i$ and $N=WU$. The center numerator $c=3Ub_j+t^\top a'$ and squared error numerator $s=e^2\|a'\|^2$ obey $|v_j-c/N|^2\le s/N^2$ by Cauchy–Schwarz. If $g_0$ is the clearance in units of $1/(2N)$, use $g_0>0$ and $4s<g_0^2$. [Lean](../lean/DecisionCertificates/Prefix/Squared.lean) proves the equivalence to the rational margin test, the code decision and the prefix theorem under the stated enclosure. The [coefficient proof](../lean/DecisionCertificates/Prefix/Coefficients.lean) also derives the scalar squared error from the coefficient norm inequality, with frozen residuals scaled by $W$. The [residual proof](../lean/DecisionCertificates/Prefix/Residual.lean) derives that inequality from the two squared allowance checks and connects the affine correction to the unique damped minimum, given solutions to both normal equations. The [rational solver](../lean/DecisionCertificates/Prefix/Solves.lean) now supplies those solutions from the same matrix at every suffix. A zero-width tie after the direct first step still abstains. The [full-input audit](tc-rounding-audit.md) can resolve a singleton exactly.

The binary string starts with a 16-byte header. For $j=1,\ldots,K-1$ each record has $j$ signed int32 coefficients and one uint64 allowance. Truncate before an unrepresentable record. Storage is
$$
 16+2K(K-1)+8(K-1)
$$
bytes, 107,188 at 230 and 108,116 at 231. The [unpacked two-form method](tc-directional-prefix.md) instead needs $8K(K+1)$ bytes and fits through 115. These comparisons exclude construction and fallback workspace. At $d=896$ a full second packet occupies 1,611,016 bytes. It is a cost of checked completion. It cannot be kept within the FD16 budget.

## What Lean verifies

[Table.verify](../lean/DecisionCertificates/Prefix/Verify.lean) checks positive energy and scale and visits all in-range records $0<j<d$, even after a hole. For every present record it takes a construction witness $(h,D,\alpha)$, sets $\beta=e-\alpha$, and checks $D>0$, nonnegative allowances and
$$
 \|Dt+UF^\top h\|^2\le(D\alpha)^2,\qquad
 U^2\|r\|^2\le E(D\beta)^2.
$$
The work to supply and check this witness is a construction or audit cost. The reader does not keep it. The theorem `verified_screen` needs successful verification and $W>0$. It proves agreement with the dense rational reference up to the reported prefix and equality after exact continuation from **every earlier cut**, including zero. The solver constructs each inverse action by a rank-one update. The previous action solves for the new direction $v$, giving $z$, and $1+C v^\top z\ge1$ follows from the positive energy identity. Stored intermediate vectors prevent recomputation at every coordinate. The same matrix determines the energy, frozen columns and free suffix. A successful check for a different matrix is insufficient.

For example take $A=(1,1,0)$, grid weights $(1/4,3/8,3)$ and first code zero. The second exact value is $189/304$. At $h/D=63/64$ with $\alpha=1$, the two packets $(U,t,e)=(8,-8,4)$ and $(16,-16,6)$ both verify. The common center is $5/8$. The first radius $1/8$ touches the boundary so the prefix is $[0]$. The second radius $3/32$ certifies $[0,1]$. Lowering the second allowance to 5 fails with this witness but succeeds with $75/76$. Failure is inconclusive. With $A'=(1,-1,0)$ the dimensions and energy stay the same, the second scalar becomes $39/304$, and the original fine packet with its witness fails verification. The exact first two codes are now $[0,0]$.

The [cross-check](../scripts/check_tc_decision_replay.py) sends 73 small decoded banks to [Lean](../lean/DecisionReplay/Rows.lean), including 229 stored records, an unrepresentable record, zero rows, clipping and ties. It checks all 1,365 reference scalars against independent feature solves, 756 visited centers and squared radii, 289 prefixes and 1,251 restart cuts using both the affine and direct rational solves. The [replay](../artifacts/tc-decision-sprint/lean-restarts.log) also checks those cuts in Python. The initial Python helper lost the sample dimension for an empty prefix. The singleton regression $X=(1)$, $w=(3)$, $\lambda=1/50$ now returns $[3]$ from that cut. The timed packet paths always start with at least the direct first code. The [receipt checker](../scripts/check_tc_sprint.py) recovers the one-line pre-fix dependency for their source hashes.

The [axiom audit](../artifacts/tc-decision-sprint/lean-audit.log) covers decoded rational data. The representation of binary32 inputs, the choice of $W$, byte decoding, resource bounds, Python and C++ implementations, and FP64 fallback remain outside the formal guarantee.

## What was measured

Each bank uses a pinned $248\times896$ attention-output activation matrix, the first 16 weight rows, unpermuted columns, scale $\max|w_{\rm raw}|/3$ or one on a zero row, and $\lambda=\|X\|_F^2/(50d)$. Use codes $-3$ through $3$, ties to even. All paths return the full int8 bank. On Spark CPU with one numerical thread, PyTorch 2.11.0+cpu and NumPy 2.2.6, start with resident inputs and charge common scaling and damping, summary or factors, decisions, shared restart, and repair. Exclude loading, verification of input pins, resident conversion, comparison of returned codes and independent checking. One warm-up preceded three measured returns. The 11 original methods rotated within the comparison. The later prototypes ran separately. The two checked packet methods alternated in the same program. Small timing differences between separate runs should not be used to rank implementations.

| Layer | Input | CG64 prefix at 115 | FD16 ms | Blocked sample ms | Direct 115 ms | Integer 230 ms | Fast 230 ms | Checked 1 ms | Checked 230 ms |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 12 | Prose | 3 | 35.95 | 19.87 | 30.81 | 4820.02 | 28.28 | 45.65 | 46.90 |
| 12 | Code | 13 | 35.75 | 19.83 | 30.92 | 4806.48 | 28.33 | 45.28 | 46.30 |
| 4 | Prose | 77 | 35.93 | 19.90 | 30.85 | 4802.61 | 28.44 | 47.06 | 48.37 |
| 4 | Code | 16 | 35.73 | 19.92 | 30.83 | 4827.74 | 28.22 | 47.14 | 47.87 |
| 20 | Prose | 115 | 35.46 | 19.97 | 30.79 | 4866.39 | 28.29 | 47.03 | 47.90 |
| 20 | Code | 14 | 35.49 | 19.90 | 30.82 | 4900.99 | 28.33 | 47.22 | 47.96 |
| 8 | Prose | 115 | 35.53 | 19.86 | 30.68 | 4847.50 | 28.21 | 47.67 | 48.28 |
| 8 | Code | 110 | 35.71 | 19.83 | 30.66 | 4865.50 | 28.09 | 47.18 | 48.13 |
| 16 | Prose | 7 | 35.68 | 19.82 | 30.64 | 4949.51 | 28.21 | 47.27 | 47.93 |
| 16 | Code | 3 | 35.80 | 19.81 | 30.70 | 4924.17 | 28.21 | 47.20 | 47.76 |

Layer 12 was development. Layers 4 and 20 were held out for the two-form comparison and reused for the integer table. Layers 8 and 16 were held out for the integer table. Fast and checked variants reuse all ten inputs. The [capture](../artifacts/tc-decision-sprint/c-capture.json) and [second capture](../artifacts/tc-decision-sprint/c-fresh-capture.json) repeated layer 12 to check transport. Both splits matched the original activation and weight data. These layers come from the same checkpoint and prompts.

The direct 115, integer 230 and fast 230 columns of the table include **FP64** suffix restart. Direct, FD and CG screens are empirical. The integer and fast prefixes are certified, with explicit arithmetic assumptions for fast. The two checked columns include numerical verification of every suffix decision. Each of their 160 rows reached 896 with the second packet, without further rational solves. All methods' recorded final codes matched the separate [integer residual audit](tc-rounding-audit.md) on all 143,360 decisions. That additional computation took 66.185 s across the ten banks. Its smallest strictly positive slack exceeded $2.89\times10^{-6}$ grid steps. Identical FP64 outputs on a new input would not suffice, as the [tie regression](tc-complete-prefix.md) shows.

## Reads and restart

In this table a logical activation column means one 248-entry input to an operation. Count both operands of a matrix self-product and one logical scan for a pointwise sum of squares. Copies, temporary arrays, weights and summary traffic are separate. This accounting is independent of cache behavior. The first 11 rows are the original comparison. Prefixes are minima over the 16 weight rows, shown as ranges across panels. The time is the median of the ten within-panel medians.

| Path | Retained bytes | Shortest prefix | FP64 activation columns including restart | Total ms |
| --- | ---: | ---: | ---: | ---: |
| Unblocked feature | 6,422,528 | full solve | 2,688 | 28.61 |
| Blocked feature | 6,422,528 | full solve | 2,688 | 24.74 |
| Blocked sample | 1,777,664 | full solve | 2,688 | 19.87 |
| FD16 | 107,536 | 1 | 4,478 | 35.72 |
| Adjacent | 35,840 | 1 | 8,058 | 26.46 |
| CG16 at 16 | 2,176 | 1–2 | 33,548–33,550 | 31.42 |
| CG16 at 115 | 106,720 | 1–3 | 30,477–30,481 | 52.60 |
| CG64 at 16 | 2,176 | 3–16 | 118,000–118,026 | 44.63 |
| CG64 at 115 | 106,720 | 3–115 | 105,229–105,453 | 128.78 |
| Direct at 16 | 2,176 | 16 | 7,120 | 27.98 |
| Direct at 115 | 106,720 | 115 | 6,823 | 30.80 |
| Fast at 230 plus FP64 restart | 107,188 | 230 | 7,833 | 28.25 |
| Checked from first | 16 | 1 | 5,374 | 47.16 |
| Checked from 230 | 107,188 | 230 | 9,625 | 47.91 |

The integer prototype is different. Besides two passes over binary32 activations for decoding and proposals, it uses a reverse $O(d n^2)$ proposal sweep. For residuals and energy it consumes $d+\sum_{j=1}^{229}(d+(d-j)+1)=385{,}158$ derived integer columns of length 248, excluding conversion and transpose. Counting both Python iterators for the initial energy dot gives 386,054 instead. Screening touches 107,188 distinct bytes without rereading activations and expends $2m\sum_{j=1}^{229}j=842{,}720$ multiply-add terms on centers and norms. Preparing and restarting in FP64 takes $d+3(d-230)+230=3{,}124$ additional activation columns. The [fast verifier](tc-fast-prefix.md) instead runs $2ndK=102{,}215{,}680$ dot terms. It revisits the records for each row, reading 1,714,768 packet bytes including the header.

Every 230-prefix bank needed 10,656 more codes across the 16 rows. The shared FP64 restart used a 666-square factor (3,548,448 bytes). Direct 115 needed 12,496 codes and a 781-square factor (4,879,688 bytes). FD16 needed 14,320 codes and an 895-square factor (6,408,200 bytes). Code reuse past the common cut, CG stop reasons, state sizes and suffix workspaces are in the individual receipts. The [checked restart](tc-complete-prefix.md) has its own proposal, packet-copy and rescreen costs. With $p=K$ its two products cover almost exactly the same number of key columns as checking all but the first code directly. This explains why the longer certified prefix need not pay. [A sample-space follow-up](tc-moment-suffix.md) avoids the full table and repeats the comparison on two additional layers.

### Evidence by stage

| Check | Layer 12 | Layers 4, 20 | Layers 8, 16 |
| --- | --- | --- | --- |
| Original 11 methods | [Development](../artifacts/tc-decision-sprint/c-dev.jsonl) | [Held out](../artifacts/tc-decision-sprint/c-holdout.jsonl) | [Comparison](../artifacts/tc-decision-sprint/c-fresh.jsonl) |
| Full-input exact audit | [12](../artifacts/tc-decision-sprint/c-dev-audit.jsonl) | [4, 20](../artifacts/tc-decision-sprint/c-holdout-audit.jsonl) | [8, 16](../artifacts/tc-decision-sprint/c-fresh-audit.jsonl) |
| Integer packet | [12](../artifacts/tc-decision-sprint/c-packed-dev.jsonl) | [Reuse](../artifacts/tc-decision-sprint/c-packed-reuse.jsonl) | [Held out](../artifacts/tc-decision-sprint/c-packed-fresh.jsonl) |
| Fast packet | [12](../artifacts/tc-decision-sprint/c-fast-dev.jsonl) | [4, 20](../artifacts/tc-decision-sprint/c-fast-held.jsonl) | [8, 16](../artifacts/tc-decision-sprint/c-fast-fresh.jsonl) |
| Checked completion | [12](../artifacts/tc-decision-sprint/c-complete-dev.jsonl) | [4, 20](../artifacts/tc-decision-sprint/c-complete-held.jsonl) | [8, 16](../artifacts/tc-decision-sprint/c-complete-fresh.jsonl) |
