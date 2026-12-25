# Exact continuation for a short unresolved C2 tail

The [checked moment sweep](tc-moment-suffix.md) can run out of budget with a single tie in the final column. A [different exact solver](../scripts/exact_tc_c2_tail.py) handles up to two final columns under a new one-million-unit test on these shapes. The price in this implementation is substantial.

The caller supplies an already certified common prefix of length $p$ for every row, on the **same** finite inputs and in natural order. The code checks shape and grid membership only. It cannot detect a false prefix. For example, forcing the first code of the two-column example below to 2 gives a different last code. A caller with longer certified rows must truncate them to the common cut. The helper rereads the original activations and weights, stores no reusable summary, and has no effect on the length certified before restart.

## Why this works

Let $X=A/S$ and raw weights equal $b/R$, where all numerators are integers, and $S,R$ are positive powers of two. For a weight row take $B=\max_i|b_i|$ or 1 if the row vanishes, and $u_i=3b_i/B$. Put $E=\sum_{ri}A_{ri}^2>0$. Then
$$
H=EI+50d A^\top A=50dS^2\left(X^\top X+\frac{\lVert X\rVert_F^2}{50d}I\right).
$$
This scaling preserves the minimizer of the damped quadratic. For each $j$ write $T=\{j+1,\dots,d-1\}$ and $D=\det H_{TT}$, with empty determinant 1. After eliminating exactly $T$, the stored lower entries for $p\le i\le j$, $l\le i$ are
$$
h_{il}=D\left(H_{il}-H_{iT}H_{TT}^{-1}H_{Tl}\right)=
\det H_{(i,T),(l,T)} .
$$
This follows from the block determinant formula and is initially true for empty $T$. In particular the pivot $h_{jj}$ is the positive principal determinant for $(j,T)$. Eliminating $j$ in the Schur complement and multiplying by the new determinant $h_{jj}$ gives
$$
h'_{il}=(h_{jj}h_{il}-h_{ji}h_{jl})/D,\qquad p\le i<j,\quad l\le i .
$$
All quotients are integral because they are again determinants. The code checks the remainder of every division and positivity of every pivot. No update touches an emitted row or needs a row $i<p$.

At position $j$ freeze $q_i-u_i$ for $i<j$ and minimize over the remaining real coordinates. Eliminating $T$ leaves the unique stationary equation
$$
h_{jj}(v_j-u_j)+\sum_{i<j}h_{ji}(q_i-u_i)=0.
$$
Consequently the score is exactly
$$
v_j=\frac{3b_j h_{jj}-\sum_{i<j}h_{ji}(Bq_i-3b_i)}{B h_{jj}} .
$$
The denominator is positive. Floor division gives $v_j=q+r/z$, $0\le r<z$. Increment $q$ if $2r>z$, or $2r=z$ and $q$ is odd, then clip to $[-3,3]$. This handles negative halves as well. Induction from the supplied prefix proves conditional agreement through the entire return. The argument is algebraic and the implementation was tested on small instances. No formal verification of this Python code is implied.

Take $X=(3,1)$ and $b=(169,180)$. The first code is 3 with residual $11/60$. The last row is $(300,110)$, so the second score is $3-(300/110)(11/60)=5/2$ and the even code is 2. Increasing 169 by one binary64 step changes that code to 3. For a nontrivial exact division, take $X=(1,2,-1,1)$ and $p=1$. The final row is $(200,400,-200,207)$. After eliminating its pivot, rows 1 and 2 are $(2800,7049)$ and $(-1400,-2800,2849)$. The next update divides by 207, yielding $(19600,59143)$.

## Accounting and limits

For $w=d-p>0$ let $L=w(2d-w+1)/2$ and $U=pw(w-1)/2+(w+1)w(w-1)/6$. There are $L$ stored Gram cells and $U=\sum_{j=p}^{d-1}\sum_{i=p}^{j-1}(i+1)$ updates. Each term in this table contributes once to the new admission proxy.

| Category | Charge |
| --- | ---: |
| Dyadic lifts and prefix code conversions | $(n+m)d+mp$ |
| Energy and Gram product terms | $nd+nL$ |
| Gram scales | $L$ |
| Reverse products and exact divisions | $2U+U$ |
| Weight and residual products | $md+m(d-1)$ |
| Forward contraction terms | $m(L-w)$ |
| Score products and rounding divmods | $2mw+mw$ |

A lift counts once per scalar across ratio extraction and grid alignment. A dot term includes its accumulation. The proxy omits scalar comparisons, bit-length scans, index and memory operations, constant setup, and the dependence of integer costs on their bit lengths. Include all of that in wall time. An explicit zero-width call checks inputs and energy only, so callers with a full result can skip it. The older sample-space estimate $mwn^2(n+w)$ uses different units. The ratio of estimates cannot establish speedup.

| Remaining columns, $n=248,d=896,m=16$ | New proxy | Older estimate |
| ---: | ---: | ---: |
| 1 | 739,200 | 245,031,936 |
| 2 | 979,076 | 492,032,000 |
| 3 | 1,221,366 | 741,000,192 |
| 4 | 1,466,064 | 991,936,512 |

A numeric ceiling of one million **new** units admits at most two columns at this shape. The separate 1.5 million control admits three and four.

The shape preflight handles bounded iterables of rows. It reads at most 1,025 outer entries per matrix. A streaming producer can reuse the same buffer for successive rows, so each streamed row is copied **before** asking for the next one. Stored lists, tuples and arrays must be stable. First-row widths and the work cap are checked before the numeric lift. Dimensions are bounded by 1,024. A caller must also bound any work done by its own generators. Python binary64 and bounded integers are supported, along with ordinary NumPy matrices with binary16/32/64 or integer elements. Each integer input has at most 1,024 magnitude bits. Nonfinite inputs and zero energy fail. For well-formed inputs, the scratch space is $O((n+m)d+L)$ scalar slots plus variable-width integers and Python overhead. This includes a temporary array of exact ratios, integer lifts, transposed activation references and output. The shared Gram triangle alone has $L$ integers.

For a Gram matrix a mixed minor is at most the geometric mean of the two corresponding principal minors in absolute value. This follows by applying Cauchy-Schwarz to the Cauchy-Binet sums for the two column sets. Hadamard's bound and $H_{ii}\le(1+50d)E$ then bound all stored entries by $((1+50d)E)^w$. Before Gram formation, refuse if $w\,\mathrm{bitlength}((1+50d)E)>32768$. This conservative guard bounds stored minors. Products before division and score numerators may be wider. The ledger reports actual magnitude bit lengths for inputs, energy, original Gram entries, update numerators, pivots and final score numerators and denominators. The default five-second timeout is cooperative. Use an additional process deadline. Exceeding a guard returns no bank.

## What the charged replay establishes

The [plan](../artifacts/tc-decision-sprint/means-plan.md) fixes the two limits, the signed half ties and four previously used panels. The [driver](../scripts/replay_tc_c2_tail.py) took layers 1 and 22 from both splits, checked input and [integer bank digests](tc-rounding-audit.md), then ran from resident inputs with the same grid, damping, order and first 16 rows as before. Each configuration used one warm-up and three measured returns on one Spark CPU worker. Timings are medians in milliseconds, taking the median of four panel medians where applicable. Total includes damping, direct code, key proposal, checked sweep, admission and any repair. Loading, resident validation and widening, building the reference, comparisons, hashing and receipt assembly are outside. The repair column includes the branch and output conversion even when the exact arithmetic is skipped.

| Bank | Columns left | Limit in millions | Outcome | Total ms | Repair ms |
| --- | ---: | ---: | --- | ---: | ---: |
| Original | 0 | 1 | Complete | 17.222 | 0.005 |
| Original, withheld | 1 | 1 | Repaired | 103.653 | 85.808 |
| Original, withheld | 2 | 1 | Repaired | 115.619 | 97.733 |
| Original, withheld | 3 | 1 | No answer | 17.310 | 0.080 |
| Original, withheld | 3 | 1.5 | Repaired | 129.646 | 111.828 |
| Changed weights, signed ties | 1 | 1 | Repaired | 98.786 | 81.148 |
| Coupled synthetic | 1 | 1 | Repaired | 68.287 | 50.755 |
| Coupled synthetic | 2 | 1 | Repaired | 72.879 | 55.418 |
| Coupled synthetic | 3 | 1 | No answer | 16.986 | 0.082 |
| Coupled synthetic | 3 | 1.5 | Repaired | 78.790 | 61.262 |
| Coupled synthetic | 4 | 1 | No answer | 16.862 | 0.080 |
| Coupled synthetic | 4 | 1.5 | Repaired | 84.270 | 66.907 |

On the [four original banks](../artifacts/tc-decision-sprint/c-tail-pinned.jsonl) the checked sweep always reached 896. The withheld columns test the repair by truncating that certified prefix. In a second set of runs, changing the weights to put 6 first and one of $\pm1,\pm3,\pm5$ last, with zeros in between, forces a final half tie with zero frozen error. In the [coupled example](../artifacts/tc-decision-sprint/c-tail-forced.json) place $(3,1)$ in one activation row just before and at the desired failure, then pad with zero columns. Five earlier isolated columns with values $66,10,3,2,1$ on distinct other rows make $E=4480$ and $\lambda=1/10$. The raw weight pairs $\pm(169,180)$ give the same $\pm5/2$ tie as above. In both forced cases the guard stopped exactly at the first tie. The original weights never required those repairs.

Across 30 configurations, four completed with no repair, 20 repaired and six stopped without an answer. The 24 returns agree in all 344,064 code positions, counting each configuration once. Of 608 exactly recomputed codes, 384 had been withheld despite prior certification. A cap stop repeats zero codes. Independent [receipt checks](../artifacts/tc-decision-sprint/c-tail-receipts.py) reconstituted the synthetic banks and checked cut, accounting, hashes and all 90 timed samples. On the original repaired panels integer pivots reached 334 bits and update numerators 446 bits.

Run the following from the root with NumPy available for the determinant test.

~~~sh
python3.11 -B scripts/exact_tc_c2_tail.py --self-test
python3.11 -B scripts/exact_tc_c2_tail.py --estimate 248 896 16 894
PYTHONPATH=scripts python3.11 -B artifacts/tc-decision-sprint/c-tail-review.py
python3.11 -B artifacts/tc-decision-sprint/c-tail-receipts.py
~~~

The [seed 77119 self-test](../artifacts/tc-decision-sprint/c-tail-test.json) compared 351 slopes and 1,050 recomputed codes on 37 banks and 197 cuts against independent rational sample-space solves, including 16 ties. Each cut failed one unit below its cap. The regression for a streaming row buffer catches an earlier aliasing defect. A [separate determinant expansion](../artifacts/tc-decision-sprint/c-tail-review.txt) checked 691 recomputed codes over 191 calls, including 32 reference ties and three clips. The [integrated controls](../artifacts/tc-decision-sprint/c-tail-small.json) also exercised the checked moment sweep. These checks cover more of the restart obligation than an arithmetic estimate alone. The end-to-end guarantee remains conditional on a valid incoming prefix, admitted work and adequate resources.

## Contracting the frozen columns before elimination

For a narrow tail the cross block has $wp$ entries. Only its products with the $m$ frozen vectors $f_k=Bq_k-3b_k$, $k<p$, will be used. For each weight row store $C_i=\sum_{k<p}h_{ik} f_k$ for the active suffix rows. The diagonal shift has no entry in this block. Form the contractions from unscaled Gram entries, then multiply by $50d$. By distributivity each reverse step is exactly
$$
C_i'=(h_{jj}C_i-h_{ji}C_j)/D.
$$
Integrality follows by summing the individual minor identities above against the same integer vector. The suffix triangle is unchanged. The forward numerator subtracts $C_j$ and the terms with $p\le i<j$, giving the same score and hence, by induction, the same entire return.

The [Lean challenge](../lean/DecisionCertificates/Prefix/ContractedChallenge.lean) and [proof](../lean/DecisionCertificates/Prefix/Contracted.lean) establish this commutation for rational tables, every common pivot list and every common list of reads. The equality includes scores, ties and codes. The identification of the starting table with a damped solve, determinant argument, positivity, integer divisions, native arithmetic and implementation are separate obligations. Equality of two computations alone would hold even at a zero denominator in Lean. The executable rejects nonpositive pivots and inexact divisions.

For the first example above, $f=33$ gives $(5/2,2)$ while a wrong prefix gives $f=-147$ and $(115/22,3)$. For the four-column example with integer weights $(1,4,-2,1)$ and first code 1 the contracted column ends at 19,600 and the first suffix pivot is 59,143. The next scores are $3521/1207,-1121/814,821/828$ and codes $3,-1,1$. Both checks reduce in the kernel.

The [native front end](../scripts/tc_tail.cpp) and [wrapper](../scripts/tc_tail_native.py) require stable contiguous binary32 inputs, an int8 grid prefix, the preceding shape limits and $1\le w\le4$. Common dyadic lifts must have magnitudes below $2^{52}$ for activations and $2^{31}$ for weights. With these guards, absolute partial sums for energy and Gram entries are below $2^{124}$ and $2^{114}$. Split each signed cross entry at radix $2^{62}$. Since $|f_k|<2^{34}$, absolute partial sums for the two limb contractions are below $2^{106}$ and $2^{96}$. A compiler providing signed 128-bit integers suffices. The [solver](../scripts/exact_tc_c2_contracted.py) rejoins the limbs and performs scaling, elimination and rounding with Python integers. An external timeout must cover the native call.

Replace the scale count $L$ by $w(w+1)/2+mw$, $U$ by $mw(w-1)/2+(w+1)w(w-1)/6$, and the forward contraction count by $2mwp+mw(w-1)/2$. The first term of the latter charges both limbs before elimination. Fixed radix splits and joins, copying and allocation are outside this proxy and inside measured time. At widths 1 through 4 the new counts are 752,641, 1,003,294, 1,253,706 and 1,503,880. The [paired driver](../scripts/replay_tc_c2_contracted.py) kept the earlier direct shape admission and used an additional 10,000 units for the contracted method. **Six of the 24 cases exceed the original numeric ceilings** under this accounting, five at width two and one at width four. The comparison measures the same repairs under these disclosed caps.

The [paired plan](../artifacts/tc-decision-sprint/contracted-plan.md) uses the same four original panels and constructed ties. One warm-up and four timed calls per method alternate order, charging the complete return from resident inputs as before. The [receipt audit](../artifacts/tc-decision-sprint/contracted-receipts.txt) tabulates all widths. Selected medians in milliseconds follow, taking the median of the four panel medians for each row.

| Bank | Width | Direct total | Contracted total | Direct repair | Contracted repair |
| --- | ---: | ---: | ---: | ---: | ---: |
| Original | 0 | 17.179 | 17.165 | 0.005 | 0.005 |
| Withheld | 1 | 103.738 | 18.471 | 85.837 | 0.813 |
| Withheld | 2 | 115.928 | 18.562 | 98.528 | 0.915 |
| Withheld | 3 | 129.561 | 18.657 | 112.156 | 1.045 |
| Changed weights, signed ties | 1 | 98.786 | 18.132 | 81.354 | 0.748 |

Every one of the 80 paired calls requiring repairs took less total time with the combined native front end and contraction. Their individual effects were not isolated. Across 24 configurations counted once, each method matched 344,064 codes, with 384 deliberately withheld and 224 unresolved codes on constructed inputs. **No unchanged original bank needed a repair.** Neither solver saves activation reads nor increases the prefix certified by the summary. The next practical check is the frequency and width of genuine stops at larger batch counts under the original ceilings.

The [independent review](../artifacts/tc-decision-sprint/contracted-findings.md) includes exact commands, a coupled width-four half tie and a separate rational comparison of 1,204 scores, 24 ties, 17 clips and the refusal paths. The [panel receipts](../artifacts/tc-decision-sprint/c-contracted-pinned.jsonl) and [coupled receipts](../artifacts/tc-decision-sprint/c-contracted-forced.json) retain the charged breakdowns.
