# Local cell bounds and the charged readers

The source is finite BF16. In the capture, an exact dyadic step represents the keys and an independently chosen step represents the supplied query. Write their integer coordinates as $k_i,q$, and let $2^e$ be the product of the two steps. An integer dot $d_i=q^Tk_i$ has logit $2^e d_i/\sqrt{128}$. The arithmetic routines check the finite representation and product ranges used in the native replays. They assert if a capture exceeds their working integer range. All scores in the arguments below are real scores on the original words.

## Static envelopes

Each leaf has 128 keys. Its original coordinate extrema are $l_j,r_j$, with $s_j=r_j-l_j$. Chronological leaves have implicit original IDs. The alternative variance-split tree emits a permutation of original 32-bit IDs. An exact integer variance numerator selects the split coordinate and ties go to its first index. Keys on the median coordinate are ordered by source ID. Group counts on either side are positive multiples of 128.

The leaf center is its exact mean rounded to the working lattice and then to a BF16 significand. The particular rounding is immaterial to coverage because the writer measures the differences to the stored center. A published radius $R$ bounds their Euclidean norms. A leaf upper dot is the smaller of $q^Tc+R\|q\|_2$ and $\sum_{q_j\ge0}q_j r_j +\sum_{q_j<0}q_j l_j$. The actual implementation uses an integer ceiling of the query norm.

For the endpoint grid let $L=2^b-1$. The nearest point in each coordinate is $l_j+c_{ij}s_j/L$, with $c_{ij}\in\{0,\ldots,L\}$. At either external face the quantization cell ends at that face. Otherwise the uncertainty in a coordinate is at most $s_j/(2L)$ on each side. The score upper bound chooses the appropriate endpoint for each sign of $q_j$. The optional scalar code encloses $\|L(k_i-l)-c_i\odot s\|_2$. The encoder computes exact squares, ceilings of their square roots, and an outward common power-of-two unit per leaf before storing uint16 radii. Cauchy–Schwarz gives a second upper bound. The reader intersects the two. A separate coordinate-only reader omits the radius stream itself. Its schema and the leaf size are fixed by the reader, with lengths determined by the charged header.

## Nested cells with a causal writer

In a 16-cell coordinate interval the code is $z_j=\min(15,\lfloor16(k_j-l_j)/s_j\rfloor)$, using zero when $s_j=0$. Four-cell codes are $c_j=\lfloor z_j/4\rfloor$. For $B=4$ or $16$ cells, define the upper dot for the represented cell by

$$
U_B(c)=\left\lceil q^Tl+\frac{\sum_j q_js_jc_j+\sum_{q_j>0}q_js_j}{B}\right\rceil.
$$

Each key lies in its closed cell. This includes the outer maximum and a coordinate lying exactly at an interior boundary. Taking the signed support proves $d_i\le U_{16}(z_i)\le U_4(c_i)$. Directory bytes, endpoint words, high and low coefficients are specific to the published layout. A low-plane line contains the two low bits for every coordinate of four rows, $4\cdot128\cdot2/8=128$ bytes.

The 128-row block enters the pool on the append that puts its last member immediately before the retained 64 rows. By then all its original keys are available. Later appends leave its values and endpoints fixed. Computing the high and low codes from a finer common integer lattice gives identical codes. The running minimum exponent in the prefix descriptor therefore supports a later finer lattice without rewriting previous packets. The writer reads the 32,768 original key bytes of each block being sealed. The raw immutable packet is 512 endpoint bytes plus two 4,096-byte planes. Its slot has no ID map or search-tree directory. Optional value norms add a separate 256-byte immutable packet and the original 32,768 value bytes of that seal. At a query the retained tail supplies its own requested value norms.

In the packet codec the length entry is a little-endian uint16. A zero entry means the mandatory high portion is raw. A positive entry gives the exact length of its lossless DEFLATE stream. The writer uses it only if the 128-byte-rounded payload is smaller than the raw 4,608 bytes. Sixty-four entries share one 128-byte directory line. The low plane starts 4,608 bytes after the start of each 8,704-byte reserved slot. The receipts separately charge the reserved high-field holes and the occupied/published bytes. An initial prefix descriptor and its per-seal republication, previous-descriptor reads, and read/modify/write of an existing length directory line all appear in the writer account. Numerical proof uses the bytes after decompression. Each packed high portion is decoded and compared with its original bytes before the query replay. [Chronological writer and decoder](progressive.py) · [Matched packing](packing.py)

## Exact maximum and first-level marks

Before drawing marks, the reader purchases the retained tail and maintains its best original dot. It opens an original key when the largest current upper dot is attained by a fine row and exceeds the incumbent. A coarse row at the front buys its low line and reinserts updated bounds. A known original key improves both heads' incumbents. Once every remaining upper is at most the incumbent, that incumbent is the true maximum. The procedure terminates after finitely many original rows and low lines.

For the same fine grid, the lazy and eager maximum searches buy the same original rows in the same order. At any original purchase, no other real fine upper can exceed the popped fine upper, because every hidden current upper dominates it. If another real fine upper ties and has smaller ID, its current upper is larger or it wins the equal-upper ID tie. It would have been processed first. Updating the common incumbent and repeating proves the order claim. This also handles the second head after sharing first-head original keys.

Let $T=2^{53}$, $m_h$ be the true maximum, and $w_{hi}=\exp(2^e(d_{hi}-m_h)/\sqrt{128})$. For a supplied integer mark $J_i\in\{1,\ldots,T\}$, the first-level hit test at integer threshold $t\in\{1,8\}$ is $J_i\le\lfloor T w_{hi}/t\rfloor$. The same integer is used across the native heads and both levels. For either local upper dot, clamp its exponential to one before forming the outward proposal. Monotonicity proves every true hit passes both proposals. A purchased original key can replace its envelope by its exact dot for all heads. The retained window is acquired directly. Every coupled finite tape yields the same true identifiers and original dots as the dense comparison.

An independent finite uniform per pool row gives an exact expectation. Let $p^C_i,p^F_i,p^*_i$ be the maxima across heads of their coarse, fine and true integer inclusion probabilities at this threshold. The maximum implements a union on one shared row mark. Let $E$ be the original keys already acquired and $B$ the low lines already acquired during maximum preparation. Then the expected additional reads of the three types are

$$
 \sum_{G\notin B}\Big(1-\prod_{i\in G}(1-p^C_i)\Big),\qquad
 \sum_{i\notin E,\ i\in P}p^F_i,\qquad
 \sum_{i\in P}p^*_i.
$$

One low line costs 128 bytes, each original K or V costs 256. The mandatory header/summary/ID reads and all exact tail K/V form the additional fixed bill. A fine hit in a previously unbought page automatically triggered its containing coarse event, so the middle sum needs no extra conditional factor. The line probabilities have exact common denominator $T^4$. The global-compression control changes only the eager index bytes. Equal original probe addresses also preserve the source-bill difference under a common source format with separate source/index staging.

As a four-row example, take coarse union probabilities $1/2,1/4,1/8,0$. The line is reached with probability $1-(1/2)(3/4)(7/8)=43/64$. The expected number of proposed rows is $7/8$, which would overprice that one line if used as its reach probability. At a flat zero query and first threshold one, all pool rows are hits. The result size and this reader's original row purchases then grow linearly.

For each nonzero integer deficit the code encloses $T\exp(-2^e g/\sqrt{128})$. Directed Decimal multiply/divide surround the argument. Adjacent Decimal numbers around the correctly rounded square root and exponential enclose their exact values. The program requires both endpoint floors to agree and handles the exact maximum separately. Continuous upper caps use $\min(T,\mathrm{floor}+1)/T$. No binary64 exponential decides an inclusion atom. The fixed SHA-256 table exercises original source loads, IDs and dots. Its particular deterministic law is separate from the independent-mark expectation. [Implementation](replay.py) · [Li's finite-mark and specified-hash distinctions](../scope/README.md)

## Continuous categorical occupancy

For the optional categorical interpretation use integer caps $c_i\ge w_i$ in common weight units and the reviewed exact rejection protocol. Draw an address proportional to $c_i$, then accept it with probability $w_i/c_i$. A fine-cap coin can precede the original-weight coin inside a coarse proposal. Conditional on acceptance the law is $w_i/D$, where $D=\sum_i w_i$. The separately paid extrema line fixes the ordinary iid count before drawing. Its 5% original-RMS and simultaneous risk guarantee is the previously reviewed writer-extrema result. This local calculation does not implement the fair-bit continuous rejection loop or time an output. [Reviewed ordinary draw count](../norm-sampling/comparisons.md) · [Independent review](../review/norm-sampling/review.md) · [Exact rejection coins](../categorical/proof.md)

For a group $G$ of rows probing the same field, write $W_G=\sum_{i\in G}w_i$ and $C_G=\sum_{i\in G}c_i$ at the stage that requires that field. In one accepted-draw cycle a probe in $G$ and an acceptance outside $G$ are disjoint events. Their probabilities are proportional to $C_G$ and $D-W_G$. All other proposals restart the comparison. Thus the probability of avoiding the field through $L$ acceptances is

$$
 \left(\frac{D-W_G}{D-W_G+C_G}\right)^L.
$$

Use coarse caps for a low line, fine caps for a singleton original key, and original weights for a singleton accepted value. Multiply miss probabilities across the two independent head batches and subtract from one. The raw-value law alone would omit rejected-proposal K. The stored probability intervals use the true weight tick floors/ceilings. Repeated squaring rounds every product outwards on a $2^{-64}$ grid. Exact endpoint sums and outward integers, separate from rounded displays, appear in the receipts.

## Deterministic ordinary mass and original-RMS closure

Use $T w_i$ as unnormalized weights. For each retained row $i$, let $a_i=\lfloor T w_i\rfloor$, and put $a_i=0$ outside. Write $A=\sum_i a_i>0$, $u_i$ for an outward true-weight cap in these units, $U=\sum_{i\notin O}u_i$, and $E$ for $U$ plus the summed upper rounding allowances on retained rows. The ordinary unopened mass fraction is at most $U/(A+U)$. The exact integer condition $39U\le A$ certifies a fraction at most $1/40$. It does not by itself give 5% original-RMS error for arbitrary values.

Let $D=\sum T w_i$, $p_i=T w_i/D$, $p'_i=a_i/A$, $y=\sum p'_i v_i$, and $M^2=\sum p_i\|v_i\|^2$. Since $a_i\le T w_i$, one has $p'_i\le(D/A)p_i$ and

$$
 \chi^2(p'\|p)\le D/A-1\le E/A,\qquad
 \|y-o\|\le\sqrt{E/A}\,M,\qquad M'\le\sqrt{1+E/A}\,M.
$$

The second inequality follows from Cauchy–Schwarz on $p'_i/p_i-1$, the first from bounding the second density moment by its supremum times its mean. The reviewed BF16-to-FP32 lemma gives $\|\operatorname{RN}_{32}(y)-y\|\le2^{-17/2}M'$, including subnormals. The condition $512E\le A$ therefore gives original-RMS error below 0.05. The implemented converter searches adjacent words and compares the exact rational midpoint, with even ties. [Rounding lemma](../../rolling-pilots/length-scaled-regions/paid-query/proof.md#actual-fp32-certificate)

The value-aware alternative reads the reviewed two-byte norms $s_i$ satisfying $\|v_i\|\le s_i\le k\|v_i\|$, $k=129/128$. A common norm unit cancels below. Let $e_i\ge T w_i-a_i$ be the retained rounding allowance or the unretained cap. Set $B=\sum e_i s_i$, $S=\sum a_i s_i$, $S_2=\sum a_i s_i^2$. Then $\|y\|\le S/A$ and $\sum_i a_i(v_i-y)=0$. The original unnormalized residual norm is bounded by $B+ES/A$. Meanwhile $D\sum T w_i\|v_i\|^2\ge A S_2/k^2$. Hence

$$
 \frac{\|y-o\|}{M}\le\frac{k(AB+ES)}{A\sqrt{A S_2}}.
$$

The reader requires $A>0$, $S_2>0$, $E\le A$, and the squared integer comparison $[500\cdot129(AB+ES)]^2\le(23\cdot128)^2 A^3 S_2$. The unrounded term is then at most $23/500$. Rounding adds at most $2^{-17/2}\sqrt2=1/256$, giving $23/500+1/256<1/20$. These native inputs have positive retained mass and energy at closure. If this gate still fails after every row is retained, the incremental reader has paid all original K/V and applies the mass-only RMS test to those same integer weights. At these lengths $A\ge2^{53}$ and the total rounding allowance is at most $n$, so the fallback passes even when all positive value energies have zero lower weight. The original static diagnostic reports the exhausted value-only condition. Its failure and the corrected emitted words are preserved in the [boundary fixtures](boundary.json). The native integer representation assertions remain a separate supported-input condition. [Scalar codes and their review](../review/norm-sampling/review.md)

## Recovering the eager deterministic decision

The eager reader fixes each head's order after maximum preparation, using the fine integer cap and source-ID tie break. It retains the tail, then opens rows in that order until its chosen condition passes. The lazy reader bounds the *eager fine cap* on every unrefined row. In raw dot units the minimum possible fine support within a four-cell coordinate code is the unrounded coarse support minus $3\sum_j |q_j|s_j/16$. For each positive coordinate choose its lowest fine descendant and for each negative coordinate its highest. The same per-row ceiling and monotone exponential ticket map preserve the bound. This lower endpoint describes the eager cap. It is not a lower bound on the actual weight used for certification.

At a fixed retained prefix every stopping predicate above is nonincreasing in the omitted cap and omitted cap-weighted norm sum. An upper-endpoint pass certifies the desired result. A lower-endpoint failure proves the eager reader must take another row. An ambiguous gate refines a low line. The best-first rank heap returns the next eager row, using the same tie argument as the maximum search. Equality of upper and lower ticket bounds fixes a cap without buying the corresponding low line. Induction gives the same retained ID order, original rows and rounded FP32 words as the eager reader. There are finitely many lines and rows. The native replay also checks this equivalence directly and evaluates every issued word against dense original weighted numerator and energy enclosures. The full-key control pays for all original dots and sorts by those exact dots, which is a different, often stronger order. [Separate cold closures](adaptive_closure.py) · [Full-key control](all_keys.py)
