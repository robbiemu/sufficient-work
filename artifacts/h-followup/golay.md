# The cost of tying signs in pairs

For a sign Hadamard $A$ of order $d$ and $m\ge1$ real inputs, write
$B(x)=\|x\|_2\sqrt{2\ln(4md)}$. This is [Sao et al.'s bound](https://arxiv.org/html/2609.05641v1#S7) before dividing by $\sqrt d$. Their theorem assumes power-of-two widths. The upper bound with paired signs below holds at any width. [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) asks to attain it deterministically, charging table access and setup.

**Result.** Fix any matching with prescribed relations $s_{j'}=\epsilon_j s_j$, $\epsilon_j\in\{\pm1\}$, on its pairs. A factor $\sqrt2$ times $B(x)$ always suffices simultaneously. This worst-case factor is asymptotically sharp already for a single vector, with a prescribed perfect matching, on a column permutation of Walsh. A menu fixed before the table and bank are supplied can fail even if the algorithm sees everything before choosing from it. This is a restriction on the signs it may return. It gives no probe lower bound on unrestricted selection.

## What transfers from the Christmas paper?

[Lluis Eriksson, AIRR v1, deposited 25 December 2026](https://airr.science/papers/ARR-2026-75WS8EBMVT80ZAJD/), studies a skew word of odd length with $s_{-j}=(-1)^j s_j$. We use the [PDF](https://airr.science/papers/ARR-2026-75WS8EBMVT80ZAJD/ARR-2026-75WS8EBMVT80ZAJD-v1.pdf) as a lead. None of its asymptotic claims is needed below.

* Odd-lag cancellation pairs $j$ with $-j-u$ in the lag-$u$ autocorrelation. Their summands differ by $(-1)^u$. In the Fourier modulus square, all terms of the same lag share a character. In a general row square they carry weights $A_{p,j}A_{p,j+u}x_jx_{j+u}$ that need not agree under reflection.
* Section 4, equation (11), uses a full cyclic sum of a linear character after differencing a quadratic phase. Units modulo the odd coprime periods exclude every nonzero shift. Sections 5–6 use oscillatory integrals. Row orthogonality alone supplies neither of these structures.
* The counting and dyadic rounding in Lemma 8 apply to arbitrary bounded matrices. Lemma 9 uses reflected pairs and then recovers a continuous polynomial from a grid by convolution. For the former, stack rows $A_{p,j}x_{i,j}/\|x_i\|_\infty$ for nonzero inputs. The first estimate gives an existence bound $C(md^2)^{1/4}\|x_i\|_\infty$ on raw sums. It can miss the required scale for sparse inputs, and the label-class argument gives no near-linear implementation. Even input-sparsity time on an explicitly stacked dense matrix would charge $md^2$ entries. See also [Jain, Sah and Sawhney](https://arxiv.org/abs/2206.04549).
* We test retaining the reflected **output** relation. For an even width one can leave the center and one padded coordinate free. The counterexample uses only paired positions. It says nothing against the original paper's odd-length unweighted Fourier claim.

## Small test

Let $d=2^k$. On $k$ distinct prescribed pairs assign Walsh column labels $v_i,v_i+e_0$, using $v_0=0$ and $v_i=e_i$ for $1\le i<k$. Fill the other labels bijectively. Put weights $(1,\epsilon_i)$ on each chosen pair and zero elsewhere. If the first signs are $a_i$, take row $y$ with $y_0=0$ and $(-1)^{y_i}=a_0a_i$ for $i>0$. All $2k$ terms align, giving peak $2k$. This exceeds $2\sqrt{k\ln(4d)}$ at $k=5$ and falls below it at $k=4$.

Run `python3 -B artifacts/h-followup/golay_check.py`. At width 32 all 32 linked assignments on the support give 10 against a limit of about 9.851. Of the 1,024 unrestricted assignments, 640 reach peak 6, 320 reach 8 and 64 reach 10. Unused signs never affect the sums. The code uses alternating pair ratios as in the paper.

## Why the sharp loss is exactly a factor of square root two

**Upper bound.** Use independent fair signs for the pairs and the singletons. In any row the sum of squared combined coefficients is at most $2\|x\|_2^2$, by $(a+b)^2\le2(a^2+b^2)$. The exponential moment bound for independent signs gives tail at most $2\exp(-t^2/(4\|x\|_2^2))$ for nonzero $x$. At $t=\sqrt2 B(x)$ the union bound over $md$ rows is at most $1/2$. This proves existence only.

**A set of distinct Walsh columns.** Take $n$ large, $K=n^2$ and
$$
t=\sqrt{2K(n\ln2-6\ln n)}.
$$
There are distinct $v_1,\ldots,v_K\in\mathbb F_2^n$ such that for every $a\in\{\pm1\}^K$ some $y$ satisfies
$$
\sum_i a_i(-1)^{y\cdot v_i}\ge t. \tag{1}
$$
This is a binary linear covering argument. For background on covering radius see [Bazzi](https://arxiv.org/abs/1707.06628). We give the details because distinct column labels and full coverage matter here.

Let $p$ be the probability that $K$ independent fair signs sum to at least $t$. For the smallest integer $h\ge t$ with $h\equiv K\pmod 2$, Stirling's bounds give
$$
p\ge 2^{-K}\binom K{(K+h)/2}
\ge c K^{-1/2}\exp(-h^2/(2K)-O(h^4/K^3))
\ge c' n^5 2^{-n}.
$$
Indeed the entropy loss at bias $u=h/K$ is $((1+u)\ln(1+u)+(1-u)\ln(1-u))/2=u^2/2+O(u^4)$. Here $h=O(n^{3/2})$, so the fourth-order term in the exponent is bounded and rounding changes the quadratic term by $o(1)$.

Build an $n\times K$ binary generator. First use $r=\lceil\log_2 K\rceil$ rows encoding distinct column indices. Say a target is covered when its correlation with some sign word in the row span is at least $t$. The zero word alone covers fraction $p$ under the binary-to-sign map. If the uncovered fraction is $u$, adjoining one uniform generator row leaves expected fraction $u^2$ because the new covered set is the union of the old set and a uniform translate. Choose a row at most this expectation each time. After the $n-r$ remaining rows, the uncovered fraction is at most
$$
(1-p)^{2^{n-r}}\le\exp(-p\,2^{n-r})\le\exp(-\Omega(n^3))<2^{-K}.
$$
It is therefore zero. The columns remain distinct and give (1). This construction does not claim efficient search.

**Two consequences.** With $d=2^n$, one unrestricted input supported with unit weights on just those $K$ columns forces peak at least $t$. Thus even the unrestricted HS leading constant is sharp in the worst case. With $d=2^{n+1}$ instead, use the pairs $(0,v_i),(1,v_i)$ with weights $(1,\epsilon_i)$. Rows $(0,y)$ now force peak at least $2t$ under the prescribed relations. For $m=1$ its ratio to $B(x)$ tends to $\sqrt2$.

**A menu of choices.** Fix $1\le L\le d/(32n^{12})$ matchings and all their pair signs in advance, each matching leaving at most two singletons. Take $m=L$. Greedily select $K$ pairs per matching disjoint from all previously selected coordinates. At most $2LK$ pairs in a new matching can touch a used coordinate. Assign each block the labels $(0,v_i+b),(1,v_i+b)$ using one translation $b$ per block. Fewer than $LK^2<2^n$ translations are forbidden by earlier labels. Complete the column permutation. Give each block its own input as above. Translation only adds a common sign in its witness row. Whichever matching the selector honors, its corresponding input forces peak at least $2t$ in absolute value. Since
$$
\ln(4Ld)\le 2n\ln2-12\ln n-\ln2<t^2/K,
$$
this violates $B(x)$ for all sufficiently large $n$. For $L=d^{o(1)}$ the lower ratio still tends to $\sqrt2$. Choosing new relations as a function of the supplied data falls outside this obstruction.
