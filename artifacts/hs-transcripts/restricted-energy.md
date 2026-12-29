# One subtotal of squared outputs at a relaxed peak

Use deterministic scalar probes of a raw order-$d$ sign Hadamard $A$, counting setup and allowing unrestricted computation. For a bank of $n\le d$ integer vectors $x_i$ with entries of magnitude at most $d^4$, specify **any subset** $P\subseteq[n]\times[d]$ of the outputs. Put
$$
 L_*=\lceil\ln(128d^2)\rceil,\qquad \epsilon=10^{-14}/L_*^2,\qquad
 z_{ip}=(A(x_i\odot s))_p .
$$
Ask for a list of at most $K$ masks such that on the actual table at least one mask satisfies both bounds
$$
 |z_{ip}|\le B\|x_i\|_2\quad\text{everywhere},\qquad
 \sum_{(i,p)\in P} z_{ip}^2\le(1+\epsilon)
                   \sum_{(i,p)\in P}\|x_i\|_2^2 .                    \tag{1}
$$
The passing mask may differ by completion. Only the list must be common. The second bound compares one subtotal to its fair-sign expectation. For the entire output it is automatic by orthogonality. For general $P$, existence on a known table follows by Markov and a union bound whenever $B\ge\sqrt{2\ln(8d^2/\epsilon)}$.

**Reduction.** Suppose $B,K$ are polylogarithmic in $2d$, (1) costs $\widetilde O(nd)$ probes, and exact forward products by polynomially bounded integer vectors cost $\widetilde O(d)$ probes. Then [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) on arbitrary real banks costs $\widetilde O(md)$ probes at the original peak. All requests are adaptive. The reduction needs no large subspace of directions or common observations across requests. The [scan](../kh-sprint-2026-12-19/h1/scan.md#2-an-exactly-capped-polynomial-in-a-merge-tree) gets a weighted inequality for general affine functions of the rows using the full table. Here (1) tests only ordinary transformed inputs.

## From one subtotal to a short list of directions

Take $N\le 2m$ real unit vectors $v_i$. We will obtain $g=\mathrm{polylog}(2d)$ signs $s_\ell\in\{\pm1\}^d$ with
$$
 \operatorname{avg}_\ell (A(v_i\odot s_\ell))_p^2\le1+10\epsilon
                      \qquad(i\le N,\ p\le d).                         \tag{2}
$$
Each mask in this average is certified by products. Work at sufficiently large $d$. If $m>d$ or the maximum bank length below exceeds $d$, a full scan costs $\widetilde O(md)$ probes and one can sign directly by enumeration.

Round $d^2v_i$ toward zero to $q_i$. First target (2) for $q_i/\|q_i\|_2$. Given any distribution $w$ on the $Nd$ tests, round up
$$
 n_{ip}=\left\lceil\frac{w_{ip}}{\kappa\|q_i\|_2^2}\right\rceil,
 \qquad \kappa=\frac{\epsilon}{Nd\,d^4}.
$$
Thus $\widehat w_{ip}=\kappa n_{ip}\|q_i\|_2^2\ge w_{ip}$ and $\sum\widehat w_{ip}\le1+\epsilon$. Since $\|q_i\|_2\ge d^2/2$, all counts are at most $1+4Nd/\epsilon$. Use their base-four digits. For place $j$ include three copies of $2^j q_i$. If the digit of $n_{ip}$ is $b$, select output $p$ on the first $b$ copies. Include at least the units place for every input. This costs $O(N\log d)$ inputs, each entry at most $d^4$ in magnitude for large $d$.

Run (1). Use $N$ exact products per candidate to choose a passing mask. With $y_{ip}=(A(q_i\odot s))_p^2/\|q_i\|_2^2$, the selected subtotal multiplied by $\kappa$ gives
$$
 0\le y_{ip}\le B^2,\qquad
 \sum w_{ip}y_{ip}\le\sum\widehat w_{ip}y_{ip}
                 \le(1+\epsilon)^2\le1+3\epsilon.                     \tag{3}
$$
The same verified inequalities hold on all remaining completions.

Start with uniform weights. Repeat, multiplying each weight by $\exp(\eta y_{ip})$ and renormalizing, with $R=\max(1,B^2)$ and $\eta=\epsilon/R^2$. Since $e^x\le1+x+x^2$ on $[0,1]$, the logarithm of each normalizing factor is at most $\eta(1+4\epsilon)$ by (3). After $g=\lceil\ln(4md)/(\eta\epsilon)\rceil$ rounds the final weight of any test is at most one, so its average $y_{ip}$ is at most $1+5\epsilon$. Returning to $v_i$ changes each vector by at most $2\sqrt d/d^2$ in Euclidean norm. Each output changes by at most $2/d$ and each square by at most $4/\sqrt d$, proving (2). This is an empirical average over the **chosen** masks. No other masks at the leaf need to pass.

## Using ordinary products in the affine tests

Use the [relative walk](converse.md#spending-the-products) on the original unit inputs $u_i$, treating zeros as zero. At any current state $s$, the tests $c/C$ required there are
$$
 a_{ip\sigma}=U_i+\sigma V_i\odot A[p,:],\qquad
 V_{ij}=\frac{t_{ij}(1-s_j^2)}{C(1-t_{ij}^2s_j^2)},\qquad
 U_{ij}=-t_{ij}s_j V_{ij},
$$
where $\lambda=\sqrt{2\ln(4md)}$, $C=\lceil e^4\lambda\rceil$ and $t_{ij}=\tanh(\lambda u_{ij})1_{\{|\lambda u_{ij}|<2\}}$. As there, $|U_{ij}|+|V_{ij}|\le |u_{ij}|$.

Read one whole row $r_0$ and all columns in $H=\{j:\max_i|u_{ij}|>\epsilon/\lambda\}$. There are at most $m\lambda^2/\epsilon^2$ such columns. On $J=H^c$ we have $\|U_{i,J}\|_2\le\epsilon$. Apply (2) to the nonzero vectors $V_{i,J}$ and $(r_0\odot U_i)_J$, extended by zero and normalized separately. Use the resulting signs on $J$. Since $r_0$ has squared entries one, the test at this row for the second vector controls $U_{i,J}$ itself. For any $a=a_{ip\sigma}$ the triangle inequality in root mean square gives
$$
 \operatorname{avg}_\ell (a_J^\top s_{\ell,J})^2
 \le(1+10\epsilon)(\|V_{i,J}\|_2+\|U_{i,J}\|_2)^2
 \le \|a_J\|_2^2+15\epsilon .
$$
The squared norm difference inside the last estimate is at most $4\|V_{i,J}\|_2\|U_{i,J}\|_2$. An empty request uses arbitrary signs.

On $H$ all tests are explicit. Find a list of $g'=\mathrm{polylog}(2d)$ signs by enumeration with second moments at most $\|a_H\|_2^2+\epsilon$ for each test. For instance clip the squares of independent signed sums at $8L_*$, apply Hoeffding with $g'=\lceil 1000 L_*^3/\epsilon^2\rceil$, and use the fair-sign tail and a union bound over tests and samples to exclude any clipping, for sufficiently large $d$.

Concatenate every pair of light and heavy signs and include both global orientations on $H$. Cross terms cancel. The resulting $2gg'$ directions have coordinate squares exactly one and empirical second moments at most $\|a\|_2^2+16\epsilon$ on every current test. This suffices since $16\epsilon\le (10^8 L C^2)^{-1}$ for $L=\lceil\ln(128md)\rceil$ and $C\le80\sqrt L$. Use that fixed direction count in the walk parameters. The [multiplier, survival, proposal comparison and final rounding bounds](converse.md#spending-the-products) apply unchanged. They require only these second moments and bounded integer products, and make polylogarithmically many steps. This proves the reduction, with no bound on the arithmetic between probes.

## Even half the outputs can matter

Consider [unknown Walsh pairs](pairs.md) at $d=2n$ with $n$ a power of four, all orientations free and one flat unit input (equivalently all ones before normalization). A common mask of peak $\sqrt2$ needs no probes. Give both pair members the same sign from a tensor power of $(1,1,1,-1)$.

Take $P$ to be just the even rows, which use pair sums. If $k$ pairs have opposite signs, Parseval gives total even energy $2(n-k)$. Hence (1) requires $k\ge3n/8$. At $n=4$, equal signs give energy eight on four even rows. Two opposite pairs give energy four.

After at most $n/4$ orientation reads, each candidate meeting the energy requirement still has at least $n/8$ free opposite pairs. Partition the prefixes by their first $\log_2 h$ bits for the least power of two $h\ge16K$. At least $h/16$ cells contain at least $n/(16h)$ such pairs for that candidate, since cells have size $n/h$. Assign a different such cell to each eligible mask. On its cell orient the free pairs to reinforce the fixed contributions to the odd row of prefix frequency zero, doing so independently across cells.

The signed sum in one cell is an average of odd Walsh outputs with appropriate signs, by character orthogonality on the first $\log_2 h$ bits. Hence on this one completion each eligible mask has peak at least $2n/(16h\sqrt d)=\sqrt d/(16h)>B$ whenever $KB=o(\sqrt d)$ at large widths. Thus a cheap HS leaf can still need $\Omega(d)$ more probes for (1), even allowing lists. Reading all orientations is itself cheap. This separates the requirements on a transcript and leaves the general probe cost of (1) open.
