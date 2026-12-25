# Independent check of the two-law grid separation

**Verdict.** I support the [supplemental example](../moment/review.md#supplemental-two-law-example-with-a-specified-grid) at SHA-256 `b0cba4e0a26770ca25a309327958d09b874f406d8b4f31831226ec07f7d6b97b`. At $h=9/50$ with $L=91/500$, the full law has first loss strictly above $L+2^{-120}$ for every feasible code in the entire entry box. The empty law has a feasible grid code strictly below $L+2^{-121}$. Both laws are feasible on the common grid of step $2^{-160}$ in $[-17425,17425]$. The lower bound allows arbitrary joint stochastic message selection. The upper witness uses a deterministic separate sender, which is also admissible in that model.

This Codex audit uses base `40977a9`, the [book contract](../../shared/theory/forced-budgets.md#contract) and the [circle construction](../../shared/theory/moment-budgets.md#keeping-the-labels-balanced). The [input manifest](inputs.sha256) fixes the evidence. The assignment costs seven bits, counting all Cartesian triples. One public decoder is chosen before the draw. Randomization over decoders and per-draw side information fall outside this contract.

## Source and observables

With $N=10,R=3,p=4,q=32,K=33$, the exponents in the two exchanged groups are $0,11,22$ and $1,12,23$. Exponents $29,30,31$ split the final copy. In units of $1/180$ there are 29 main atoms of weight three, three of weight one and three auxiliary atoms of weight 30. The auxiliary right exponents are $0,5,0$. The swap preserves the main signal list with weights and every address mass. This suffices for the separate input laws and joint singular spectra since the tag columns are orthonormal before scaling.

For a fixed main signal, each matrix entry uses frequencies $0,1,-1$ in the right label. The [replay](check.py) groups the two laws' signed differences by signal and by exponent after multiplying by each mode from $-2$ through $2$. The coefficients agree around each three-point coset and sum against roots to zero. For mode three, weighting by $f_2$ leaves $7/100$ at exponent zero and $-7/100$ at exponent three. Taking real parts gives the stated positive degree-four difference. The row and column indices of $X$ and $Y_1$ in the example extract the claimed coordinates.

## Could rare messages avoid the obstruction?

Take $M=17424$, $A=M+1$, $\tau=2^{-60}$ and $\epsilon=\tau^2$. Suppose $D_1\le L+\epsilon$ and $D_2\le h$ under the full law. Each atom has a message with first squared error at most 180. Call a triple close when its first error norm is at most $2q$. Distinct row or address labels have separation at least $M/K$ in the two-label singular value test, since $K$ is odd and the unit-vector determinant has magnitude at least $2/K$. This exceeds the combined error $2\sqrt2 q$ of two close predictions. Contracting the two full tag blocks separately preserves the rank bound five for any common word. Thus close messages on different rows need different shared indices, and different addresses need different first private indices. The 128 triples force $(4,32,1)$ and exactly one close triple on each atom.

Let $P$ project onto the main shared range. Use squared projection residuals $r_i$ on the main row and zero on auxiliary rows. For each message with squared errors $d_i$ define $u=d_1-r_1+(d_2-r_2)/10$. On a close triple orthogonality gives nonnegative differences for both tasks. The close witness gives $r_1\le180<2q^2$. On any wrong triple $d_1-r_1>4q^2-2q^2$ and $r_2\le2$. Even when the second error decreases, $u\ge|d_2-r_2|/10$ holds, and on a wrong triple $u>2q^2-2$.

The main Gram at price $1/10$, multiplied by 20, has eigenvalues $10M^2$ on the three tag directions $C$, five on $e_0$, four on $Z=\operatorname{span}(e_1,e_2)$ and zero on the complementary space $O$. Thus $\mathbb E(r_1+r_2/10)\ge1/5=L+h/10$. It follows that $\mathbb E u\le\epsilon$, $h-10\epsilon\le D_2\le h$ and $|\mathbb E r_2-h|\le20\epsilon$. Wrong triples together carry probability below $\epsilon/(2q^2-2)$. The joint mass of each atom and its close triple exceeds $1/360$. Dividing the excess allowance by this mass bounds each close first prediction's distance from $PF$ or the auxiliary $F$ by $\sqrt{360}\tau<20\tau$.

## Stability and the shared private column

Write $Q=C\oplus\mathbb R e_0$. Subtracting four from the scaled residual gives
$$
(10M^2-4)\operatorname{tr}_C(I-P)+\|(I-P)e_0\|^2
+4(5-\operatorname{rank}P+\operatorname{tr}_O P)\le20\epsilon.
$$
The identity follows by summing the omitted diagonal weights and using $\operatorname{tr} P=\operatorname{rank}P$. It forces rank five, $\operatorname{tr}_Q(I-P)\le20\epsilon$ and $\operatorname{tr}_O P\le5\epsilon$. A unit null vector in the six-dimensional $Q\oplus Z$ has squared $Q$ component at most $20\epsilon$. Its normalized $Z$ component $z_0$ then satisfies $\|Pz_0\|^2\le20\epsilon$ by subtracting its projection onto that null vector. Let $P_*$ keep $Q$ and the perpendicular direction $w$ in $Z$. Equal ranks give
$\|P-P_*\|_F^2=2\operatorname{tr}(P(I-P_*))\le50\epsilon$.

Since $\|g\|^2/2=1$, replacing $P$ by $P_*$ changes the expected second residual by less than $8\tau$, to $w_2^2/2$. Hence $|w_2^2-9/25|<17\tau$. With $w_1\ge0$, factorization gives deviations below $22\tau,29\tau$ from $4/5,3/5$ for $w_1,|w_2|$. Both signs of the linked first vector occur under the full law. The opposite sign to $w_2$ gives $|w^\top f|<(3\cdot22+4\cdot29)\tau/5<37\tau$. Its private last column $v$ satisfies $\|Uv\|<65\tau$ after including the projection and prediction errors.

The conditioning test uses the same main word $U$ for the $e_0$ and $e_2$ addresses. Right compression of the first six columns by the address is a contraction. For the $e_0$ address $j$ keep the three compressed columns and the last column. Append the last column at the $e_2$ address $k$. The resulting square matrix satisfies $\|S\|_F^2\le\|V_j\|_F^2+\|V_k^{(7)}\|^2\le40A^2$ using one-based column numbers. The compressed true matrix $T$ has orthogonal columns of lengths $M,M,M,1,1$. Its projection $P_*T$ has least singular value $|w_2|>9/16$. The two prediction errors and the change of projection give $\|US-P_*T\|_{\rm op}<(40+8M)\tau<1/16$. Therefore $S$ is invertible and $\|S^{-1}v\|\le2\|Uv\|$. Since $\|S\|_F,\|U_{\rm aux}\|_F<7A$, the linked auxiliary output has norm below $7\cdot14\cdot65 A^2\tau<1/2$, yet its distance from the unit target must be below $20\tau$. This contradiction allows arbitrary off-diagonal entries in all competing books.

## Two checks of rounding

The replay multiplies the rounded signal factors in integer units of $2^{-160}$. It uses the stated $3(2(M+1)\eta+2\eta^2)^2$ upper bound for the squared tag error, with $\eta=2^{-161}$. This follows by expanding the three repeated outer products, whose factor errors have norms at most $\sqrt2\eta$. The second private word has zero tag coordinates. For the full law at budget zero, the two opposite coefficients $\pm5/3$ round to exact opposites and the second word keeps signal coordinates $(1,1)$. All second predictions stay exact.

A separate estimate covers simultaneous rounding of every entry without evaluating any circle coordinate. In the empty witness use $b=1/3-2^{-130}$ and $w=(x,y)=((1-b^2)/(1+b^2),2b/(1+b^2))$. The linked first coefficient $\alpha$ exceeds $12/25$ since $x>4/5$ and $y>0$. Thus the auxiliary coefficients $1/\alpha,-x/\alpha$ lie inside the cap, as do all other entries. Before rounding, the second slack $s=h-y^2/2$ lies strictly between $2^{-131}$ and $2^{-130}$, and the first excess over $L$ equals $s/10$. The exact residual norm on every draw is at most $\sqrt2$. For either product the Frobenius change is bounded by
$$
d=40(2A\eta+\eta^2)
$$
by expanding both perturbed factors and using $\sqrt{45\cdot35}<40$. The change of either squared loss is at most $4d+d^2<2^{-138}$. This preserves the stated strict inequalities. The grid has $2A\,2^{160}+1$ levels, requiring 176 bits per public scalar before packing.

## Reproduction and limits

I replayed the supplied example script and the independent check with Python 3.11.15 and the standard library. Both matched their transcripts. Run these commands from the project root.

```sh
review=artifacts/tc-overnight/reviews/gridcheck
target=artifacts/tc-overnight/reviews/moment
shasum -a 256 -c "$review/inputs.sha256"
(cd "$review" && shasum -a 256 -c SHA256SUMS)
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python3.11 -B "$target/check.py" | diff -u "$target/check.txt" -
python3.11 -B "$review/check.py" | diff -u "$review/check.txt" -
```

The replay checks arithmetic. The universal lower bound follows from the proof. No grid enumeration or measured performance claim enters this audit. The example supplies a specific finite alphabet for a pair in the vector quantization and factor reuse part of [GF](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md). The minimum necessary precision, the two exact grid optima and the full GF criterion remain open here.
