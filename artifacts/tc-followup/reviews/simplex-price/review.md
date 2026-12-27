# Why the fifteenth axis is necessary

**Supported.** This internal Codex audit checks [the simplex price](../../axes/simplex-price.md) at SHA-256 `8b6e9f9c86825073699c6f119b6a124e8e142e86b442af3c6130b74920ce7cf4`. Equation (33) and its equality characterization hold. At the second floor $495/256$ the fifteen-axis example attains first loss $10875/4096$. I also reproduced the [four-coordinate check](../two-product/review.md) for [(32)](../../axes/two-product-obstruction.md).

## Length and rigidity

After deleting zero rows, the five-vertex isometry has $p\ge4$, row lengths at most one and squared lengths summing to four. A unit jump after position $j$ among $n$ sorted entries has squared cost divided by centered squared norm $nj(n-j)$. Costs add on sorted jumps, giving the row bound by the triangle inequality.

At $p=4$ use (32). For $p>4$ and $l_j\le2\sqrt{p-1}/p$, the unit normal obtained by projection has component $a=\sqrt{1-l_j^2}\ge(p-2)/p$. The [reflection](../../axes/compression.md#eliminate-one-coordinate-by-a-reflection) deletes that row with remaining growth at most $|z_j|\sqrt{(p-1)(1-a)/(1+a)}$. Strict inequality in the length test saves cost on some edge since the edges span. At the threshold for $p=5$ deletion still gives a lower bound of $401/20$. For $p\ge6$ either strict deletion gives the induction step or summing the row bounds gives at least $2\sqrt{20(p-1)}$. Equality at 20 would require six rows of squared length $5/9$, totaling only $10/3$.

With five lengths above $4/5$, put $b=2/\sqrt5$. A centered unit row has largest magnitude at least $1/2$ by the centered box argument in (32). Orienting any largest entry positively gives $\cos\theta\ge\sqrt5/4$. Incident edges contribute $\sqrt{20}l\cos\theta$. The remaining four entries have centered length $l\sin\theta$. Since $\tan(\theta/2)\le3/\sqrt{31}$ and $\sqrt{12}>69/20>1+\sqrt{180/31}$, their cost covers the loss from the cosine term plus $r=l\sin\theta$.

The shortfall (34) follows by expanding the squares. Write $\delta_i=m_i-b^2$. The line projectors have pairwise inner product $1/16$ off the diagonal. Since $\sum\delta_i=0$, the squared discrepancy is $(15/16)\|\delta\|_2^2$. Each row replacement costs $\sqrt2\,lr$ in Frobenius norm, so $R^2\ge(15/32)\|\delta\|_2^2$. A missing line forces $R^2\ge3/10$ and (34) is at most $121/800$. With every line present once, $\|\delta\|_1\le\sqrt{32/3}R$. Using $|l-b|\le0.11$ and $l+b\ge1.69$ bounds (34) by $110R/169$. Equality forces $R=0$, hence $\delta=0$ and one signed coordinate projection per line.

Each edge lies in $\binom{n-2}3$ five-sets. Equality after summing requires equality on all of them. Three distinct coefficients or two disjoint repeated pairs of distinct values fit into five positions. Thus each nonconstant row has a unique exception with gap $\pm1$. Squared edge lengths give $k_i+k_j=2$, forcing one exception per index across rows. Conversely signed inclusion costs two per edge.

At four vertices the normalized step costs have squares $18,50/3,12$, with sum of costs below $237/20$. Even exact equality at 12 loses rigidity. The three rows $(1,1,-1,-1)/2,(1,-1,1,-1)/2,(1,-1,-1,1)/2$ are centered and orthonormal and cost four each.

## Prices under conditional product means

In the [unclipped ternary model](../../../tc-overnight/shared/theory/nuclear-axes.md#model), integer outputs give $\mathbb E Z^2\ge|\mathbb E Z|$ entrywise. At the second nuclear floor each nonzero oriented entry must saturate a dual contraction, forcing at most one per row and column. The ten distinct positive eigenvalues therefore pin the ten left axes up to signed permutation.

For the remaining isometry $J$ put $H=JD$, $R=R_1^\top$, $a=1/2$, $b=1/128$ and use entrywise 1-norms. For an $R$ column of absolute sum $l$ and maximum magnitude $M$, $lM\ge1$. If $M\le1/\sqrt2$, excess top cost alone is at least $a(\sqrt2-1)>20b$. Otherwise the large entries in all such columns occupy distinct rows. Matching each costs $l-1+2(1-M)\le3(l-1)$ in distance, and $a-3\sqrt{10}b>0$.

For a direct check at **each** fixed $J$, expand $H=(HR)R^\top$. Each $HR$ column costs at most $\sqrt5\|D\|_{\rm op}=5$. Writing $l_j=\|R_{:j}\|_1$ gives
$$
\|H\|_1\le\sum_j l_j\|(HR)_{:j}\|_1\le\|HR\|_1+5(\|R\|_1-10).
$$
Since $a>5b$, minimizing $a\|R\|_1+b\|HR\|_1$ needs a signed permutation on the right and equality in (33). All five remaining axes are used. Subtracting $10245/4096$ from $10a+20b$ gives the stated price. Identity weights and adjacent input rounding attain it with 1050 scalar bits and free real axes.

For private width four, $UU^\top D=D$ preserves $D^\top D/16$. Both widths have squared operator norm $5/16$ and squared Frobenius norm $5/4$ for the first product. The private rotation embeds the transposed rows into four or five coordinates. At width five identity axes attain $15/4$ by (33). At width four (32) gives at least $301/80$, leaving the exact price undetermined. The gap is at least $1/80$ across different payloads of 500 and 480 bits. This excludes a formula using the two output Grams alone. The [full OP4 criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) also asks about rate and transform constraints, clipping and other quantizers.

## Replay

The [exact checks](check.py) test reflected frames on both sides of the deletion threshold, repeated nearest lines, six-vertex restrictions, the dimension cutoff and both prices. These finite examples supplement the proof. Run from the repository root with Python 3.11 and its standard library. [Inputs](inputs.sha256) · [Transcript](check.txt)

~~~sh
set -eo pipefail
q=artifacts/tc-followup/reviews/simplex-price
u=artifacts/tc-followup/reviews/two-product
shasum -a 256 -c "$q/inputs.sha256"
(cd "$u" && shasum -a 256 -c SHA256SUMS)
shasum -a 256 -c "$u/inputs.sha256"
python3.11 -B "$u/check.py" | cmp - "$u/check.txt"
(cd "$q" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$q/check.py" | cmp - "$q/check.txt"
~~~
