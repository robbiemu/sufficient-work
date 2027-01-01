# How much can a handful of rows settle?

Let the supplied table $A$ be a raw sign Hadamard of dyadic order $d$. For the flat sign problem measure a peak as a **fraction of the full absolute sum**, $\|Az\|_\infty/d$ for $z\in\{\pm1\}^d$. On the actual unit flat input the raw peak is $\sqrt d$ times this fraction. Our application to the [sharp HS bound](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) is to inputs with a small coefficient on a dense tail.

* At any fixed bank, the zero-read regime ends with a jump. Until more than $d/2$ scalar reads there is a possible history with **every sign row** still available. This holds even when the absolute-sum excess above the peak threshold is arbitrarily small.
* One whole row gives flat fraction $1/2$. Even four adaptive whole rows and $o(d)$ additional scalar reads cannot guarantee a constant improvement.
* **Any five distinct whole rows** give flat fraction at most $11/24$ in deterministic linear work at large widths. They need no special labels or supplied structure. On a dense input with one spike this reaches the sharp HS peak in linear work, while treating the unread entries as independent would require quadratic probes.

This asks how early orthogonality improves the [earlier stopping rule](../hs-transcripts/stopping.md). A proposed explanation in terms of a few row moments has to work also when four rows have a large product correlation. That case needs a different choice of mask.

## The first nontrivial certificate

For $d\ge2$ assign distinct newly touched row labels to the first $d/2$ rows and column labels to the first $d/2$ columns, in order of discovery. Answer from a fixed order-$d/2$ Walsh table $U$. These answers can be continued as long as each axis uses at most $d/2$ labels. Complete the table in this new order by
$$
                         \begin{pmatrix}U&U\\ V&-V\end{pmatrix}
$$
with arbitrary sign Hadamard $V$ of the same order. Choose the first row of $V$ arbitrarily by signing columns. Also sign the entire untouched right half of the large table's columns arbitrarily. Thus the same unused physical row can be any prescribed sign vector in a completion. The argument permits off-support and adaptive reads.

In the [transcript objective](../../records/84d75d8b-94f4-457c-8443-2dd70bbeb688.md), $D_X$ on this path equals $\max_i\|u_i\|_1$ for the bank of unit vectors or zeros. For any mask, align that row with a maximizing signed input. Hence **every** bank either needs no probes or has worst-case depth at least $d/2+1$. For example, for one indicator of size $\lfloor2\ln(4d)\rfloor+1$ this and the [linear upper bound](../hs-transcripts/stopping.md) give $\Theta(d)$. The argument is stronger at the transition than the [mass-weighted width bound](mass.md), which continues growing at larger excess.

## One to three whole rows

For $4\mid d$, take a known row and reverse any $d/4$ of its signs. Its own correlation with this word is $d/2$, and any other row's is at most $d/2$ by orthogonality. The optimum after one, two or three complete rows is exactly $d/2$ in raw units, **on every attainable such transcript**.

To see the lower bound, it suffices to treat three rows, completing fewer to three in any way. Multiply all columns by the first row's entries, absorbing this change in the candidate sign word. The rows are now $1,u,v$. The four cells of fixed $(u,v)$ have equal size $n=d/4$ by orthogonality. For any word $z$, write $a_{uv}$ for the mean of $z$ on a cell and $b_{uv}=uv\,a_{uv}$. Denote the ordered four values by $b_1\le b_2\le b_3\le b_4$. The largest absolute correlation fraction on the observed rows is
$$
                     M=(b_4+b_3-b_2-b_1)/4.
$$
Indeed $uv$ times the three known rows give all the two-against-two splits up to sign.

In each cell a fourth row can have mean $uv\,t$ for **any** common $t$ on the mesh $-1,-1+2/n,\ldots,1$. Its signs can be placed arbitrarily subject to those means. For a construction use column labels $(u,v,w)$ with $w$ an $n$-ary Walsh label. Start with the full Walsh characters. Multiply all rows having the factor $uv$ by a common function $\xi(w)$ of mean $t$. Inner products within that class are unchanged and across classes they vanish on summation over $u,v$. Permute the columns within each cell. This is the transposed [quartic modification](rechoose.md#the-decision).

Take $t=b_2$. Match the candidate as often as possible in each cell. The fourth row attains correlation fraction
$$
                        1-\tfrac14\sum_j |t-b_j|=1-M.
$$
One of $M,1-M$ is at least half. Equality of the two can occur, for example for the word with signs $+,+,+,-$ on the four cells.

## Why even four adaptive rows can fail

Allow $q=o(d)$ extra entries anywhere before, between or after four requests for complete rows. Even with free computation the worst-case correlation fraction is at least
$$
                           1/2-O((1+q)/d).                         \tag{1}
$$
The answers force one proposed word at a time to be unsafe. They need not give a single completion defeating every word.

**An eight-cell calculation.** Index by $x=(u,v,w)\in\{\pm1\}^3$. Let the columns of $R$ be the characters $1,u,v,w$, those of $G$ the columns of $R$ multiplied by $uvw$. For a vector $a$ of eight cell means,
$$
 a\in[-1,1]^8,\quad \|R^\top a\|_\infty\le4
      \quad\Longrightarrow\quad \min_{\|b\|_1\le1}\|a-Gb\|_1\le4 .   \tag{2}
$$

First the polytope on the left has only sign vertices. Two distinct tight signed columns $c,e$ with $c^\top a=e^\top a=4$ agree on four positions. Equality in $(c+e)^\top a=8$ saturates every such coordinate. Thus on any fractional positions every other tight column is opposite the first. The restricted active constraints have rank at most one, so a vertex has at most one fractional coordinate. A single fractional position is impossible by parity of the remaining seven signs in a tight sum.

At a sign vertex the distance on the right is $8-\|G^\top a\|_\infty$, since each coordinate of $Gb$ belongs to $[-1,1]$. The eight Walsh sums are congruent modulo four and have squared sum 64. If they are two modulo four, some magnitude exceeds four, necessarily in $G$. Otherwise if $G^\top a=0$, the sign vector is affine in $u,v,w$. Squaring and comparing mixed and linear coefficients shows it must equal a signed column of $R$, impossible. Thus $\|G^\top a\|_\infty\ge4$ also in this case. Convexity gives (2).

**Answering scattered reads online.** Put $n=d/8$. Ignore repeated whole-row requests, padding to four after selection if needed. Give each column touched by an extra scalar probe a distinct permanent slot $t$ in an order-$n$ Walsh matrix. Use at most $q<n-4$ such slots. Before the first whole-row request assign distinct Walsh labels $p$ to rows touched by extra probes, answering by $W_n[p,t]$. On the first whole-row request give that row a fresh label if needed. Call it $p_*$. Give its entries the signs $s_j=W_n[p_*,t]$ on all assigned columns and arbitrary signs elsewhere. In every other previously touched row replace $p$ by $p\oplus p_*$. All such labels are nonzero. In columns multiplied by $s_j$ the subsequent rule is simple.

* The first requested row is constant one. Give any newly touched partial row a fresh nonzero label and answer extra probes in partial rows by $W_n[p,t]$ in these normalized coordinates.
* On each further whole-row request refine the existing cells into two equal parts by the new signs. If this row had a label $p$, require its new signs to be $W_n[p,t]$ on all assigned columns. Otherwise the split is free. Each of the final eight cells has size $n>q$, so every split fits. A probe in a row already given in full just returns its known entry.

At the end the four complete rows are $R$ on eight equal cells. Fill each cell with the slots $t$ in any order extending the assigned slots. At each slot choose an order-eight Hadamard whose row functions $F_{t,k}(x)$ are the four columns of $R$ followed by any signed permutation of the four columns of $G$. Complete with rows
$$
                 W_n[p,t] F_{t,k}(x),\qquad (p,k)\in[n]\times[8].
$$
This is Hadamard by summing over $x$ first. The complete rows use the constant Walsh label with the first four functions. Every unpromoted partial row uses its nonzero label with the constant function. All row addresses fit. Restore the column signs $s_j$ at the end.

For a candidate word absorb the column signs and take its cell means $a$. If none of the observed rows gives fraction at least half, use (2). The vector $Gb$ is a mixture of the eight signed columns of $G$. Round its probabilities to multiples of $1/n$ summing to one by distributing remaining counts among largest fractional parts. Each mean changes by at most $8/n$. Use the indicated characters at successive slots in **one** free row, with constant Walsh label. Match the signs of the word within each cell as closely as possible. Ignoring the assigned slots would attain correlation fraction $1-\|a-Gb\|_1/8-O(1/n)$. Putting each of at most $q$ assigned columns back into its slot uses at most $q$ transpositions in total, losing at most $4q/d$. This proves (1). In particular any constant improvement beyond half with at most four whole rows needs $\Omega(d)$ more scalar probes.

## Five rows always improve the guarantee

Let $r_1,\dots,r_5$ be any five measured rows. All correlations in this section are empirical means over columns. Put $t_i$ equal to the mean product of the four rows other than $i$.

**Small quartet correlations.** If every $|t_i|\le1/12$, independently orient the five rows so the resulting $S=\sum_i t_i$ is nonpositive. Some orientation works by averaging over the 32 choices. Continue using $r_i,t_i$ for the oriented values. Take $z$ the majority of the five rows at each site. Its correlation with row $i$ is
$$
                   \frac38+\frac{4t_i-S}{8}.
$$
Indeed the majority on five signs is $3/8$ times their sum, minus $1/8$ times the sum of triple products, plus $3/8$ times the fivefold product, as checked by the number of minus signs. Use orthogonality on multiplying by $r_i$. Each magnitude is at most $3/8+7/96<11/24$.

Every other row is orthogonal to $\sum r_i/3$. Its absolute correlation with $z$ is at most the mean absolute distance of $z$ to that vector. The fraction where $|\sum r_i|=3$ is $(5-3S)/16$. For example, average the indicator of this event over the observed columns after expanding it on five signs. Its constant coefficient is $5/16$, each fourfold coefficient is $-3/16$, the pair terms vanish on averaging and the odd terms vanish by symmetry. The distance is zero on this event and $2/3$ everywhere else. This gives
$$
                           11/24+S/8\le11/24.
$$

**A large quartet correlation.** Otherwise take the indicated four rows and orient their product to be negative on a fraction $p>13/24$ of columns. Up to common negation there are four patterns of each product sign. Within each type the four patterns occur equally often. This follows on making the first sign positive, since the three remaining bits have zero singleton and pair means by orthogonality. Thus the negative type has absolute sum two, and in the positive type the absolute sum is four on one pattern, zero on three.

Use $f=\sum_{i=1}^4 r_i/2$, renumbering the four. In the negative type $f$ is a sign. Choose $z$ to be $f$ there if $p\le2/3$. For $p>2/3$ reduce its mean agreement by flipping an equal number in each of the four patterns, chosen so the contribution of these sites to the mean of $zf$ is $p'\in[2/3-8/d,2/3]$. Otherwise put $p'=p$. On the type with positive product take $z=\operatorname{sign}f$ at absolute sum four. At each tie pattern balance the signs of $z$ relative to the first row within one count.

The mean of $|z-f|$ is $1-p'$ including the cost of two per flip. Hence each row outside the quartet has absolute correlation at most $11/24$ for sufficiently large $d$. A measured quartet row has correlation
$$
                      p'/2+(1-p)/4+O(1/d).
$$
Indeed the negative patterns have three signs agreeing with their majority and one opposing, uniformly over the four possibilities. The tie rounding costs at most $3/d$. The displayed main term is at most $5/12$ in both cases. This completes the linear algorithm. All estimates hold, for instance, at dyadic $d\ge128$.

## A sharp HS application on genuinely dense inputs

Suppose one unit input has $|x_j|=\beta+e_j$ with $\beta\ge0$. Absorb its coordinate signs into the mask. The five-row construction certifies the HS threshold $\lambda=\sqrt{2\ln(4d)}$ whenever
$$
                      (11/24)d\beta+\|e\|_1\le\lambda.                 \tag{3}
$$
One can minimize the left side over $\beta$ by an order statistic. For a bank, the same test works separately at the bank threshold with one common sign pattern for the inputs up to label signs, or with any common pattern if $e$ is measured on the reoriented entries. It uses $O(md)$ additional operations given the centers.

For example fix $2<C<24/11$, set $\beta=C\lambda/d$ and give one site the value $\sqrt{1-(d-1)\beta^2}$ instead of $\beta$. Then $\|e\|_1\le1$ eventually. This input pays $\Theta(d)$ probes and has a deterministic linear-time selector. Four whole rows even with interspersed $o(d)$ extras would yield peak at least $(1/2-o(1))d\beta-1>\lambda$ on some completion. Hence **five is the exact minimum whole-row count** at this allowance with sublinear extra probes. If every unseen entry were instead free, each row would have to expose at least $d-1-\lambda/\beta$ ordinary entries. This would take $\Omega(d^2)$ reads. The comparison holds on arbitrary supplied Hadamards, including every setup read.

An example constant is $C=21/10$. The fifth row is useful here because the fourfold products can certify a majority word by a bound on **all unseen rows together**. It is unnecessary to ask which unseen row is worst. The guarantee is still a fixed fraction of the absolute sum. At $\beta=1/\sqrt d$ with no exception it gives order $\sqrt d$ in raw units, far above the required order $\sqrt{\ln d}$.
