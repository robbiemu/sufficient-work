# One free sign can require every row sum

Consider the [sum of positive parts](construct.md#the-operation) with **one integer input and one free sign**. In deterministic scalar probes this is equivalent, up to logarithmic factors and a constant increase of order, to computing all exact raw row sums. It remains so for **any fixed factor $1\le c<2$** in place of $1+L^{-6}$ in the allowed cost. At factor two either sign always works, since the costs are nonnegative.

Write $P(t)$ for the optimal worst-case depth for all sums at dyadic order $t$ and $Q_c(d)$ for the one-sign problem with budget $c\,d^4$ and the other hypotheses of the operation. Then
$$
 P(t)\le O_c(\log(2t))\,Q_c(8t),\qquad
 Q_c(d)\le O(\log(2d))\,P(d).
$$
Also, at **every sufficiently large dyadic order** there is one fixed such input on which the probe cost is $\Omega_c(d\log^2d/\log\log d)$. This includes the original factor $1+L^{-6}$ by taking $c=3/2$ eventually.

For the upper bound evaluate both integer products by signed binary digits. An indicator is half the sum of the all-ones vector and its sign encoding. Column signs are free to simulate and the two costs can be tested exactly. This direction also works in charged near-linear time given charged row sums. With polylogarithmically many free signs, one fixed product and the free columns suffice by enumeration in probes.

## A test whose two diagonal costs are zero

Put $d=8n$, $N=d^4$. Apply the raw order-eight Walsh across eight blocks after a sign Hadamard of order $n$ in each block. The outer rows are indexed by signs $\sigma,\tau,\omega$ and the multipliers on block $(a,b,c')$ are $\sigma^a\tau^b\omega^{c'}$ with binary indices. The four tables at $c'=0$ are Walsh. The others are arbitrary $H_{ab}$. The table is Hadamard by scaled orthogonality and every probe costs at most one private entry. The first column is all ones.

Fix a nonempty indicator $u$ at order $n$. For a positive integer scale $q\le N$ set $C=2q\|u\|_1$, $L=\lceil\ln(128d^2)\rceil$ and $B=LC$. Take all omitted coefficients zero.

| Block | Coefficients |
|---|---|
| $(0,0,0)$ | $-(B+C)$ on the first position |
| $(0,1,0)$ | $B$ on the first position |
| $(1,0,0)$ | $C$ on the first position, the **only** free site |
| $(a,b,1)$ | $q(-1)^b u$ |

The active-to-fixed norm ratio is at most $1/L$. The maximum magnitude is $O(d^5 L)\le d^8$, and $1\le d/L^4$ for large orders. Let $z$ denote the free sign. At inner row $y$ the sum is
$$
 -B(1-\tau)-C(1-z\sigma)
     +q\omega\left[\sum_{a=0}^1 \sigma^a(H_{a0}-\tau H_{a1})u\right]_y .
$$
The private part has magnitude at most $4q\|u\|_1$. Only $\tau=1,\sigma=z$ can give positive values. Summing over $\omega$ gives
$$
                 D(z)=q\|(H_{00}-H_{01}+z(H_{10}-H_{11}))u\|_1. \tag{1}
$$
If all four tables are the same $H$, both choices cost zero. For a second $H'$ let $r=\|(H'-H)u\|_1>0$. Change $H_{00}$ and one of $H_{10},H_{11}$ to $H'$. Changing $H_{10}$ gives costs $2qr,0$ for $+,-$, respectively. Changing $H_{11}$ interchanges them. In either case the fair expectation is $qr$.

## Why the promise survives

Take $n=t$ and $u=\mathbf1$. Run the selector on the diagonal for the following $O_c(\log t)$ scales, each time answering private probes with entries of the same unknown $H$. Take a rational constant $1<\gamma<2/c$ and
$$
 q_j=\lfloor N/\gamma^j\rfloor,\qquad
 j=0,\ldots,\lceil\log_\gamma(2t^2)\rceil .
$$
Each diagonal run meets the promise. If a survivor $H'$ at the end has different sums, take the least $j$ with $\gamma^j\ge r$. Then $2\le r\le2t^2$ and
$$
           cN/2<N/\gamma-2t^2<q_jr\le N
$$
for large orders. In this run change two tables as above to make **the actual returned sign** cost $2q_jr$. All probes have unchanged answers by induction along this particular path. This instance meets the expectation promise but the returned choice fails the budget. The other scales need not meet the promise on this mixed instance.

Hence the combined transcript determines every sum. Extracting them by exhaustive search is allowed here. The sign observations alone do not give a charged decoder. This uses the [diagonal principle](../hs-actions/one.md#one-diagonal-execution) with a linear positive part and a scale search instead of a coded test or a sharply concentrated weight.

## A single fixed scale forces many exact answers

Use $n=Wt$ and $W$ independent private sign Hadamards $A_w$ of order $t$. Take
$$
 H[(w,y),(j,v)]=A_w[y,j]\,W_W[w,v],\qquad u_{jv}=1_{\{v=0\}}
$$
with $W_W$ raw Walsh. This is a packet transform followed by private tables. Thus $Hu$ concatenates all $A_w\mathbf1$, and a physical probe costs at most one private sign. At the end of a diagonal run the surviving choices still factor across $w$.

Choose $t$ as the largest dyadic with $W=n/t\ge 16t^{3/2}/(2-c)$. Thus $\log t=\Theta_c(\log d)$ and $W\mid N$. Use the single scale $q=N/W$. If at least half the $W$ products remain variable, fix a survivor and choose one alternative at every variable copy. The available distances in those copies lie between $2$ and $2t^{3/2}$, since the Euclidean norm of a sum vector is $t$. Add copies until the total first **exceeds** $cW/2$. This is possible since their sum is at least $W$. It does not exceed $W$, since $2t^{3/2}<(1-c/2)W$. The combined alternative therefore gives $cN/2<qr\le N$, forbidden by (1).

Run the optimal remaining-depth adversary on each private table for exact row sums. Each of the more than $W/2$ fixed products costs at least $P(t)$ probes. By the [reporting lower bound](report.md), this gives the claimed $\Omega_c(d\log^2d/\log\log d)$ with **one scale, one vector, one free sign**. The fixed input has only $4t+3$ nonzeros. The result uses genuine sign Hadamards even on the changed paths.

For instance at $t=4$ a single column negation changes each row sum by two in magnitude, contributing eight to $r$. At $c=3/2$ and $W=256$, twenty-five such changes give $r=200$. The expectation is $25N/32$, while the wrong sign costs $25N/16$. This checks the gap arithmetic. The condition on the size of $S$ belongs to sufficiently large orders.

This is about solving the full promise operation. These inputs are not claimed to occur in the [disjoint-block procedure](construct.md). There the scales are tied to one bank and one prefix of signs. A general-purpose solver would have to handle the diagonal even at a table on which **both** actions are perfect.
