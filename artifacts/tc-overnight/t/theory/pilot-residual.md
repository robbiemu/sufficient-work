# Keeping the residual disagreements after nine deletions

Take a fixed graph of 505 disagreements on 64 IDs. Suppose removing nine
marked IDs leaves a graph of $m$ edges on the 55 ordinary IDs, where
$6\le m\le31$ and every ordinary degree **within that graph** is at most
$m-5$. Then the sampled count $X$ on a uniform 32-subset satisfies
$$
 \Pr(X\le57)\le\frac{91324341290165553}{1832624140942590534}<0.04984.
$$
This bound holds for any simple graph under the stated hypotheses.

**Combining the two deletion bounds.** If fewer than six edges remain,
deleting three more IDs can leave at most two. If the degree condition
fails, delete a vertex of degree at least $m-4$ and then up to two
endpoints of remaining edges. Again at most two edges remain after
twelve deletions. Thus together with the [twelve-row bound](pilot-global.md),
this proves the 57-inversion rule whenever nine deletions leave at most
31 disagreements. For more than 505 population disagreements one may
first discard edges down to 505, which can only increase the pass count.
The hypothesis refers to the population. It cannot be certified by
finding a deletion set in the sample. The [obstruction at 58](pilot-cover.md)
still applies to this class. The unrestricted 57 rule remains open.

## An example beyond twelve deletions with two residual edges

Take ordinary rows $O_{1:55}$ in increasing order and blocks $A,B$ of
four and five additional rows. Start with
$$
 H=O_{1:3}\,A\,O_4\,B\,O_{5:55}.
$$
For $F$, put the ordinary rows first, swapping the adjacent pairs
$(5,6),(7,8),\ldots,(15,16)$. Append $B$ reversed and then $A$ reversed.
There are $36+4\cdot52+5\cdot51+6=505$ disagreements. The nine marked
rows have degrees 60 or 59. Leaving even one of them after twelve
deletions would leave at least 47 edges. Deleting all nine and three
ordinary rows leaves at least three of the six disjoint ordinary edges.
The [degree projection](pilot-projection.md) has $V=323855/16$ and
$H=-264865$ here, outside its two sufficient ranges.

The [integer replay](pilot_residual.cpp) counts
54,578,428,334,886,051 passing samples in this example. With $x,y$
sampled from $A,B$, let $j$ indicate sampling $O_4$ and let $n$ count
the sampled rows among $O_{5:55}$. If $p$ swapped pairs are sampled
in full, the count is $\binom{x+y}2+xj+(x+y)n+p$. The replay separates
the six pairs by whether both endpoints, one or neither are sampled.

## Marked rows and ordinary edges

There are 531 potential edges touching the marked rows. Of those,
$26+m$ are missing. Let $u$ count missing pairs among the marked rows
and $a_i$ count missing ordinary neighbors of marked row $i$. Enumerate
the sorted vectors with $0\le a_i\le55$, $0\le u\le36$ and
$u+\sum a_i=26+m$. Charge all samples with at most one marked row.
Four or more marked rows touch at least 118 sample pairs and at most
57 can be missing, so none pass.

For a sampled triple of marked rows with $a\ge b\ge c$ missing ordinary
counts, ignore the remaining ordinary edges. Passing requires at least
$33-\min(u,3)$ missing incidences on the 29 sampled ordinary rows.
Upper-bound that indicator by $(Z-33+\min(u,3)+s)_+/s$ for $Z$ the
sampled missing incidences and $s=1,\ldots,12$. The hinge sum is largest
when the three missing sets are nested. Indeed replace the missing
incidences of any two ordinary rows by their union and intersection,
placing the union on the earlier row. This preserves each marked row's
missing count. Samples containing both ordinary rows or neither keep
their score. Pairing samples containing exactly one gives a fixed sum
and increased spread, so convexity gives the inequality. Every nontrivial
move lowers the sum of ordinary indices over missing incidences. In
the final arrangement the weights $3,2,1,0$ have multiplicities
$c,b-c,a-b,55-a$. Evaluate the hinges by binomial counting and use
the smallest upper bound. A triple with $a+b+c<30$ contributes zero.

## Two marked rows

Let $e$ indicate that their pair is missing and put $t=4-e$. For each
ordinary ID give weight 0, 1 or 2 according to its number of missing
incidences to these two rows. Let $Z$ be the weight on the 30 sampled
ordinary IDs and $R$ their number of ordinary edges. The pass condition
is $R\le Z-t$. This is where the ordinary edges matter.

For $Z<t$ give score zero. Otherwise write $j=Z-t$ and assign score
$$
 (S+\lambda_j j-\lambda_j R)^2/S^2,\qquad S=100000.
$$
Any nonnegative integers $\lambda_j$ work, since the score on a pass
is at least one. The replay takes the smallest upper bound over
$\alpha=6,7,8,9$ and $\beta=12,16,\ldots,52$, using
$$
 f_j=(\alpha m-25j)_+,\qquad
 \lambda_j=\left\lfloor\frac{25S f_j}{f_j^2+\beta m^2}\right\rfloor .
$$
Only this finite list is needed.

For total missing count $a$ of the two rows and overlap $w$, there are
$55-a+w,a-2w,w$ ordinary IDs of the three weights. For any fixed set
$P$ of at most four ordinary IDs write $N_P(i)$ for the number of
30-subsets containing them and having $Z=i$. If $P$ has $x,y,z$ IDs of
weights 0, 1, 2 respectively, the counts are obtained by summing
$$
 \binom{a-2w-y}{l}\binom{w-z}{h}
 \binom{55-a+w-x}{30-x-y-z-l-h}
$$
over $l+2h+y+2z=i$. Only feasible weight multiplicities are used.
The code encodes $P$ by $x+8y+64z$.

Put $b_j=S+\lambda_j j$. In the following sums take $i\ge t$ and
$j=i-t$. For ordinary edges $E,F$, define
$$
 B=\sum_i b_j^2 N_\varnothing(i),\qquad
 U_E=\sum_i \lambda_j(\lambda_j-2b_j)N_E(i),\qquad
 V_{EF}=\sum_i\lambda_j^2 N_{E\cup F}(i).
$$
Expanding the square, the sum of scores multiplied by $S^2$ equals
$B+\sum_E U_E+\sum_{E\ne F}V_{EF}$, with **ordered** pairs in the last
sum. Put $P_0=m(m-1)$ and write
$$
 L(E,F)=m(U_E+U_F)+2P_0 V_{EF}.
$$
Summing $L$ over ordered pairs gives exactly $2P_0$ times the two edge
terms in the expansion.

Find upper bounds $L_3,L_4$ for $L$ by maximizing over all feasible
weight labels on the three endpoints of two incident edges or the four
endpoints of two disjoint edges. The number of incident ordered pairs
is at most
$$
 C=\max_{1\le d\le m-5}\min\{2m(d-1),
 d(d-1)+4(m-d)+(m-d)(m-d-1)\}.
$$
Indeed take the maximum degree $d$. Each edge meets at most $2(d-1)$
others. Alternatively, the $d$ edges at a fixed maximum-degree vertex
all meet. Each of the other $m-d$ edges meets at most two of these,
giving at most $4(m-d)$ ordered cross pairs. Count all pairs within
the remainder.

An upper pass count for this marked pair and overlap is therefore
$$
 \frac{2P_0 B+C\max(L_3,L_4)+(P_0-C)L_4}{2P_0S^2}.
$$
The replay rounds up, caps at $\binom{55}{30}$, minimizes over the
listed squares and maximizes over the possible overlaps. If $a>24$
it simply charges all ordinary choices.

For each marked pair use the resulting bound for $e=0$. Add $u$
times the largest nonnegative increase from switching one pair to
$e=1$, allowing every pair of ordinary missing counts in the maximum.
This upper-bounds the total regardless of which pairs are missing.
Combine with the other sample sizes and maximize over the profiles.

## Replay and limits

Run the following from this directory and compare with the
[transcript](pilot_residual.txt).

```sh
tmpdir=$(mktemp -d)
clang++ -std=c++17 -O2 -Wall -Wextra pilot_residual.cpp -o "$tmpdir/pilot_residual"
"$tmpdir/pilot_residual"
```

The replay checks 7,186,182 profiles. The largest upper count occurs
at $m=31$ with $u=0$, six 5s, two 6s and one 15. It uses signed 128-bit
integers for the expanded squares. Since $\lambda_j\le S$, $j\le24$
and $m\le31$, even bounding every signed term by its absolute value
keeps the numerator below $10^{33}$. This is an offline calculation.
The pilot uses the same 32 probes and sampled inversion count.

Any unrestricted counterexample would have to leave at least 32
edges after every nine deletions, even after reduction to 505 edges.
For larger residual graphs the present pair estimate increasingly
charges all samples with large missing counts. A follow-up is whether
tracking the endpoint labels jointly across several marked pairs
removes this loss.
