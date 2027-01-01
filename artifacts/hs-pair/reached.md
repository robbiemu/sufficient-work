# A reachable pair of weights defeats the relative action oracle

Combine the [reachable weights](focus.md) with the [hidden positions](free.md). At one actual local request, even **choosing a single unrestricted sign word** within a constant factor of the mean can require polynomially many calls to the relative action oracle. The two sets of largest weights are disjoint, each of size exactly the square root of the width. The result concerns possible histories of legal answers. It does not force a selector controlling its own history to encounter these weights.

Use the notation of the hidden positions. Take a large power of two $p=2^\ell$ and put
$$
 s=p^3,\quad m=2s,\quad N=4p^6,\quad n=Ns,\quad t=2mn=16p^{12},
 \qquad q=\left\lfloor\frac{p}{64(c+4)\log_2 t}\right\rfloor .
$$
Here $t$ plays the role of the **whole local width** called $n$ in [the near-mean test](mean.md). For fixed $c\ge0$ one call returns a whole row or column of the private raw sign Hadamard $A$ of order $t$, or $Cx$ for $C=ADA^\top/t$ and integer $\|x\|_\infty\le t^c$. Calls are adaptive and other computation is free. The relative sign diagonal $D$ is a prescribed balanced pattern.

Write $R_l$ for the physical private rows $(a,i,u,z)$ with $u=l$, for $l=0,1$. Put $H_l=\{(l,z):z\in Z\}$ in the inner label space of the hidden positions. Thus $|R_l|=2ms=4p^6=\sqrt t$. For $d=Bt$ use weights $w_{lr}=1$ on $R_l$ and $0\le w_{lr}\le \rho=(8d)^{-100/9}$ elsewhere for each $l$. This includes the actual normalized weights after $B/2$ blocks in [the tensor construction](focus.md#intermediate-sizes-really-occur), with $d=Bt$, $B/t\ge10^{12}\ln(8d)$ and both tensor factors $4p^6$, powers of four. The preceding Walsh rows can be publicly relabelled to put their two heavy sets here. Use a public column relabelling to match the balanced diagonal in the new block. Its table can be independent of all previous ones.

For every deterministic strategy making at most $q$ calls there is a compatible completion on which its returned sign word $v$ has
$$
 L(v)=\sum_{l=0}^1\sum_r w_{lr}\left((AD^l v)_r/t\right)^2
       \gtrsim \frac1{mp^2\ell^2}.
$$
The uniform-sign mean is $\sum_{l,r}w_{lr}/t\le2/\sqrt t+2\rho$. The ratio is $\Omega(p/\ell^2)$, ruling out even the energy requirement alone in the all-weights sufficient test of (1). These weights have normalized mean of order $1/\sqrt t$, outside the dense necessary test. Charging the length of every call gives $\Omega_c(t^{1+1/12}/\log t)$ for this local task **in this access model**.

## Put half the reflected high labels in each set

Use the construction and adaptive replies of [the hidden positions](free.md#few-coincident-inner-labels) with $H=H_0\cup H_1$. We detail the changes and the properties needed from that argument. In its notation the physical columns at each $(b,x)$ have secretly permuted indices $j$, and
$$
 A[r,(j,b,x)]=\chi(a,j)(-1)^{ib}P_{j,i}[L_j(r),x],\qquad D(j,b,x)=(-1)^b.
$$
The orthogonal maps $O_i$ from $(j,w)$ to rows of type $i$ preserve the $u$ coordinate, hence each $H_l$ maps to its corresponding rows of $R_l$. Each $U_j=P_{j,0}P_{j,1}^\top/n$ is identity or $I-2hh^\top/(4p)$ on a signed indicator $h$.

Reserve reflections through low labels as there, still taking $2p$ low labels outside $H$, but taking **$p$ labels from each $H_l$**. Each high part separately annihilates all earlier integer labels. Indeed use the [signed relation lemma](action.md#a-signed-relation-on-any-sufficiently-large-set) with parameter $p/2$, allowed by our choice of $q$. In each $H_l$ obtain $128q$ disjoint such relations by repetition since $s\gg pq$. Pair the two lists in order and draw a uniform pair instead of the old high relation. Every high address still has inclusion probability at most $1/(128q)$.

All other reservation and hiding estimates are unchanged. In particular the low sampling bound still leaves at most $3072pq$ unavailable addresses per position. The coincidence bound is independent of $N$, so at most $8(3072pq)$ physical low rows become bad. Reserving $p$ positions per bad row and exposing conflicts and queried columns costs at most $8(3072pq)p+6q^2+q=o(m)$ positions. The loss estimate there uses only the same inclusion bound on other addresses and the same coincidence bound. The pool of $p$ Walsh frequencies uses $8\ell$ bits before zero padding and now has $9\ell+2$ bits available. The coset for a reflection still has size $4p$, and $4p^2/(n-1)<1$. Thus the same proof gives the following at the leaf.

* An unreserved hidden position can have $P_{j,0}=P_{j,1}$ with the requested rows assigned their distinct pool frequencies and required signs. The other frequencies remain free as in the [flat completion argument](free.md#forcing-the-peak-on-a-returned-word).
* Each requested low row has a still hidden reflection reserved for it. Its own type uses signed permuted Walsh there, the other type applies $U_j$ to that basis. Every other requested frequency occupies a different label outside that reflection support.

## Route both halves to one position

For each $x$ choose an unassigned physical slot in each class $b=0,1$. Write $f(x),g(x)$ for the returned signs there. Both words can be sent to the same arbitrary hidden position $j$ since the permutations are separate for every $(b,x)$. By orthogonality of $O_i$ on each $u$ and nonnegativity of all weights,
$$
 L(v)\ \ge\ \frac1{4m}\sum_{l,i=0}^1
       \left\|1_{H_l}P_{j,i}\big(f+(-1)^{i+l}g\big)/n\right\|^2 .       \tag{1}
$$
Indeed the full heavy contribution sums this expression over all positions, since the raw mixing factor is $\sqrt m$ and $t=2mn$.

At an unreserved position with common basis $P$, the sum in (1) before $1/(4m)$ equals
$$
             2\|1_H P f/n\|^2+2\|1_H P g/n\|^2 .
$$
For **either** word farther than $n/(256p)$ edits from every signed pool character, the flat completion in the cited argument puts squared energy $\gtrsim1/(p^2\ell^2)$ on a free high label. It uses a covering flat disjoint from the pool, preserving all requested frequencies. If either word is within that distance of a signed pool character whose frequency is unused or belongs to a requested high row, put it on a high label or keep it there. Its normalized error is at most $1/(8\sqrt p)$, so constant energy survives. In all these cases the common basis suffices.

Otherwise both words are within that distance of signed characters of requested **low** rows. Send them to a hidden reflection reserved for the row of $f$. On the opposite type the exact character of $f$ transforms to $\pm U_j e_y$ in units of $n$, where $y$ is the target label. Its norm on **each** $H_l$ is $1/(2\sqrt p)$ since exactly $p$ entries there have magnitude $1/(2p)$. If the character of $g$ has another frequency, its label is low and outside the reflection, so its high contribution vanishes. If the frequency agrees, one of the two choices of $l$ adds the two signed characters and doubles the contribution on the corresponding $H_l$. In either case some summand in (1) has norm at least $1/(2\sqrt p)$ before perturbation. The two errors together cost at most $1/(4\sqrt p)$. This proves the bound.

## Using the physical factors changes the answer

On this family with public $O_i$, [the product construction](escape.md) simplifies for the local request. Start every $w_j$ at an inner label with $u=2$. A single $C$ product with type-one input $\sqrt m O_1(e_{w_j})_j$ and type-zero input zero reveals all $U_j e_{w_j}$ by inverting the type-zero mix. Each failure to fix the label exposes the entire reflection support. Replace any failed label by a fixed one outside both high sets.

Now a transpose product with type-zero input $\sqrt m O_0(e_{w_j})_j$ and type-one input zero, divided by $m$, gives the sign $P_{j,0}[w_j,x]$ at every physical column. No identification of the hidden slots is needed. The exact raw reports for input $l$ at row $r$ are
$$
            2n\sum_j\chi(a,j)1_{i=l}1_{w_j=L_j(r)}
$$
by summing over $b$ and using the fixed labels. They vanish on both heavy sets, so Parseval gives $L(v)\le2\rho$. This uses three bounded integer products by $A,A^\top$ in all, implementing $C$ via two of them. Each input has magnitude at most $tm\le t^2$, independently of the exponent $c$ on queries to $C$. For the actual completions used to prove the lower bound, scattered scalar reads alone also pay for all three products in deterministic $\widetilde O(t)$ charged work with the public $(b,x)$ and field layout. Indeed $n=4p^9$ and $m=2p^3$ meet $n\ge m^2$, the common switches have codimension at most three, and the reserved coset reflections have the multiplier required by [the scalar construction](slots.md). Apply its linear circuit in both orientations. The same Walsh mixing computes $O_i$ and its inverse. The lower bound leaves such products and arbitrary scattered scalar probes open for general private tables.

## Randomized control for the pure indicator test

In this paragraph set all weights outside the two sets to **zero**. Give the order-$t$ table $A$ and diagonal $D$ their ordinary meanings, without the structural promise. Try the sign word $v=A^\top e_y$ for a uniform row $y$. The two outputs in units of $t$ are $e_y$ and $Ce_y$. For $y\notin R_0$ the first contributes zero. Orthogonality gives
$$
                 \sum_y\sum_{k\in R_1} C_{ky}^2=\sqrt t.
$$
Thus fewer than $t/2$ rows have second cost above $2(1+10^{-5})/\sqrt t$. After excluding $R_0$ there are still at least $t/2-\sqrt t$ passing rows. One trial takes $t$ scalar reads and one signed forward product, or two products using the transpose for the first row. This is a randomized control for the displayed indicator problem. It supplies no worst-case deterministic search bound.

For a small check take $A=W_{16}$, $R_0=\{0,1,2,3\}$ and $R_1=\{4,5,6,7\}$. Enumerate the $\binom{16}8$ choices of the negative sites of $D$. For each, form the 16 sums $s_h=\sum_j W_{16}[h,j]D_{jj}$. Count the rows $y\notin R_0$ with $\sum_{k\in R_1}s_{k\oplus y}^2\le128$, the integer test at this width. The minimum is eight. For instance the character of address eight sends $R_1$ to $\{12,13,14,15\}$.
