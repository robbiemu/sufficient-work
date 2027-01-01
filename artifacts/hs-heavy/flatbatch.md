# A single flat input against full transpose replies

Request just a mask at [the HS peak](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) for the unit flat input at dyadic order $d$. Computation between queries can be arbitrary. All vector replies contain **every** coordinate. The following costs can be imposed **simultaneously**.

1. Read any $k=\operatorname{polylog} d$ whole rows or columns adaptively.
2. In one further batch allow arbitrary scattered cells and any bounded integer products $A^\top v$, with $|v_j|\le d^c$ for a fixed $c$. A deterministic selector must, in the worst case, use $\widetilde\Omega(d^{11/10})$ cells **or** $\widetilde\Omega(\sqrt d)$ products in this batch.

Thus the [previous batch obstruction](../hs-safe/flat.md) survives granting a polynomial number of full transpose replies. Even the remaining scalar addresses can use the information in all previously read lines. The extra cost comes from a failure of signing itself, without a requirement to recognize the table, produce any output values or process a prescribed sequence of candidates. There is also a version with forward products below.

## The adversary

Write $T=\sqrt{2d\ln(4d)}$ for the peak limit in raw word units. Use two facts from the [one-batch proof](../hs-safe/flat.md#what-a-few-complete-inner-rows-can-leave-open). At inner order $n=2^l$ there exists a set $S$ of at least $n^{1/5}/l^{O(1)}$ frequencies such that, for any $E$ with at most $k$ frequencies and any sign word $f$, one can complete the Walsh rows indexed by $S\cup E$ to a sign Hadamard $H$ satisfying
$$
             \|Hf\|_\infty\ \ge\ n/(2^{15}(k+1)l^6).
$$
Indeed $S$ has no short even relation, forcing either a large coefficient or substantial energy outside it. The complement has a short cover by affine spaces, one of which can be refined to avoid $E$ and switched to expose a large correlation. We use this known conclusion with arbitrary choices of the word after the batch.

Answer all the whole lines by ordinary Walsh. Take $n$ the least power of two at least $2^{16}(k+1)(\log_2 d)^6 T$, $P$ the least dyadic integer at least $2(k+1)$, and $D=d/P=Bn$. These are valid sizes for large $d$, with $B=\widetilde\Theta(\sqrt d)$. Let the resulting batch contain $Q$ reads and $p$ products. Suppose
$$
     Q\le PB^2 |S|/4,\qquad
     (2B d^{c+1}+1)^p<3^{B/2}.                                      \tag{1}
$$
If the path already violates either inequality we have the claimed costs.

Use $A_{(z,w),(t,j)}=W_P[z,t]K_t[w,j]$ for raw Walsh $W$ and independent order-$D$ sign Hadamards $K_t$. The starting tables are Walsh in the ordinary split. Pick $t$ receiving no earlier whole column and at most $2Q/P$ new probes. Only this $K_t$ will change. Split the columns there into $B$ blocks of size $n$, and take a block $b_*$ with at most $2Q/(PB)$ probes. In $K_t$ use
$$
           K_t[w,(b,j)]=s_w W_B[a,b]H_b[y,j],\qquad w\longmapsto(a,y)
$$
with a bijection, row signs $s_w$ and independently variable order-$n$ Hadamards $H_b$. These constructions preserve orthogonality by summing along the inner axes first. Retain the ordinary split and positive signs for every $w$ touched by an initial whole row. Let $E$ include their $y$ indices. Set the $H_b$ initially to Walsh. Reserve the groups with $y\in S\cup E$ for **all** the rows whose entries in $b_*$ were queried, as well as the previously fixed rows. There are at most $B|S|/2+k$ of these $w$ in total.

For product input $v^{(i)}$ form
$$
                 u^{(i)}_w=\sum_z W_P[z,t] v^{(i)}_{z,w}.
$$
For each $y$ outside $S\cup E$ allocate a fresh group of $B$ unreserved indices and signs satisfying
$$
                \sum_{w:\ y(w)=y}s_w W_B[a(w),b_*]\,u^{(i)}_w=0
                        \quad(1\le i\le p).                           \tag{2}
$$
The permutation and signs within each group may be chosen after seeing all the batch requests. There are always at least $4B$ unused unreserved indices, since even the final choice leaves at least $B|S|/2-k$ such indices. Use the [signed subset argument](../hs-actions/mixed.md#a-minimum-switch-surviving-the-list). For clarity, color the $(B-1)$-subsets by their lists of sums of the $u^{(i)}$. There are fewer than $3^{B/2}$ colors by (1). In a color with no pair meeting in $B/2-1$ places, the binary matrix
$$
                    \binom{|U\cap V|}{B/2-1}\pmod2
$$
is the identity by the binary expansion of $(1+x)^j$. It factors through incidence with subsets of size $B/2-1$. On $a\ge4B$ positions the ratio of the total number of sets to this upper bound on the color size is $\binom a{B-1}/\binom a{B/2-1}\ge3^{B/2}$. Thus some same-color difference is a signed indicator of weight $B$. Assign these positions bijectively to the group and absorb the known Walsh factors into $s_w$. This gives (2). Fill remaining slots arbitrarily subject to the reservations.

Only now reply to the batch. Every change of $H_{b_*}$ preserving $S\cup E$ preserves all earlier lines and batch probes. In each transpose product the coefficient multiplying a free entry $H_{b_*}[y,j]$ is exactly the sum (2). Every output site therefore stays fixed.

Apply the completion property to the returned word in that block. Some row of the changed $H_{b_*}$ has raw output exceeding $T$. No cancellation on other blocks can save every physical row. First average the full output over $z$ against $W_P[z,t]$, then at fixed $y$ average over $a$ against $s_{w(a,y)}W_B[a,b_*]$. Both operations contract the maximum norm and recover the inner output. This proves the first assertion.

## Coarse forward information, even after seeing all replies

Without an initial whole-line requirement we can admit forward products as well. A forward vector constant on each part of a public partition carries no more information than the indicators of its parts. Take **any partition into at most $d/(4n)$ parts** chosen with the batch. Allow all products through $A$ on vectors constant on the parts, including real vectors selected later using every reply. In this variant use $P=1$, $D=d$, $B=d/n$, $k=1$ in the choice of $n$ and $E=\{0\}$. The same either-or bound holds with this extra information.

Indeed there is a subset of $n$ columns in one part receiving at most $2Q/B$ probes in total. Partition each part into disjoint groups of $n$ and a remainder. Fewer than $d/4$ columns are lost, so averaging over the full groups suffices. Permute that subset to $b_*$ before assigning the rows. There are no previous whole lines to preserve. Complete the proof as above, always retaining the zero Walsh row on $H_{b_*}$. Every other row has zero sum in that block. Hence every admissible forward answer is fixed before the final word. The same reasoning works for any family of forward vectors whose restrictions to a common large group are constant, provided there is a cheap $n$-subset there.

For example, $p_0$ arbitrary fixed sign inputs to $A$ partition the columns into at most $2^{p_0}$ patterns. Any $p_0\le(1/2-\epsilon)\log_2 d$ for fixed $\epsilon>0$ is covered at large orders. One polynomially bounded integer vector of distinct entries already escapes this last partition condition. Further adaptive batches of scattered reads or unconstrained new products remain outside the argument.
