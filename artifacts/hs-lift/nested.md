# Keeping a whole private table after an adaptive batch

One can hide the active group in the [two-group comparison](../hs-flags/identification.md#two-independent-groups) for a growing number of adaptive batches, even with **exact products and complete correct first replies**. The extra step preserves a free inner Hadamard at each private slot, in place of one switch. A common right kernel loses dimension in proportion to the inner **order**, although the inner tables have quadratically many entries.

## What the observer can request

Use the [two promises](groups.md#model-and-claim) at dyadic private order $t$, with $16\le B\le t^{O(1)}$ pairs per group. This includes the original $B=t^3$. Give the observer unlimited computation. Each batch chooses the following list from the previous transcript.

* Read individual private cells at unit cost.
* Construct supplied sign Hadamards of order $d$ by the one-cell rule of [the affine proof](groups.md) or the two-table polynomial rule of [the interaction proof](network.md). In the second model allow interaction degree bounded by any fixed log power of $t$ per construction. Charge $d$ per construction. Validity as a sign Hadamard is required **only on surviving promised assignments**.
* Read constructed cells at unit cost, and obtain exact products in either orientation on integer inputs bounded by a fixed power of $t$, charged $d$ per vector. This includes direct private products.

After these answers grant arbitrarily many [actual first trials](groups.md#paying-for-a-single-witness) on the listed constructions, even picked adaptively. Give the entire physical reply with **no** errors. Use one flat input and any common promised bin, or the stated flat or diffuse banks of any fixed polylogarithmic size at the distinguished bin. New private addresses, product vectors and constructions require a new batch. As in the flag request, the witness and legal choices can change on each call.

At total charge $Bt(\ln t)^{O(1)}$, a deterministic observer that must identify the active group for every legal answer needs at least
$$
             \log_b(\ln t/\ln\ln t)-O(1)\quad\text{batches},
   \qquad b=3\ \text{for one cell},\qquad b=9\ \text{for two tables}.   \tag{1}
$$
The constants depend on the fixed powers. Any solver-internal reads made available to the observer count separately.

## Embedding a free table

Use $R=O(\ln\ln t)$ batches. Let $L$ be a sufficiently large fixed power of $\ln t$ dominating the charge factor, degree, bank size, $R$, and $\ln t$. At batch start retain at least $3B/4$ pairs per group, initially all pairs. Each retained pair has the **same embedding for both partners** of one independent raw order-$m$ sign Hadamard per partner, initially $m=t$. An embedding is injective. Each outer entry is fixed or one signed inner cell. All other pairs are frozen equal. All choices with the original promise are compatible with the full transcript. Each batch freezes at most $B/(4R)$ additional pairs per group.

Suppose we have $O(hA)$ forbidden cells and $O(A)$ polynomially bounded integer directions on each axis of a private order-$h$ table. Here $A\ge1$ is an upper bound common to all retained pairs. Let $s$ be the next power of two at least $C A\ln t$ with a sufficiently large constant $C$. Assume $k=h/s^2$ is a growing power of two. Choose the $4ks$ least obstructed rows. The forbidden cells on them meet $O(hA/s)=o(h)$ columns, so we can also choose $4ks$ columns with the entire rectangle clear.

Greedily pick $k$ disjoint signed row indicators $x_i$ of weight $s$, each perpendicular to every required row direction, using the [binary subset proof](groups.md#many-independent-minimum-switches). There are always at least $4s$ available rows. The number of colors is $\exp(O(A\ln t))<3^{s/2}$. Likewise get $k$ disjoint signed column indicators $y_j$. Write $X,Y$ for the matrices of indicator columns.

Embed an arbitrary order-$k$ table $T$ in $W_k\otimes W_s\otimes W_s$ on rows $(i,a,0)$ and columns $(j,0,q)$. Replace the factor $W_k[i,j]$ on this rectangle by $T[i,j]$. Permute and sign as in the [mixed construction](../hs-actions/mixed.md#a-minimum-switch-surviving-the-list) to use exactly the chosen groups with their prescribed signs. Orthogonality against any outside row follows by summing on $q$, and among the inside rows by the Gram of $T$. All variation has the form
$$
                             X(T-T')Y^\top .
$$
The forbidden cells stay fixed and all prescribed products agree. Each changed inner cell changes exactly $s^2$ outer cells.

## Preparing the batch

Substitute the current embeddings in every new construction. The same form persists, with fewer or the same interactions. Once again take two views, one with either group active. Now count **both** $P$ and $Q$ of the active group as variables to protect. Inactive pairs have a common variable per retained pair. In each view the construction is always sign Hadamard. Expand about all retained active pairs different. Gram identities have terms on at most four variables. Varying any four still leaves at least $\lceil B/2\rceil$ different pairs, since $B\ge16$ and at least $3B/4$ were retained. Thus [the promise argument](network.md#two-views-of-the-promise) applies, including the bound on how many active addresses a physical read can involve. Protect active addresses in each view. If a pure inactive term appears, its variation on equal pairs is covered by considering those same pairs as active in the other view.

For one cell take $h=m$. Charge the protected addresses to their pairs. For two tables take the [interaction rank sums](network.md#paying-for-interactions-by-dimensions) over edges incident to **either member** of an active pair in each view. For every such edge charge $r_e+r'_e$ to **both endpoint pairs**, including an inactive pair in that view, and count it once within a pair. Include the protected addresses as well. Those arguments work verbatim. Every active member is a separately affine variable. A pure quadratic term on an identified inactive table cannot generate the required character with two active cells. The induced matching estimate counts edges between different private variables, including partners, with at least one active endpoint.

Summed over the list the charge at this stage is $O(BtL^3)$. Freeze equal the pairs of charge above $t L^6$ at a fixed choice for the current inner table. This discards fewer than $B/(8R)$ per group eventually. In the two-table case apply the [interaction cover](network.md#fixing-the-cover-before-choosing-any-table) on each such edge with both endpoint pairs still retained. The total number of protected addresses per retained pair after adding covers is
$$
                O(tL^6+(tL^6)^2/m)=O(m P^2),\qquad P=tL^6/m .
$$
Use the same intermediate embedding for both members of each retained pair on a rectangle of $2h$ rows and $m/2$ columns avoiding those addresses, with common dyadic $h=\Theta(m/P^2)$ chosen small enough. As in that proof, replace $W_h$ on the rectangle in $W_h\otimes W_2\otimes W_{m/(2h)}$. Every mixed term containing a varying active address now has a fixed other factor.

In both models, within a view, the new constructed table is affine in all active order-$h$ variables with coefficients independent of **all** remaining inactive choices. Its constant term may still vary with the inactive choices. For one cell we still have to avoid the protected read addresses in the next embedding.

## A kernel common to the entire family

Apply the [derivative construction](groups.md#a-derivative-of-the-affine-product-argument) at order $h$ to each active variable. For each construction of order $d$ in one view, its directions and forbidden cells, counted as cells plus $h$ times directions, cost $O(d)$ summed over variables. Each product adds $O(d)$ by [affine extraction](../hs-transcripts/affine-lift.md#extracting-the-bounded-product-directions), also on transposing. The varying contributions are preserved separately. Magnitudes stay polynomial in $t$ because the extracted integer directions only use the current sign-copy coefficients, orders and current bounded queries. We do not iterate arithmetic bounds on hidden coefficients.

Pool both partners' data at each pair, including outstanding reads. Summed over both views and the list the cost is $O(BtL)$. Freeze any pair of cost above $tL^6$ equal as before. This discards fewer than $B/(8R)$ additional pairs per group. For the rest use the [free embedding](#embedding-a-free-table) with
$$
                        A=t L^6/h,\qquad k=h/s^2 .
$$

To verify the common kernel, fix one active variable with contribution $\Phi$ and Gram rank parameter $r$. For $x_i y_j^\top$ the [derivative proof](groups.md#a-derivative-of-the-affine-product-argument) imposes at most $r/h$ linear conditions on a physical direction for the left factor involving $x_i$, and at most $r/h$ for the corresponding factor involving $y_j$. The first list is independent of $j$, the second of $i$. Thus $2kr/h$ conditions suffice for all $k^2$ products, hence for the entire variation $\Phi(X(T-T')Y^\top)$. Summed over both views the codimension is at most $4kd/h=4d/s^2$.

Choose a common all-equal baseline within the retained sets. To compare to any promised assignment, first vary the intended inactive group with partners kept equal while the other group stays equal. This is allowed by the view treating that first group as active. Then change the intended active group in the opposite view. This path uses the extension of the identity across each view, even if the baseline itself is not promised. It preserves the reads, products and common kernel throughout. No mixed change with both groups unequal is required.

Give the common answers. The [projected Gaussian proof](groups.md#paying-for-a-single-witness) works simultaneously across the family for any one permitted call since even after the bank multipliers the lost fraction of dimension is $O((\ln d)^{O(1)}/s^2)=o(1)$ by choosing $L$ large enough for the bank exponent. All main signals coincide everywhere in the family, so no union bound over completions is needed. If $d$ stays bounded the codimension is eventually zero and all the constructed tables coincide. The interaction restriction affects the construction, not the decoder of the replies.

## How long the hidden order lasts

Set $u=t/m$, initially one. With one cell $h=m$. With two tables $t/h=O(u^3L^{12})$. In either case
$$
            u_{\rm next}=t/k=O((t/h)^3 L^{12}\ln^2 t)\le u^b L^{60}
$$
eventually. Thus after $j$ steps $\ln u_j\le60(b^j-1)\ln L/(b-1)$. For $R$ below (1) with a sufficiently large subtracted constant, this upper bound stays below $(\ln t)/2$. All choices can be made inductively with $k\ge\sqrt t$, since even the loss estimates with dyadic rounding factors included satisfy the displayed bound. In particular every intermediate order needed grows. There remain enough pairs to realize both promises after $R$ steps, proving (1). One may use a single minimum-area switch in each differing inner pair, since every stage multiplies the number of changed cells by the ratio of the outer to the inner order.

For example a single row group of signs $(1,-1)$ annihilates a constant direction. Two disjoint such groups support two independent rows of the next inner table. In the derivative calculation this doubles the row cost even if there are many column groups. Paying separately for each entry would instead multiply by the number of column groups as well.

The bound describes a decision problem with adversarial replies. It does not require a signing algorithm to make this comparison. It neither bounds identification with unlimited batches nor gives a lower bound on unrestricted HS. The [older coded-radius lower bound](../hs-flags/rounds.md) has a different access model. Knowing the response of a fixed implementation, or giving an exact product on an input with exponentially large coefficients, can also change the question.
