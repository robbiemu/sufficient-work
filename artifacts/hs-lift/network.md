# Two reads may interact

Keep the [two private groups](groups.md), $B\ge8$. Allow every constructed entry to be a public polynomial of degree at most two in the private cells, affine in the cells of **each separate private table**. Require the constructed table to be sign Hadamard on the two promises. This includes deciding a second address from the first sign when the second read is from a different table. Two reads of the same private table in general fall outside this statement.

Make a graph per construction on the $2B$ **pairs**, joining two distinct pairs when any product uses a cell from each. Place no limit on the number of addresses within an edge or on interactions between the two tables of a pair. Assume maximum degree $O(t^\alpha)$, $\alpha\ge0$. Different calls may have different graphs. Fix $\sigma\ge0$ with
$$
                         8\sigma+12\alpha<1 .
$$
Allow a fixed list of constructed tables, fixed source and constructed cell reads and even fixed integer products in either orientation through the constructions, with inputs polynomially bounded in $t$. Charge the sum of the constructed orders, one per cell read and the respective order per product. Source products are included by using identity constructions.

**Claim.** At total charge $O(Bt^{1+\sigma})$, two opposite assignments can still give the same reads and products and one common **complete first flag reply without errors** on each construction as in [the one-cell result](groups.md#paying-for-a-single-witness). In particular this covers polylogarithmic interaction degree and total charge $Bt\operatorname{polylog}(t)$. The proof gives a common kernel of codimension $O(d/t^{1-2\sigma-4\alpha})$ at each order $d$. This controls switching in either group alone against a common all-equal baseline. No assertion is needed for simultaneous changes in both groups outside the promise. Only the constructions, raw reads and product directions must be fixed before choosing the opposite assignments. The public initial trials may follow.

The second table could steer a construction to a different set of dangerous addresses. We first find a short list of addresses to hold fixed without seeing any partners. We then recover an affine problem inside every surviving source.

## Two views of the promise

Work once with each group active. In this view the inactive pairs are identified, leaving one table $P$ per inactive pair. The active pairs have free $P,Q$. All choices now give sign Hadamards, even without the required number of differences. Indeed for fixed partners, each Gram equation and each cell square minus one is a sum of functions of at most four active $Q$ variables. Expand about a tuple where every active pair differs. On varying up to four variables the promise still holds, so every mixed difference in this expansion vanishes.

A term involving an active $Q$ is linear in its cells and couples to at most one other table. Terms without an active $Q$ may include products within an inactive table after identification. At each physical cell there are at most 256 nonzero monomials involving active $Q$'s. To see this, multiply each private table by independent row and column signs. Each such monomial gives a distinct character absent from the other terms. Each mixed coefficient is a multiple of $1/16$ by averaging the signed physical cell against the four involved signs, fixing all other signs. No other term contains these four. For a linear coefficient average against the two active signs and subtract any contributing mixed terms. These coefficients too are multiples of $1/16$. Now use Parseval and the sign condition. In particular each physical read can be protected by listing $O(1)$ private $Q$ addresses per view.

## Paying for interactions by dimensions

Take the graph on individual tables of the interactions incident to an active $Q$. Write $F_{xy}$ for the coefficient matrices on an edge $e$, with $x,y$ cell addresses in the two tables. Define
$$
 r_e=\max_z\dim\operatorname{span}\{F_{xy}z\}_{x,y},\qquad
 r'_e=\max_z\dim\operatorname{span}\{F_{xy}^{\top}z\}_{x,y}.
$$
A generic vector realizes all respective maxima, since each requires only the nonvanishing of a minor. On an induced matching the spans for different edges are orthogonal at each fixed $z$. In the constant squared norm of the product, take the sign character involving one address at each of four endpoints. Only the two indicated mixed terms contribute. Any other pairing would require a cross edge incident to an active $Q$. This holds in the transpose orientation too. Greedily partition into $O(t^{2\alpha})$ induced matchings since the individual degree is $O(t^\alpha)$ and one need only forbid edges meeting the endpoints or their neighbors. Consequently
$$
                     \sum_e(r_e+r'_e)=O(dt^{2\alpha}).            \tag{1}
$$

If $m_e$ counts nonzero coefficient matrices on the edge, then
$$
                         m_e\le256r_e(1+r'_e).                    \tag{2}
$$
In the linear span $\mathcal L$ of these matrices, evaluation at a maximizing $z_0$ has image $W$ of dimension $r_e$. Every element $F$ of the kernel maps the entire space into $W$. Indeed choose $F_1,\ldots,F_{r_e}$ whose images on $z_0$ span $W$. At $z_0+s h$ for small $s\ne0$ these images stay independent, so $Fh=F(z_0+s h)/s$ belongs to their perturbed span. Pass to the limit. Evaluating transposes on a basis of $W$ is therefore injective on this kernel, of dimension at most $r_e r'_e$. Thus $\dim\mathcal L\le r_e(1+r'_e)$. Use that many independent rows in the array with the vectorized coefficient matrices as columns. Each row has at most 256 nonzeros, and every nonzero column must appear in one selected row. This proves (2).

Use the [interaction cover](../hs-actions/mixed.md#few-source-addresses-cover-all-interactions) on edge $e$. We can cover all $m_e$ address pairs by
$$
                         9r_e+40m_e/t                            \tag{3}
$$
addresses on its two sides. Two details explain this use of the proof.

* Choose the first endpoint to be an active $Q$. Hold all other tables fixed except the two endpoints. The second side can have pure quadratic terms if inactive. In the sign character for two different cells on each side, both factors in the squared norm must contain a first-side cell because that side is affine. Both must therefore be mixed terms. Thus the same orthogonality, balance and rectangular second-difference tests apply. Removing high-degree addresses and dense line pairs costs at most $40m_e/t$ as there.
* At a generic $z$ all mixed vectors $F_{xy}z$ are in dimension $r_e$, and every nonzero coefficient matrix gives a nonzero vector. The remaining rank bound on changing diagonals and the orthogonality bound on opposite vertices cost at most $8r_e+r_e$. Neither uses the ambient dimension.

## Fixing the cover before choosing any table

For each private pair add $r_e+r'_e$ over incident edges in both views over the list, and add every protected address from a cell read there. By (1) the sum is $O(Bt^{1+\sigma+2\alpha})$. Keep at least three quarters of the pairs in each group with totals at most $C t^{1+\sigma+2\alpha}$ for a sufficiently large fixed $C$. Freeze every other pair equal at any fixed table. For each edge with both endpoints retained take the cover (3), including edges within a pair. At each retained pair identify the two address spaces and collect both views' cover and read addresses. By (2) and (3) their count is
$$
                     O(t^{1+2\sigma+4\alpha}).
$$
Indeed bound $1+r'_e$ individually by $1+C t^{1+\sigma+2\alpha}$ and sum $r_e$.

Use one common dyadic $k=\Theta(t^{1-2\sigma-4\alpha})$ with sufficiently small constant. At each retained pair its least touched $2k$ rows together meet at most $t/2$ columns of this address set. In a remaining rectangle of $2k$ rows by $t/2$ columns embed an order-$k$ table by [the Walsh construction](../hs-actions/mixed.md#a-minimum-switch-surviving-the-list). In brief, in $W_k[i,j]W_2[a,b]W_{t/(2k)}[p,q]$ replace $W_k$ by a private $T$ just on $p=b=0$, permuting to the rectangle. All protected addresses are constant. Use the same embedding for the two partners of the pair.

In either view keep the partner tables $P$ in these families and consider the varying inner tables of the active $Q$'s. The construction is affine in this entire tuple. Its linear coefficients are independent even of the later choices of **all** inner partners. In fact any mixed term with a varying active address has a frozen other address, either by discarding a pair or by (3). The constant term may still depend on the partners. We can use arbitrary inner partners to find the coefficients. The Gram identity and signed-copy property hold for unrestricted choices of the active inner tables, by extension of the promise.

## Taking minimum switches

Use the [rank argument](groups.md#a-derivative-of-the-affine-product-argument) at order $k$. For each construction, summed over one view's retained active pairs, this gives at most $7d$ forbidden inner cells and $O(d/k)$ directions. Each prescribed product adds at most $7d$ cells and $6d/k$ directions by [affine extraction](../hs-transcripts/affine-lift.md#extracting-the-bounded-product-directions) on the respective orientation. Those extraction data only use the varying coefficients and product input. They secure each varying contribution separately. The directions have polynomial integer entries.

In each group retain $\lceil B/2\rceil$ of these pairs with cells plus $k$ times directions bounded by $O(t^{1+\sigma})$ per pair, using the total charge and the slack of a quarter of the group. The others stay equal at arbitrary embedded choices. Since
$$
                t^{1+\sigma}=o(k^{3/2}/\ln t),
$$
the [signed subset argument](groups.md#many-independent-minimum-switches) at inner order $k$ works. Indeed $O(\sqrt k)$ least obstructed rows meet $o(k)$ columns, and the number of directions times $\ln t$ is $o(\sqrt k)$. Choose the inner baseline of each partner to admit that switch. Its embedding changes exactly $t$ private cells. Turn on the switches just in the first group, or just in the second.

Compare each view with the same all-equal assignment. All reads and products persist and the joint loss in dimension on each construction is at most $4d/k$ by summing both rank bounds. The [projected Gaussian](groups.md#paying-for-a-single-witness) produces a common word since $k$ grows polynomially in $t$. This proves the claim.

For instance multiplying each private $Q_b$ by a sign read in its partner and then using the result in a public Walsh block construction creates many mixed terms but no edges between pairs. In a grid using independent order-$t$ factors $P_y[a,b]Q_b[y,j]$ a pair can meet order $t$ other pairs. Our graph bound gives no conclusion in that case. It also does not permit fresh constructions after observing earlier flags, nor does it bound what a solver might learn from its own probes.
