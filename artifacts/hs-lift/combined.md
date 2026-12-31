# What a sequence of good masks can hide

Can one use [the band test](quotient.md) to decide equality by choosing the next construction **after** seeing the previous masks? Here is a lower bound combining [adaptive nesting](nested.md) with [sharp signing](direct.md). It covers even the [fixed smooth and one-bit weights](smooth.md). It treats two independent private tables and allows unrestricted interaction between their addresses.

## The experiment

A deterministic observer must distinguish equality from inequality of two labelled order-$t$ sign Hadamards at dyadic $t$. Each batch fixes a list from the previous answers. Computation is free.

* Read private entries, or construct order-$D$ supplied sign Hadamards affine in **each table separately** with the other held fixed. Require validity on all surviving inputs. Charge one per read and $D$ per construction. Include observations of individual constructed cells at unit cost. Both orientations are allowed throughout.
* Request bounded integer products at cost $D$ each. For a bank of $n\ge1$ real inputs at cost $nD$ ask for a **sharp HS mask**, with all unsigned and signed products returned on the bounded integer members. Use a fixed polynomial bound in $t$. Private products and banks are available by taking identity constructions.
* When $nD$ exceeds a sufficiently large absolute constant, on the bounded members also require one weighted inequality for that same mask. For $Y_i=M(x_i\odot z)$ require
$$
       \sum_{ip} w_{ip}Y_{ip}^2\le(1+\eta)\sum_{ip}w_{ip}\|x_i\|^2 .
$$
  All $w_{ip}\ge0$, with arbitrary dependence on the unsigned bounded products and the public data. Use $\eta\ge(\ln t)^{-c}$ for any fixed $c>0$. The weighting rule is fixed before this mask and its signed products, independently of the hidden choices beyond those data.
* As in [the two-group experiment](nested.md#what-the-observer-can-request), one can also take complete first replies on the listed constructions after the other answers.

Require success for **every** legal response. Each request may receive a fresh answer. There is no promise about a stable implementation across coincident constructed requests, or access to solver-internal probes.

At charge $t(\ln t)^{O(1)}$ the number of batches is at least
$$
              \log_9(\ln t/\ln\ln t)-O(1).                         \tag{1}
$$
If the constructions are jointly affine, base three suffices. The proof preserves a whole unrestricted smaller private table in **both** slots through the same embedding, so four choices with a single minimum-area switch all survive.

## Shrinking the two slots

Let $L$ be a sufficiently large fixed power of $\ln t$ dominating the charge factor, bank sizes of first trials, $\ln t$ and $1/\eta$. Start the next batch with two free order-$m$ tables, initially $m=t$. The current private embeddings substitute constants and signed copies. Every construction remains separately affine on the full current pair space. Thus a read of a constructed cell costs $O(1)$ protected addresses by the [character argument](network.md#two-views-of-the-promise).

At charge at most $tL$, the [mixed covers](../hs-actions/mixed.md#few-source-addresses-cover-all-interactions) and listed reads together use $O((tL)^2/m)$ addresses. The [untouched rectangle substitution](../hs-actions/mixed.md#a-minimum-switch-surviving-the-list) leaves two fully free tables of common dyadic order $h=\Theta(m^3/(tL)^2)$, with the same substitution on both sides. Every construction is now jointly affine. In the jointly affine case take $h=m$ and protect the reads below. At this point the affine cells are constants or signed copies of cells in one slot. For either orientation use [the physical column bound](reverse.md#where-can-one-physical-column-look). Outside $7D$ exceptional addresses per slot, the addresses seen at one physical input position lie in the **union** of at most $32D/h$ rows and $32D/h$ columns in that slot. The proof applies with the other slot fixed. Here $D=o(h^2)$ by the order estimates below.

Choose the least dyadic $s\ge(t/h)L^{40}$, put $k=h/s^2$ and sample independent uniform pools of $4ks$ rows and $8ks$ columns of the two identified address spaces. For a bank call mark the physical input positions whose lists of lines in either slot meet the corresponding pools. Call this set $V$. For each real input not requiring a product replace it internally by an integer proxy rounded from $t^5x/\|x\|$, keeping zero at zero. Use the original bounded integers otherwise.

The chance that a physical position is marked is $O(D/(hs))$. Summing the expected fractions of squared input mass marked over every nonzero input in all bank calls gives $O(tL/(hs))=O(L^{-39})$. Thus with probability tending to one every such fraction is at most $L^{-24}$.

Draw a full independent sign word $\xi$ per call independently of the pools. Prescribe all requested products, plus the unsigned and $\xi$-signed products on the bank vectors including proxies. As in [the nesting argument](nested.md#a-kernel-common-to-the-entire-family), use the affine product extractions and the derivative prescriptions for each construction. Add the exceptional cells and outstanding read addresses. This requires $O(tL)$ forbidden cells and $O(tL/h)$ polynomial integer directions, all independent of the pools. The expected number of forbidden hits in the product of the pools is $O(tL/s^2)=o(ks)$. Delete the incident columns from the column pool, retaining at least $4ks$ columns with high probability. **Do not shrink** $V$.

Before deletions, for each physical row and nonzero input, the signed contribution from $V$ divided by the input norm has the form
$$
                c+\langle F,X\rangle+\langle G,Y\rangle
$$
in the two current order-$h$ slots. Conditional on the original pools the coefficients are sign sums on disjoint positions, using the original $\xi$. Thus, as in [the fixed construction](reverse.md#choosing-where-to-fix-signs), a sign tail bound gives
$$
               c^2+\|F\|_F^2+\|G\|_F^2=O(L^{-24}\ln t)
$$
simultaneously for all rows and inputs with high probability on the mass event. Fix all successful choices. The argument only used a union bound with the deletion event.

Select $k$ disjoint signed groups of size $s$ on each axis inside the surviving pools, annihilating every required direction, and use the [free embedding](nested.md#embedding-a-free-table) to go from $h$ to $k$ in both slots. The size $s$ dominates the number of directions times $\ln t$. All prescribed products are fixed across all remaining tables. The changes share a right kernel of codimension at most $2D/s^2$ for each orientation used, by [the separated derivative conditions](nested.md#a-kernel-common-to-the-entire-family). This gives all first replies as there.

No physical position outside $V$ contains a changing cell. Thus any extension of $\xi|_V$ works for the product **agreement**. Also, in each of $F,G$ the contraction on every single pair of selected groups against its two signed indicators is zero. Indeed this coefficient multiplies one free entry of the inner table, and the signed product is constant as both inner tables vary independently. The cell functions are linearly independent together with the constant by row and column signing.

## Completing the sharp masks

The placement must still make **all** fixed contributions small. The variable rectangle has zero contraction. Off that rectangle use the following extension of [the one-switch placement](reverse.md#the-switch-and-its-placement). Use the same random choices in both slots.

Fix the labels of each selected group and the complementary positions, leaving the order inside each selected group uniform. Give each group an additional independent common sign, preserving all annihilations. Give the unselected positions individual independent signs.

* On a selected row group and a complementary column the unsigned Walsh entries form a randomly permuted balanced sign word up to a common sign. Indeed the complementary column has nonzero middle index in $W_k\otimes W_s\otimes W_s$. Against the corresponding part of a coefficient column including prescribed signs, the inner sum is bounded by $O(\sqrt{\ln t})$ times that part's norm. Conditioning fair signs on balance costs a factor at most $s+1$. The same bound holds for selected column groups against complementary rows by the nonzero last index.
* Fix successful permutations simultaneously. By the independent group signs, each complementary column summed on **all** selected row groups is bounded by $O(\ln t)$ times its norm. The transposed estimate holds simultaneously. Fix these group signs.
* Independent complementary column signs now bound the selected-row contribution over those columns by $O((\ln t)^{3/2})$ times the full Frobenius norm. They also bound each complementary row sum on complementary columns by $O(\sqrt{\ln t})$ times its row norm. Finally choose complementary row signs to bound the two parts on complementary rows with the same overall Frobenius estimate.

Each step uses sign tails over polynomially many arrays and indices. Thus every normalized fixed contribution is at most $\delta=O(L^{-12}\ln^2 t)$ in absolute value.

Give the remaining positions independent fair signs for one bank call. The normalized signed second moments are at most $1+\delta^2\le1+\eta$. The weights are common since all required unsigned products are common. By the [centered quadratic bound](direct.md#one-sharp-mask-throughout-the-family), including the linear terms from fixed signs, probability at least $1/324$ meets the weighted inequality. On the other hand at $\lambda=\sqrt{2\ln(4nD)}$ the same Gaussian tail argument with threshold $\lambda-\delta-t^{-1}$ gives total peak failure $O(1/\lambda)$. Indeed $\lambda(\delta+t^{-1})=o(1)$ and the random part has squared coefficient sum at most one in normalized units. Proxy errors cost at most $D/(2t^5)$ in each normalized norm and projection, so $t^{-1}$ slack suffices.

Allow the extra weighted requirement only at $nD$ above a sufficiently large absolute constant, where the two events therefore intersect. This also guarantees existence on arbitrary single tables by the same argument without fixing any signs. At bounded $nD$ the order-$D$ table is already fixed throughout the family by the rank estimate, and fair signs meet the sharp bound with positive probability. The final masks can thus be chosen separately on each call. Earlier answers remain legal by nesting.

## Rounds and scope

With $u=t/m$ we have $t/h=O(u^3L^2)$, or just $u$ for affine calls. Thus
$$
           t/k=O((t/h)^3 L^{80})\le u^b L^{90},
           \qquad b=9\ \text{or}\ 3
$$
respectively. As in [the adaptive calculation](nested.md#how-long-the-hidden-order-lasts), choose the subtracted constant in (1) so every $k$ stays above $t^{3/4}$. This justifies the pools and $D=o(h^2)$ since $D\le tL$. At the end negate one row of one inner table against an identical second slot. Each embedding multiplies its changed area by the ratio of orders, giving a difference of exactly $t$ entries and rank one.

In the [order-eight example](reverse.md#example-and-scope) the changed input positions have no signed or unsigned contribution on the switched rows. Here the unfixed signs still supply the variation needed to satisfy the peak and energy conditions. This proof uses small marked mass for **every** requested input. It does not grant arbitrary real products, new masks, products or constructions at no charge, or many independent private pairs at the charge of the [larger group experiment](nested.md). It shows a limit on converting responses back into labelled identification. It does not make them easier to produce.
