# Independent review of shared words for two products

I support [the rank calculation](../../shared/theory/source-rank.md) at the [pinned revision](inputs.sha256) for the stated fixed fields and free public real books. This is partial progress on [Open Problem 4](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md). The general characterization retains the optimization over admissible indices. It leaves open prescribed quantizers, additional side information, general overload and rate laws.

## Loss set and existence

Equation (1) follows in both directions. Conditional variance removes the irreducible part. A single rank factorization supplies exactly the shared left words and separate right words. This uses joint attainability of both moment arrays and the two source energies. The encoder may depend on the books. The set of admissible encoders must stay fixed as the books change. For finite algebraic inputs with effectively specified semialgebraic rules, expanding the losses gives a valid real quantifier elimination problem. I checked the reduction analytically.

Complete components can share width because their separate factorizations determine the unobserved cross-component blocks. For necessity, a shortest path across a missing edge supplies three corners. The limiting active minor has form $\left(\begin{smallmatrix}0&I_k\\I_k&*\end{smallmatrix}\right)$ of rank $2k$ for **every** completion, while only the missing corner diverges along the proposed sequence. This proves nonclosedness under the dimension hypothesis. With two scalar rows and $k=2$ every completion fits, even on the same pattern. Failure of the graph test alone says nothing decisive about a given target.

The existence proof works when the moment set is compact and every support passes the component test. Positive limiting masses bound the corresponding predictions. Vanishing masses cannot improve the limiting loss because the fixed product energies have integrable tails. This gives simultaneous lower semicontinuity along the selected subsequence.

## Scalar boundary

[The independent check](check.py) tests all 512 three-by-three graph patterns and all $15^3$ triples of nonempty joint supports in (2). Exact first products survive mapping nonzero left words to 1 and nonzero first-request words to 2. Exactly 112 triples allow this. In each, the last two states share one active row or one active column, forcing identical weight values. Their second loss contribution is at least $1/6$. Exact second products force zero weights on the first two states, giving first loss at least $4/3$. The displayed deterministic words and limiting sequence match both bounds.

Even fixing $I=\mathbf1_{\{X=2\}}$, $J_1=\mathbf1_{\{Y_1=2\}}$ and constant $J_2$, the sequence gives $\inf(L_1+\lambda L_2)=0$ for every finite $\lambda\ge0$. At $B=0$ the minimum remains $4/3$. This identifies a failure of pricing for nonfactorizing indices.

## Spectral formula and examples

The revised independence qualification is necessary. A joint encoder can send $I=J_1=X$ for a fair bit $X$ independent of both requests. For (3), marginal scaling preserves rank and column projection gives both best responses. With zero weights, projection onto the scaled subspace still admits columnwise preimages. A fractional extreme contraction would have a fractional spectral subspace of dimension at least two. Its symmetric perturbations can preserve both traces, contradicting extremality. Concavity gives interior prices. Compactness gives continuity at the right endpoint, allowing unbounded prices. The squared singular tail and its Cauchy–Schwarz bound follow for the concatenated scaled means.

The [additional example](check.py) ([exact losses](check.txt)) uses nonuniform masses and coincident private indices. Its two Grams are complementary coordinate projectors and energies are $(6/5,9/5)$. The minimum second loss is $4/5$. At price 1 the largest eigenvalue has multiplicity two. At $B=29/25$ the line $(3/5,4/5)$ gives $L_1=21/25$, meeting $L_1+L_2\ge2$.

In (4), the angular constraint gives the threshold $8/25$. The displayed price $25/14$ yields diagonal entries $8/7,1/4$ in the proposed basis. At zero budget the second line cannot be an eigenline at finite price. For three targets, writing $z$ for the normalized first gain gives $1-2z\ge2\sqrt{3z(1-z)}$ from the two other constraints. Thus $z\le(2-\sqrt3)/4$, confirming the gap to $1/2$.

## Replay

Both transcripts matched byte for byte with Python 3.11.15. Run from the project root.

~~~sh
set -eo pipefail
r=artifacts/tc-overnight/reviews/source-rank
shasum -a 256 -c "$r/inputs.sha256"
(cd artifacts/tc-overnight/shared/theory && python3.11 -B check_source_rank.py | cmp - check_source_rank.txt)
(cd "$r" && shasum -a 256 -c SHA256SUMS && python3.11 -B check.py | cmp - check.txt)
~~~
