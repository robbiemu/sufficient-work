# From four binary entries to real sign matrices

This supplement explains the existence claim on page 4. [Peng and Wu, Theorem 1](https://github.com/zxcipo753/matroid-circuit-covers-quadratic-obstructions/blob/v1.0.0/paper/matroid_circuit_covers.tex#L123-L153) and [SolvedMath 56, §2](https://github.com/desenyon/SolvedMath/blob/ce3f44ae315c840ff4b4e1d1b756abd581aadf6e/papers/56-affine-circuit-covers/main.tex#L85-L109) use a field-independent observation. Each dependent set contains a circuit. If no pair of labels belongs to two of the sets, each needs a distinct edge. Realizing the dependencies while maintaining two bases is a separate requirement. The [Fano minor](https://github.com/zxcipo753/matroid-circuit-covers-quadratic-obstructions/blob/v1.0.0/paper/matroid_circuit_covers.tex#L648-L659) rules out a real representation of Peng and Wu's rank-ten example.

The following adaptation uses the four-entry restriction from [SolvedMath 55, §§2–3](https://github.com/desenyon/SolvedMath/blob/04ca20b8271d08d8e9b132b23706e7653d054a5d/papers/55-circuit-paths/main.tex#L59-L139). Both unsigned SolvedMath drafts are in [Naitik Gupta's collection](https://github.com/desenyon/SolvedMath/blob/2b9ac3e01aa9541e026450f1dff450dff9538410/README.md#authorship-and-citation). Draft 55 treats binary representations and allows arbitrary cyclic orders. Here we fix one basis and count only orders alternating between the two bases. This deduction arose during the Sufficient Work literature review.

## Claim

For every sufficiently large integer $n$, there is an invertible real sign matrix $U$ for which no path alternating between the two displayed bases of $[U\mid I_n]$ covers all circuits.

## Proof

Choose the entries of $U$ independently and uniformly from $\{-1,1\}$. Its probability of being invertible is at least $2^{-n}$. Indeed, a $k$-dimensional subspace projects injectively onto some $k$ coordinates, by a nonzero maximal minor of a basis matrix. It therefore contains at most $2^k$ sign vectors. As we expose the columns, each new one has probability at least $1/2$ of avoiding the span of the preceding columns.

Fix a spanning alternating cycle. Write $D_i$ for the two row labels adjacent to column $i$. If columns $i,j$ agree on $D_i\cup D_j$, then
$$
U_i-U_j=\sum_{y\notin D_i\cup D_j}(U_{yi}-U_{yj})e_y.
$$
The two columns together with the identity labels on the right form a dependent set with no edge of the cycle. It contains a missed circuit. This is exactly the difference test on page 3.

Select $m=\lfloor n/2\rfloor$ columns with disjoint neighbor pairs by going around the cycle and taking alternate columns, skipping the last column when $n$ is odd. Reveal the two entries on each selected column's own pair. For any two selected columns the four entries on each other's pairs are still independent signs. Precisely one of the 16 possible patterns makes the columns agree on all four rows. The four fresh entries are disjoint across unordered column pairs because the neighbor pairs are disjoint. The probability the cycle covers every circuit is thus at most $(15/16)^{\binom{m}{2}}$.

There are at most $(2n)!$ orders. For all sufficiently large $n$,
$$
(2n)!\,(15/16)^{\binom{m}{2}} < 2^{-n},
$$
since the logarithm of the factorial is $O(n\log n)$ and the second factor has logarithm $-\Theta(n^2)$. This bounds the probability that any alternating cycle succeeds below the probability of invertibility. Some invertible $U$ therefore has no successful alternating cycle. Any alternating path can be extended to a spanning one on equal sides, then closed to a cycle while retaining its edges. This proves the claim.

The count gives existence without specifying the matrix. It leaves open the minimum rank and the unrestricted real problem. The Walsh construction supplies an explicit matrix and allows arbitrary row degrees when each column has at most two neighbors. The Lean files in this bundle concern Walsh. This counting argument is a written proof.
