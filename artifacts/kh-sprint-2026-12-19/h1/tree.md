# Recovering the batch obstruction with adaptive entry reads

Consider exactly the class $T_n$ in the [hidden-child lower bound](hidden.md#the-known-column-tree-really-is-sufficient-for-compactmd), $n=2^k$. Supply only **the column tree** and scalar sign access. Take consecutive halves in the given order, or charge $O(n)$ for reading the order. No row matching, decoration or transform is supplied. There is a deterministic algorithm for this promised family with

* $O(n(1+k)^2)$ scalar reads in $1+k$ batches,
* $O(n(1+k)^2)$ preparation in a word model, and
* $O(mn(1+k))$ further exact-real operations for the shared mask, all transforms and the peak check.

Thus the same family which [defeats every fixed batch count](hidden.md) allows the [H1 time and peak guarantee](../../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) with adaptive reads. The time counts all setup. There is also an $O((1+k)/\log(2+k))$ batch strategy with polynomial logarithmic overhead. With the computation charged this leaves a gap to $\log_2(k/\log k)-O(1)$ batches. For unrestricted computation the [sparse reconstruction](tree_sparse.md) matches the asymptotic order of the lower bound.

## Fingerprints on a fixed chain

At width $s=2^a$, two rows are called equivalent if one is the other up to a global sign. Normalize a row $y$ to $y_0 y$, so its first sign is positive. The $a$ bits
$$
(y_0 y_1,\,y_0 y_2,\,y_0 y_4,\,\ldots,\,y_0 y_{s/2})
$$
distinguish the normalized rows of **every** matrix in $T_s$. At $s=1$ the label is empty. For $s>1$, each row up to sign has the form
$$
(C_0[u,:],\,(-1)^e C_1[u,:]),\qquad 0\le u<s/2,\quad e\in\{0,1\},
$$
in some unknown order, with $C_0,C_1\in T_{s/2}$. The first $a-1$ bits distinguish the $u$ by induction in the left half. At fixed $u$ the last bit changes sign when $e$ changes. Therefore each prefix has exactly two extensions, with opposite last signs. In particular the full labels run through all binary strings. They need not respect the same order in different blocks.

## Recovery

Begin with all physical rows as representatives at the root. At each node read the first column and the indicated powers of two at every representative, relative to the start of this interval. Pair by the first $a-1$ bits and record the last sign. Choose the member with positive last sign in each pair and pass **that same list** as representatives to both children. A leaf needs just its anchor.

The inductive invariant is that these physical rows, restricted to the interval and normalized there, form a row permutation of the node matrix with rows normalized. This holds at the root. Within a pair, the two normalized left halves are identical, and the right halves are negatives of one another. The positive extension begins both halves with $+1$. Thus its two halves in the passed order give the normalized children in matching order. The negative extension is recovered by reversing its right half. Store the pair index and last sign per representative, plus the original anchor signs only at the root. This is a description in the [weighted composition grammar](compact.md). No choices about shared row indices in the two children are required beyond the passed order.

At one depth the sizes sum to $n$. Binary prefix grouping by a trie and assembling the row decorations cost $O(n(1+k))$ operations, including access. There are $1+k$ depths. The total number of reads without any cache across levels is $n(k+1)(k+2)/2$. The stored description takes $O(n(1+k))$ words. Apply the [composition lemma](compact.md#composition-work-and-peak) to get the stronger $\sqrt{2\log(2mn)/n}$ peak factor. The algorithm assumes membership, which a full dense comparison could verify at a separate cost.

For a band of $b$ levels, at band entry read **every** incoming representative at all local fingerprint positions of **every** descendant interval within that band. This fixes the batch before any of its answers. Descendant lists can only drop representatives. At most $2^b-1$ intervals per entering node are visited. The work per band is $O(n(1+k)2^b)$ using a table indexed by representative and subinterval, with the same bound for reads. Take $b=\max(1,\lfloor\log_2(1+k)\rfloor)$. Even charging logarithmic bit costs for ordinary indices keeps the total in $n\,\mathrm{polylog}\,n$.

## Example and limits

For the four rows `++++`, `++--`, `+-+-`, `+--+` the labels are respectively `++`, `+-`, `-+` and `--`. Rows one and two give the same normalized left child. Rows one and three pass to both children. If the root row signs and order are changed the procedure still works. If the column hierarchy is unknown the same positions can fail. At order eight permute the columns of Walsh so that positions $0,1,2,4$ carry labels $0,1,2,3$. These four columns cannot distinguish row labels $0$ and $4$ up to sign. The proof makes no inference about a matrix with an unspecified hierarchy.

Run `python3 -B artifacts/kh-sprint-2026-12-19/h1/tree_check.py`. The probe phase sees only a scalar callback. A separate validation pass compares every entry. It checks 6,144 signed and permuted order-four presentations, 36 seeded recursive cases through order 256, and all four completions of the [two-batch order-256 fixture](hidden_check.py) for each of four band widths. At widths one, two, three and four the fixture takes 11,520, 10,496, 12,288 and 16,640 reads respectively, in 9, 5, 3 and 3 batches. Each comparison checks 65,536 cells. These are exact reconstruction checks. The subsequent mask guarantee follows from the composition proof.
