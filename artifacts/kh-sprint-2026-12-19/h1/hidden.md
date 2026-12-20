# A single hidden child in a prescribed binary column tree

This strengthens [the earlier batch bound](rounds.md) for [H1](../../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md). The [weighted composition](compact.md) and [adaptive recovery](tree.md) explain how the same witnesses can be easy to sign once queries depend on earlier replies.

## Claim

Let n=2^k for an integer k≥1. Consider a deterministic algorithm receiving only the order, a bank of one row and scalar entry access to a supplied sign Hadamard A, normalized as H=A/√n. Charge every entry probe, including setup. Within each of r≥1 batches all addresses are fixed before any response in that batch. Allow unlimited computation between batches. The first physical row may be promised all positive. The lower bound holds even with a known complete binary tree of column splits, order-two Walsh outer factors and unknown row signs and row permutations at the nodes.

Let L=2^ℓ, ℓ a nonnegative integer. Write

    t = 2^r − 1,    D = √n / (2√log(4n)).

If (16L)^t < D, no such algorithm using at most nL probes on every input meets H1. In fact x can be a fixed zero-one vector of weight n/2, specified below independently of the algorithm and every reply. For D^(1/t)>16, take L the largest power of two strictly below D^(1/t)/16. Then L≥D^(1/t)/32 and the worst-case probe bound is strictly greater than

    (n/32) · (√n / (2√log(4n)))^(1/(2^r−1)).

For each fixed r this is Ω(n^(1+1/(2(2^r−1))) / (log n)^(1/(2(2^r−1)))). Any n·polylog n worst-case budget requires at least log₂(log n/log log n)−O(1) batches. Indeed round the overhead up to an integral power of two L≥1. Success implies (2^r−1)log(16L)≥log D=Ω(log n), whereas log(16L)=O(log log n).

## Sizes and bank

Keep the original budget Q=nL at every depth. Put N₀=n and L₀=L. Going from a parent of order N=N_i to a child of order h=N_{i+1}, take

    h = N/(16 L_i),     P = N/(2h) = 8 L_i,    L_{i+1} = Q/h = 16 L_i².

Thus 16 L_i=(16L)^(2^i) and N_i=n/(16L)^(2^i−1). The inequality in the claim gives N_r>2√(n log(4n)). In particular every N_i is a positive even integer power of two. This justifies the divisions, since the displayed closed forms are powers of two decreasing to N_r. The same global budget Q is a conservative upper bound on the number of probes that ever reach any child.

Specify an active set S_i of N_i/2 columns from the bottom up. At depth r take the first half. At a parent label the columns (c,j,d) in lexicographic order, with 0≤c<P, 0≤j<h, 0≤d<2. Each c gives a block of 2h columns. In the first P/2 blocks, called candidates, make exactly the columns (c,j,0) with j∈S_{i+1} active. These use N/8 columns. Activate any fixed 3N/8 columns from the other blocks, for example the first that many in lexicographic order. At the root x is the indicator of S₀. A fixed permutation can of course send S₀ to the first half if the supplied column tree is permuted along with it.

## Hiding the next child

Write W_m for the Walsh sign matrix on binary strings of length log₂ m in natural order. In the next batch at this parent there are at most Q=N L_i addresses, counting repetitions. Some candidate c* sees at most

    Q/(P/2) = N/4

addresses. Label the physical rows bijectively by (w,a,b) with 0≤w<2, 0≤a<h and 0≤b<P. Require that each physical row probed in block c* has w=0, and label the prescribed first row (0,0,0). There is room since N/4+1≤N/2. The labels may be fixed as soon as this batch is known.

Use the signs

    A[(w,a,b),(c,j,d)] = W_P[b,c] · U_c[(w,a),(j,d)].

For c≠c* use any fixed W_{2h} on the displayed local indices with row zero all positive. For c* take

    U_{c*}[(0,a),(j,d)] = W_h[a,j],
    U_{c*}[(1,a),(j,d)] = (−1)^d B[a,j],

where B is an arbitrary sign Hadamard of order h. For the promised tree subclass we will only need the recursive choices verified below. Within U_{c*} the two halves of the rows are mutually orthogonal by cancellation over d and each half has orthogonal rows of squared norm 2h. The parent columns with different c are orthogonal by the sum over b. At fixed c they are orthogonal with squared norm N by U_c. The first parent row is all positive regardless of B.

All paid replies in this batch are independent of B. Every later address costs at most one child address. Only c=c* and w=1 need a child entry, which is multiplied by W_P[b,c*] (−1)^d. For each later batch project its addresses to the child before answering any of them. Apply the same rule recursively to that list, allowing empty lists. This is valid against arbitrary choices based on earlier batches. There is always at least one completion, since any unassigned child can for example be Walsh. The last batch also gets fixed replies independent of the terminal child. No adaptive choice is made within a batch.

## Failure for the unchanged transcript

The transcript constrains no signs at the leaf. Without the tree promise any sign Hadamard of order N_r could be used there. Use W_{N_r} with independent column signs on the N_r/2 active columns. Pick its first row as target, and at each step up lift a child target a to the physical row labelled (1,a,0). A variable child coordinate j has two parent coordinates (c*,j,0) and (c*,j,1). Of those exactly the d=0 coordinate is active when j is active, and neither is active otherwise. Thus each terminal active coordinate controls exactly one active term at the root target. Different coordinates have disjoint descendants. Every other active term there is fixed.

Given the mask returned on this transcript, choose the terminal column signs so all controlled terms agree with the sign of the sum of the other active terms, choosing either sign at a zero tie. The unnormalized signed row sum has magnitude at least N_r/2>√(n log(4n)). The latter quantity is exactly √(2 log(4n))‖x‖₂, contradicting H1 after dividing by √n. No probe or root first-row sign changes.

## The known column tree really is sufficient for compact.md

Let T_m be the subclass of the compact.md grammar with fixed lexicographic column order, split into consecutive equal halves at every level, single order-two Walsh outer factors and arbitrary row signs and row permutations at every node. Take T_1 to include both signs. Thus a member at size 2s, before row decorations, has entries (−1)^(ev) C_v[u,z] on rows (u,e) and columns (v,z), with v,e binary and C₀,C₁∈T_s. Repeated splitting of the high bits of c shows that W_P[b,c] U_c[y,z] is in this class if every U_c is. Walsh and column-signed Walsh matrices lie in the class using leaf signs.

The special node needs an extra argument since its fixed and variable halves are on the row side. For any X,Y∈T_h define

    M(X,Y)[(w,a),(j,d)] = (−1)^(wd) · (X if w=0 else Y)[a,j].

Then M(X,Y)∈T_{2h}. At h=1 it is row-signed Walsh of order two. For larger h independently undo the root row decorations in X and Y, allowed as one row decoration of M on the two row halves. Write j=(v,z), a=(u,e) and let X_v,Y_v be the corresponding children. The entries become

    (−1)^(ev) M(X_v,Y_v)[(w,u),(z,d)].

This is exactly an allowed split on the high column bit v after reordering rows. The induction proves the assertion. In particular U_{c*}=M(W_h,B) belongs to T_{2h} for every recursive completion here. Merely transposing an arbitrary compact node would not justify this step. With the full decorations supplied, the selector in compact.md therefore runs in O(mn(1+log n)) exact-real and word operations on all these witnesses.

## Boundary

This remains a batch lower bound. After the current replies an algorithm can probe the hidden child through the block and rows just chosen, once identified. Charging the entire budget Q at the next, smaller order handles that possibility. It is exactly the cause of the squaring L_{i+1}=16L_i². The proof cannot assume that a later probe was fixed before an earlier reply. The one-batch case recovers the asymptotic scale of probes.md. For two batches it yields the exponent 7/6 up to a log factor. It improves the earlier fixed-round exponent in rounds.md and the leading constant in the batch lower bound. Arbitrary sequential access remains open.

Run `python3 -B artifacts/kh-sprint-2026-12-19/h1/hidden_check.py`. The order-256 and order-16,384 two-batch examples check the hiding and lift, outside the parameter range for a forced violation. The one-batch example at order 16,384 forces magnitude 512, above the threshold $\sqrt{16384\log(65536)}$. There are also 48 exact recurrence checks.
