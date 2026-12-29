# How much one fixed mask loses on independently permuted Walsh blocks

This combines the [covering estimate](golay.md#why-the-sharp-loss-is-exactly-a-factor-of-square-root-two) with the [sparse Walsh example](../kh-sprint-2026-12-19/h1/majority.md#sparse-input-minimum-distance-changes-can-destroy-every-common-mask) and the [affine switches](../kh-sprint-2026-12-19/h1/partition.md). The sparse example already shows failure of the original target at distance $d$. We quantify the loss on a fixed family and compare it with the cost of inspecting the table.

Fix powers of two $g\ge2,N$ and $d=gN$. Use the public binary row and column labels of the Walsh table $W_g\otimes W_N$. Within column block $b$ allow an independent permutation $\pi_b$ of the inner row labels, fixing zero. Thus
$$
A[(a,y),(b,v)]=W_g[a,b] W_N[\pi_b(y),v].
$$
Every table is Hadamard. Different inner rows cancel in every block, and equal inner rows leave the outer orthogonality sum. Both anchors are preserved. A transposition in one block changes exactly $2g(N/2)=d$ entries. It flips a rectangle formed by the two inner labels with all outer indices and the half of that block on which the two characters disagree.

**Before reading.** Given a bank, one mask works for every such table with factor $\sqrt g$ times the HS bound. Select a separate shared mask for each width-$N$ block by the [Walsh result](../../records/73193263-8646-4757-b4e3-57aab9e79b51.md), then concatenate. The peak on input $x$ is at most
$$
\sqrt{2\ln(4mN)}\sum_b\|x_b\|_2
\le\sqrt{2g\ln(4mN)}\|x\|_2.
$$
This costs $O(md(1+\log N))$ exact-real work with the public partition.

**Sharpness.** Fix $g$ and let $N=2^{n+1}$ grow. Already for $m=1$, even if block zero must stay fixed and every other permutation is identity or one transposition, the worst-case factor tends to $\sqrt g$. In each block put unit entries on the same $K=n^2$ labels $(v_i,0)$ from (1) of the covering estimate, with zeros elsewhere. Given any mask, in each block there is an inner row $y_b=(u_b,1)$ with signed sum at least $t=\sqrt{2K(n\ln2-6\ln n)}$. The appended bit keeps these rows nonzero. In each block other than zero exchange $y_0$ with $y_b$ if distinct. At row $(0,y_0)$ all contributions are positive, giving ratio at least
$$
\frac{gt}{\sqrt{2gK\ln(4d)}}\longrightarrow\sqrt g.
$$
At most $(g-1)d$ entries changed. If desired, for large $N$ any identity outside block zero can be replaced by swapping two other nonzero labels, keeping this witness row fixed. In particular the factor $\sqrt2$ is sharp for one allowed minimum-size switch of this type at a known half. The input is sparse. This does not change [H1c](../../records/2661f81e-190a-408f-9eec-c4645830b102.md), which fixes the all-ones vector.

**After reading.** With the promised labels, on each row $(0,y)$ and in each block $b$, probe columns $(b,e_j)$ for the binary basis vectors $e_j$. Their signs recover all bits of $\pi_b(y)$, using $d\log_2 N$ entries. Apply $W_N$ inside each block, permute its outputs by the recovered indices, then apply $W_g$ across the blocks for each $y$. This gives a circuit of size $O(d(1+\log d))$ with setup included. The [circuit selector](../../records/1bf3c7a8-fc85-4273-9b8c-4fd926918005.md) attains the original HS bound in $\widetilde O(md)$ exact-real time for any bank. The [existing two-stage theorem](../kh-sprint-2026-12-19/h1/two-walsh.md) already handles this family even with the labels hidden. This simple decoder explains why the loss before inspection cannot be used as a lower bound on HS. It does not check that an arbitrary table satisfies the promise.

**Width 256.** Run `python3 -B artifacts/h-followup/switch_check.py`. Take two blocks, active labels zero and the first six basis vectors in each. Each set of seven signs can be aligned up to a common sign using a nonzero inner row with the last bit set. The outer bit aligns the two common signs. All $2^{14}$ masks on this support admit a witness of peak 14, exceeding $\sqrt{28\ln(1024)}$. This test uses one transposition in the second block and checks recovery on an example. It does not need the asymptotic covering argument.
