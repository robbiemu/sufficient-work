# Only near-zero flags for one direction suffice

Here is a binary version of the [one-vector question](dense.md#a-sufficient-problem). A positive answer would settle [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md). The flags contain **no signs**. They need only be consistent with some sufficiently long vector, which can change completely between calls. The first phase captures a scalar constraint that prevents collapse to zero. The second refines **an affine slice**, allowing the actual solution to move.

## Request

Use half the rows and half the columns of a normalized sign Hadamard of dyadic order $2N$ supplied by scalar entries. Write $C'$ for this square submatrix. Give $1\le S\le N$ with $N/S$ polylogarithmic, and a dyadic $\tau>0$ with $1/\tau$ polylogarithmic. Fix an exponent $c\ge1$ and write $W_N=(100\ln(4N))^c$. The promise is that some vector in $\ker C'$ has peak at most one and squared length at least $S$.

Return **one bit per input coordinate**. There must exist a common hidden $X$ satisfying
$$
      C' X=0,\qquad \|X\|_\infty\le1,\qquad \|X\|^2\ge S/W_N
$$
for which each bit is

* clear if $|X_i|\le\tau$,
* set if $|X_i|\ge2\tau$,
* arbitrary in between.

A known polylogarithmic number of additional bits can be wrong arbitrarily. The solver need not produce $X$, the error locations, a basis or any image. The promise may include the exact kernel dimension $K>0$, full-kernel leverage at most $(K/N)\operatorname{polylog}(2N)$ and a fixed inverse-polynomial lower bound on all positive singular values. We use just **one** feasible vector for the length promise. We do not require a flat subspace of dimension comparable to $K$ in the refinement calls.

**Result.** A deterministic solver taking $\widetilde O(N)$ [charged work](../kh-sprint-2026-12-19/h1/scan.md#statement) gives deterministic $\widetilde O(md)$ work for unrestricted HS at dyadic widths, including all observations and setup. The same implication holds in scalar probes with unrestricted computation. More precisely we obtain the [dense request](dense.md#a-sufficient-problem) to any fixed inverse-polynomial Euclidean residual with just another fixed log power of length loss. All simulator calls are promised. This is a sufficient problem. The proof supplies no universal algorithm for the bits.

## Parameters and the common construction

Start from the dense request of side $n$, density parameter $s$, known dimension $K$, the full leverage bound and the gap. Its subspace promise implies the existence of $x_*$ with
$$
        Cx_*=0,\quad \|x_*\|_\infty\le1,\quad
        \|x_*\|^2\ge s_0=s/(2\ln(4n)).
$$
Indeed use the sign sum of a basis as [there](dense.md#a-sufficient-problem). The argument also works directly from this last one-vector promise. Only sufficiently large orders are needed. Use
$$
 L=\lceil\ln(4n)\rceil,\qquad W_*=(300 L)^c,\qquad
 R=\operatorname{pow2ceil}(10^7 L W_* n/s_0),\qquad
 T=\operatorname{pow2ceil}(16\sqrt{W_*}),\qquad \tau=R^{-6}.
$$
Every new side $N$ is $\widetilde O(n)$, thus eventually $N\le n^3$ and $W_N\le W_*$. All coefficients encoded in the new tables are dyadic with $O(\log n)$ bits for fixed output accuracy.

Use [the graph of equations](dense.md#compiling-linear-constraints) in both phases. Main registers have capacity $M=2n$, with specified positions in the first $n$ unless indicated. For $Cw=0$ pad on its actual columns, apply the original **raw** sign Hadamard once and require the specified output positions zero. This is a support restriction on the gate output. Give all variables one tied copy each. Count the two slots for each and the two halves in the doubling. Impose all arithmetic relations on identically scaled copies after $O(\log n)$ halvings. Ties for duplicates are direct. The squared norm from main registers and chains is between one and $8\cdot4/3$ times the sum of main squared norms. For main registers in the box the remaining internal registers have total squared norm below one and all fit in the box. Use extra halvings so on unit main data this latter total is at most $n^{-10}$.

For each measurement use the bit at one designated copy. In case of exceptions, make an odd number of directly tied repetitions exceeding twice the budget upper bound at sizes through $n^3$ and take a majority. This restores both forced levels even with changing errors. Include repetitions when counting measurement registers. Total gate count in length-$M$ registers and the number of repetitions are polylogarithmic. Each comparison with zero described below is a stored linear form followed by a read of its flag. No unknown nonlinear operation is compiled.

## First call. Fix a signed subtotal

We will know a sign vector $z$ supported on a set $D$ (zero elsewhere) and a dyadic $a>0$ with
$$
 a^2 |D|\ge s_0/(4096 L W_*),\qquad
 \mathcal F=\{v:Cv=0,\ z^\top v=a |D|\}
                \quad\text{meeting the unit box}.                  \tag{1}
$$
The bits need to constrain the signs only up to one global reversal on $D$.

Use a public graph on the $n$ positions of degree polylogarithmic such that any two disjoint sets of size at least $n/(4R)$ have an edge between them. Write $k=\log_2 n$, take a binary field of power-of-two size $q\in[16Rk,32Rk)$ and a nonzero binary linear functional $f$ on that field. Use all XOR shifts with bits
$$
       (f(\beta\alpha^j):0\le j<k),\qquad \alpha,\beta\in\mathbb F_q.
$$
Each is a permutation. A nontrivial character averages to zero over $\beta$ unless its nonzero polynomial of degree at most $k-1$ vanishes at $\alpha$. Its bias is at most $k/q$. The averaging operator thus contracts mean-zero vectors by at most $1/(16R)$ by Walsh orthogonality. For sets of sizes $b,b'$ the average intersection after a shift differs from $bb'/n$ by at most $\sqrt{bb'}/(16R)$, proving the property. One can find the small field by trial division for an irreducible polynomial of degree $\log_2 q$. This takes only polylogarithmic work. Repeated shifts and loops are harmless.

Use a main vector $x$ with $Cx=0$, and the following measurement registers on its coordinates.

* For every dyadic power $a\in[1/R,1]$ store $(\tau/a)x$.
* For every shift $j\mapsto j'$ and $\lambda$ on the grid from 0 to 1 of mesh $\tau$, store $(x_j\pm\lambda x_{j'})/2$ for both choices of sign. The two orders are available since the shift is an involution.

These registers have peak at most one on boxed $x$ and operator norm at most one each. With $D_0$ such registers including repeated measurements, take $P=1+D_0$ copies of $x$ counting the original, and use $S=P s_0$. The promise follows from $x_*$. Any hidden vector producing the bits has
$$
       P s_0/W_* \le \|X\|^2 \le 24P\|x\|^2+1,
                   \qquad \|x\|^2\ge s_0/(32 W_*)                 \tag{2}
$$
eventually, with $\|x\|_\infty\le1$.

For each $a$ let $J_a$ contain the set bits from the first measurements. They include every $|x_j|\ge2a$ and exclude every $|x_j|\le a$. Choose $a$ maximizing $a^2|J_a|$. Entries smaller than $2/R$ cost at most $4n/R^2$ in squared norm. For each other entry some scale $a$ with $|x_j|/4<a\le |x_j|/2$ counts it. There are at most $L$ scales eventually. By (2),
$$
             a^2 |J_a| \ge s_0/(2048 L W_*),\qquad |J_a|\ge n/R.
$$
The largest connected component $D$ induced on $J_a$ has at least half its size. Otherwise by adding components up to the first quarter one gets two sets of size at least a quarter with no edge between them.

On an edge of $D$, some grid coefficient matches the smaller magnitude to within $\tau$ times the larger. The corresponding cancellation has a clear bit. The adding sign in either order has magnitude at least $a/2>2\tau$ in the stored register. A clear bit therefore tells us which sign cancels. Propagate along a spanning tree to obtain $z$ up to reversal. By reversing $x$ if needed, $z^\top x\ge a |D|$. Scale it down to meet the equality. This proves (1). In particular **every** $v\in\mathcal F$ has squared norm at least $a^2 |D|$.

## Later calls. Shrink the radius

Keep a dyadic center $p$ and radius $r$ such that some $v\in\mathcal F$ satisfies $\|v-p\|_\infty\le r$. Start at $p=0,r=1$. Use main registers $u$ and $t\mathbf1_n$ with a common free scalar $t$. Impose
$$
             C(tp+ru)=0,\qquad
             z^\top(tp+ru)=a |D|\, t .                            \tag{3}
$$
Constancy can be imposed by defining the register from its first coordinate via a doubling tree and a tie, or directly by a cyclic permutation. For every grid value $\lambda\in[-T,T]$ of mesh $\tau$ store
$$
                  (u_i-\lambda t)/(2T) \quad(1\le i\le n).
$$
Let $D_1$ count the non-anchor main registers including $u$ and all repeated measurements. Take $P=\lceil 128 W_*(1+D_1)\rceil$ copies of the constant register counting the original. Use $S=Pn$. The promise holds with $t=1,u=(v-p)/r$ from the invariant, and all measurements fit in the box.

For any hidden assignment witnessing these bits,
$$
       Pn/W_*\le\|X\|^2\le 12(Pnt^2+D_1 n)+1 ,
                 \qquad |t|\ge 1/\sqrt{32 W_*}\ge 1/T.             \tag{4}
$$
Thus $p+ru/t$ lies in $\mathcal F$. For every position some grid value within $\tau$ of $u_i/t$ gives a clear bit. **Every** clear choice $\lambda_i$ satisfies
$$
        |u_i/t-\lambda_i| <4T\tau/|t|\le4T^2\tau<1/4 .
$$
Update $p\leftarrow p+r\lambda$, $r\leftarrow r/2$. The slice invariant holds using this call's vector, even if it is far from the previous one. We do not need an estimate of $t$ or its sign. Without the repetitions in (4), $t=0$ could leave nontrivial directions satisfying the homogeneous equations.

After $O_{a_{\rm out}}(\log n)$ rounds for a desired residual $n^{-a_{\rm out}}$ (the constant depends on $a_{\rm out}$), take $r\le n^{-a_{\rm out}-2}$ and return $p/(2T)$. Indeed $\|p\|_\infty\le\sum_{j\ge0}2^{-j}T=2T$, and $\|Cp\|\le\sqrt n\,r$ since $C$ is a contraction. The closest promised slice point gives
$$
          \|p/(2T)\|^2\ge\frac{a^2|D|}{16T^2}
                       \ge\frac{s_0}{65536 T^2 L W_*} .            \tag{5}
$$
This is $s$ divided by a fixed log power. The exponent is independent of the polylogarithmic bound on $n/s$. It matters here that $T$ only uses $W_*$, even though the thresholds use $R$. This avoids making the loss exponent in the [scored application](dense.md#scored-motion-with-no-wide-output-test) depend on itself.

## Costs and promises

Both constructions use $N=\widetilde O(n)$ and $N/S$ polylogarithmic. The first uses polynomially many in $R,L$ shifts and scalar grids, each operated on in parallel over all $n$ positions. This costs $\widetilde O(n)$ including building the graph, walking its components and preparing masks and signs. The center has $O(\log n)$ bits per coordinate because every update uses the same dyadic mesh times a successive power of two. Dyadic coefficients are implemented by bit masks and addition chains, the subtotal by a binary sum. Paths can use $O(\log n)$ depth and a constant number of raw transforms. The [compiler](dense.md#compiling-linear-constraints) thus applies at polynomial precision with each simulated cell costing at most one original sign. The $\widetilde O(n)$ charge includes **each** invocation and all of its setup under the hypothesis.

Both kernel dimensions are exactly $K$. In the first call all variables are determined by $x\in\ker C$. In (3) the map to $y=tp+ru$ is a bijection onto $\ker C$, since $t=z^\top y/(a |D|)$ and $r>0$. These formulas show the graph has a polynomial inverse bound for error correction. In detail, first restore ties and recompute internal gates on the main data, which bounds the errors in each unscaled equation by a polynomial times the selected equation residual. Correct constancy by copying one coordinate (summing along a cycle costs at most $n$ per coordinate). Project $x$ or $y$ onto $\ker C$ for this estimate only, using the given gap. In (3) recompute $t,u$ from the projected $y$. Every change is at most polynomial times the initial residual since $1/r$ is polynomial, $a\ge 1/R$ and $\|p\|_\infty\le2T$. Recompute all other variables. The [doubling estimate](dense.md#compiling-linear-constraints) now gives an inverse-polynomial gap. No projection is executed.

On any unit vector in the new kernel, the main variables of the first call have peak at most $\widetilde O(\sqrt{K/n})$ by the original leverage bound and the two-term measurements. In (3) use any exact witness $u_*$ at $t=1$ with peak at most one. Then $|t|\le1/\sqrt{Pn}$, and $u-tu_*\in\ker C$ has norm at most two. Hence $u$ and every measurement have peak $\widetilde O(\sqrt{K/n})$ as well. The same bound holds for all ties, chain entries and tiny internal variables. This verifies the full leverage promise since $N/n$ is polylogarithmic.

Thus (5) suffices for both the [product and scored uses](dense.md). In particular the product is recovered without a preliminary product check. In the scoped problem where only the [anchored line](line.md) is wanted, **every new kernel is still a line**, though its gap here can be polynomially small. Even the cost of the flags on the full range of such lines is unknown.

## Example and limitations

If two active entries are $-1/2,1/4$, using $\lambda=1/2$ times the first cancels the second by addition. The reported small magnitude establishes opposite signs. For a later call take $t=-1/2$ and $u_i=1/4$. The zero in the grid is at $\lambda=-1/2$ and the update moves down by $r/2$, exactly as if both signs were reversed. With only a threshold on the original coordinates one could not distinguish an arbitrary reversal at a single position. The inserted measurements make the relative orientations observable.

Run `python3 -B artifacts/hs-actions/flags_check.py`. The component replay checks the shift graph, gray-band choices, a giant component of size 1,068 among 1,070 active positions and six refinements on a Walsh slice with changing witnesses. The last error is $1/768$ at radius $1/128$. The fixture uses smaller constants and does not run the compiler or a flag solver.

The radius argument needs a common hidden vector for all bits in each call. Marginally feasible bits can come from inconsistent directions. The affine promise in (1) is essential as well. Homogeneous refinement starting at zero without that constraint may simply converge to zero. Finally, the proof certifies no long vector on a noisy **equation** just from a small residual. It uses consistency of the bits with an exact null vector, with slack in the reporting thresholds.
