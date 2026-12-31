# A single coarse flag count can test exact row sums

The [line comparison](../hs-actions/one.md) uses a small threshold on a well-conditioned line. Here the threshold is inverse polylogarithmic on a long boxed vector, and there can be a near-linear number of free dimensions. We use the inverse-polynomial singular gap allowed in the [flag problem](../hs-actions/flags.md). The central device is to compute a **squared difference** by passing a variable through a difference of tables and its transpose. The equations remain linear in that variable.

## Statement

Fix the flag exponent $c\ge1$, $W_N=(100\ln(4N))^c$. For sufficiently large dyadic $d$, use
$$
  N=8192d,\qquad S=8d,\qquad
  \tau=1/\operatorname{pow2ceil}(16\sqrt{W_N}),\qquad
  f=\lfloor d/(128 W_N)\rfloor .
$$
There is a public family of half-by-half blocks of normalized sign Hadamards of order $2N$ with kernel dimension $1+f$, an inverse-polynomial gap and the full leverage bound. A boxed kernel vector of squared length at least $S$ exists. For **every** boxed kernel vector of squared length at least $S/W_N$, the magnitude flags with threshold $\tau$ fall into one of two regimes, fixed by the input. Even after at most $N/1024=8d$ arbitrary bit errors, either at most $17d$ or at least $24d$ bits are set. Reading **only which range** suffices to decide whether two independently supplied sign Hadamards $A,B$ of order $d$ have equal row sums.

* In deterministic scalar probes, near-linear cost of this one decision on the public family is equivalent to near-linear cost of exact row sums on arbitrary tables. Each simulated query takes at most one original sign, with no increase in rounds. A lower bound beyond every near-linear probe budget would [rule out HS](../h-geometry/amplification.md).
* In charged time, near-linear exact row sums would implement the full flag answer on this family. The reverse charged implication from the one decision is open.
* Fixing $B$ to the known regular reference of the [switch test](rounds.md) transfers the fixed-round obstruction to **one call** of the high-dimensional solver. The error budget covers $\lfloor N^{3/4}\rfloor$ eventually. The hard inputs before lifting can differ in one rectangle. The lifted pair need not be one rectangle.

## Equations

Write $D=(A-B)/2$, $W$ for raw Walsh of order $d$, $e_0$ for its constant-mode coordinate and $\Delta=\|D\mathbf1\|^2$. Use the following eleven length-$d$ registers.
$$
\begin{aligned}
 x &=t\mathbf1, & z&=Dx, & h&=D^\top z,\\
 u &= e_0\mathbf1^\top h, & p&=Wu, & q&=Wp,\\
 s_1&=Wq, &s_2&=s_3=s_4=s_1, & g&\text{ free on its first }f\text{ entries}.
\end{aligned}
$$
Thus $u=t\Delta e_0$, $p=t\Delta\mathbf1$, $q=a e_0$ and all four $s_i=a\mathbf1$, where $a=d\Delta t$. At equality all registers except $x,g$ vanish. At inequality $\Delta\ge1$ by parity. At $a=1$ all registers with $g=0$ fit in the unit box. Indeed
$$
 \|x\|^2=\frac{a^2}{d\Delta^2},\qquad
 \|z\|^2=\frac{a^2}{d^2\Delta},\qquad
 \|h\|^2\le d\|z\|^2
$$
and the other coordinates are explicit. A sequential evaluation of $Ax$ as an additional boxed register would be unsafe at equality. Use the **difference in one equation** instead.

Use the [equation compiler](../hs-cube/equations.md#turning-linear-equations-into-blocks-of-signs) with the following exact layout.

1. Select all but coordinate zero of $Wx=0$. Enforce $2z=Ax-Bx$ and $2h=A^\top z-B^\top z$ using the skew pair $S_d+S_d^\top=2I$ on each left side. Require $u$ supported on coordinate zero, and select only that output in $Wu=Wh$. The remaining six equations give three raw Walsh gates using the skew pair and three ties using Walsh on both sides. This uses ten block rows in all. Selecting part of an equation simply restricts the tested output set $Y$.
2. Give each register one second copy with identical support, tied by a Walsh equation. Use distinct copies for any two occurrences in one equation. This takes eleven more block rows. Give each of the 22 variables a plus and minus slot with identical support. One baseline difference row and 22 single reversals enforce equal pairs. In the other equations put the specified block on both slots and cancelling Walsh signs on absent terms. This gives 44 slots and 44 block rows.
3. Pad both counts to 64 in the [two outer Walsh factors](../hs-cube/equations.md#one-raw-sign-hadamard-with-selected-equations). Apply [half-support doubling](../hs-actions/dense.md#compiling-linear-constraints). The resulting side is $2\cdot64^2d=N$. Each logical coordinate occurs eight times in the kernel, including the copies in the second half. Other allowed coordinates are zero. Each sign of the supplied table takes at most one original read, since a single block is used in every entry, even for equations involving both tables.

The only free parameters are $t,g$. Thus $K=f+1=N/\operatorname{polylog}(N)$ up to constants. The full leverage bound follows from leverage at most one. For conditioning, let the normalized selected block before doubling be $E$. In a residual of norm $\eta$ for $E$, restoring slot pairs costs $O(\eta)$ by subtracting the baseline from each reversal and inverting raw Walsh, cancelling the factor $64\sqrt d$. Restore tied copies similarly. Replace $x$ by its mean, again using Walsh. Recompute the remaining registers in order. The first two gates have operator norm at most $\sqrt d$, the scalar equation can be corrected directly by changing $u_0$ by its unnormalized residual, and the remaining gates have polynomial norm. Thus all changes in total are $d^{O(1)}\eta$. Squaring the least positive singular value for $E^\top E$ in the [doubling estimate](../hs-actions/dense.md#compiling-linear-constraints) preserves an inverse-polynomial gap.

## Counting and charging

At equality take $t=1$ and $g=0$ to meet $S$. Even with arbitrary free data and gray-band choices, at most $8d+8f$ flags can be set before errors. At inequality take $a=1$ and $g=0$ to meet $S$. For any boxed witness on this branch, summing the squared norms above gives
$$
      8d/W_N\le\|X\|^2\le8(6d a^2+f).
$$
Consequently $a^2>1/(7W_N)$, and all $32d$ copies of coordinates in the four $s_i$ are forced set. Allowing $8d$ arbitrary errors gives the claimed counts.

For the probe reduction, simulate the decider on the diagonal $A=B$ and keep all addresses observed. Any other compatible table could have replaced only $B$ with no change in transcript. Hence all compatible tables have the same row sums. Exhaustive search for a completion is permitted in this model. Conversely, the public wiring allows one to read either original table through its signed occurrence in the lifted table. In particular the first difference equation has separate blocks for $A$ and $B$. Exact sums determine the decision. To return every bit in charged time, compute the registers of the explicit solution with $g=0$. The only extra products are on the integer vector $D\mathbf1$ by the transposes. These follow from row sums by column signing, subtraction and binary expansion. Scaling and filling all the public slots costs $\widetilde O(d)$.

At $d=4$, take $B=\mathbf1\mathbf1^\top-2I$ and negate row zero to get $A$. Then $D\mathbf1=-2e_0$, $\Delta=4$ and $t=1/16$ gives $a=1$. A row exchange instead leaves $\Delta=0$ despite changing the table. The comparison forgets exactly such differences. At the other boundary, if $f\ge d/W_N$ the free vector by itself could meet the length test on both branches. Large dimension here does not ensure that the witness has substantial freedom in how it meets the length test.

Run `python3 -B artifacts/hs-flags/comparison_check.py`. At orders four and eight it constructs the 44 by 44 array of raw blocks, tests selected equations on an integral null basis and bounds the remaining rank from below modulo 65537. The five cases give squared differences $0,0,4,0,8$ in the half-difference convention. Small positive free dimensions are substituted in four cases to exercise the padding. The code checks the selected equations before doubling and counts the resulting copies. It does not materialize the full doubled table, estimate an asymptotic gap or implement the unknown solver.
