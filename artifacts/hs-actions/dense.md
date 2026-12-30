# One flat vector in the null space of a sign submatrix

The [weighted kernel result](../hs-cube/slack.md) trades an output cap and a weighted projection for products and scored motion. Both obligations can be put into **one square submatrix**, with **only the input** required to be flat. The other half of the output need never be bounded, returned or even inspected. All weights, dimensions of supports and scores disappear from the solver interface below.

## A sufficient problem

Take an arbitrary normalized sign Hadamard of dyadic order $2n$ supplied by scalar entries. Specify $n$ rows and $n$ columns and let $C$ be the resulting square submatrix, still normalized by $\sqrt{2n}$. The following is one possible target, with a known fixed exponent $c\ge1$, $W=(100\ln(4n))^c$.

Give $s$ with $1\le s\le n$, $n/s$ polylogarithmic. The promise is that some nonzero subspace $V\subseteq\ker C$ satisfies
$$
       \max_i\|\operatorname{proj}_V e_i\|^2\le\dim(V)/s.           \tag{1}
$$
No subspace, basis or weights are given. One can additionally require the following on the **whole** kernel, using $K=\dim\ker C$.

* The witnessing dimension in (1) is at least $K/\mathrm{polylog}(2n)$.
* $\max_i\|\operatorname{proj}_{\ker C}e_i\|^2\le (K/n)\,\mathrm{polylog}(2n)$.
* All nonzero singular values of $C$ have an inverse-polynomial lower bound.

Return **any** $x$ with
$$
    \|x\|_\infty\le1,\qquad \|x\|^2\ge s/W,\qquad
                     \|Cx\|_2\le n^{-a}.                          \tag{2}
$$
Here $a$ is a sufficiently large absolute constant. The exponents in the polylogarithmic promises may depend on $c$. As usual it suffices to handle large orders. Scaling a signed sum of an orthonormal basis of $V$ shows feasibility. Each coordinate has variance proxy at most $\dim(V)/s$. With positive probability all are at most $\sqrt{2\ln(4n)\dim(V)/s}$ in magnitude, and squared length before scaling is exactly $\dim(V)$.

**Claim.** A deterministic solver costing $\widetilde O(n)$ [exact-real work](../kh-sprint-2026-12-19/h1/scan.md#statement) including setup gives [unrestricted HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) in $\widetilde O(md)$ at dyadic widths. In fact only specially constructed instances are needed. The product part can use a **one-dimensional** kernel. The scored part has a known kernel dimension. There is no requirement to report $Cx$.

This is a sufficient problem, not an algorithm for arbitrary raw inputs. It removes the second output test and the nonuniform normalization. The density promise and objective differ from the earlier one, so a solver for one general promise need not be a solver for the other. A parameter-free variant can instead guarantee a factor $W$ of the maximum squared length on the exact kernel in the unit box, losing only another logarithm by (1).

## Compiling linear constraints

We recall the necessary details of the [equation construction](../hs-cube/equations.md#turning-linear-equations-into-blocks-of-signs). Use vector registers of length $M$ with prescribed supports, and homogeneous equations made of sums of signed raw order-$M$ Hadamard images. Walsh and a skew table $S+S^\top=2I$ implement ties, masks, permutations, additions, dyadic scalings, raw Walsh, and parallel copies of the supplied raw $A$ or $A^\top$. Repeated terms can use tied copies. The selected equations are unchanged if all registered inputs are first halved $O(\log M)$ times by explicit chains and the circuit is run on those scaled copies. Use one chain per main variable. Ties of unscaled duplicates use direct Walsh equality. All data here have polylogarithmically many vector registers and equations, depth $O(\log M)$ in the arithmetic circuit and a bounded number of raw transforms on any path.

Use enough halvings that for main registers in the unit box every subsequent internal register has norm at most $M^{-10}$, as [there](../hs-cube/equations.md#avoiding-spurious-length). This is uniform because operator gains and norms are polynomial. The early chains including their initial vector have total squared norm at most $4/3$ times its squared norm. Always determine every internal variable by the main ones. Avoid free padding. The absolute constants below allow one extra tied copy per register.

For clarity, each variable is put in two slots. A block row with $(W_M,-W_M)$ on every pair, and versions reversing just one pair, enforce equality, where $W_M$ is raw Walsh. A row for an equation uses its block twice for each occurring variable and $(W_M,-W_M)$ on all others. [Two outer Walsh factors](../hs-cube/equations.md#one-raw-sign-hadamard-with-selected-equations) put these block rows into a normalized sign Hadamard $U$ of order $N=\widetilde O(M)$, with allowed input set $X$ and tested rows $Y$. On that support the designated block equations are exactly $\sqrt N P_Y Uu$. Each cell costs at most one original sign and polylogarithmic work.

Use [the half-support doubling](../hs-cube/equations.md#imposing-the-half-supports)
$$
 F=2^{-1/2}\begin{pmatrix}U&U\\U&-U\end{pmatrix},\quad
 D_0=\operatorname{diag}(I,2P_Y-I),\qquad
 \mathcal H=2^{-1/2}\begin{pmatrix}D_0F&F\\D_0F&-F\end{pmatrix}.
$$
Supply the **last** half of its rows. Of the first input half allow only $x_0=(u,0)$ on $I_0=\{0\}\times X$, and of the second allow $w$ on $I_0^c$. These are exactly half the columns. Identify allowed positions with a vector $x$ and zero-pad as needed. The kernel on these coordinates consists exactly of
$$
         x=((u,0),(0,u)),\qquad P_Y Uu=0.
$$
Indeed $D'=F^\top D_0 F$ is orthogonal, $\sqrt2\|Cx\|=\|D'x_0-w\|$ and $\langle x_0,D'x_0\rangle=\|P_Y Uu\|^2$. The supports of $x_0$ and $w$ are disjoint. If $P_Y Uu=0$, then $D'x_0=(0,u)$. This also shows that for (2) the raw block residual is at most $\sqrt{N\sqrt{2n}\,n^{-a}}$, and $|\|u\|-\|w\||\le\sqrt2 n^{-a}$.

In our applications the main registers are a graph over a free vector. To project an approximate assignment onto the exact graph, first replace minus slots and tied copies, invert the equations for chain and gate variables in order, then recompute the main outputs from the free vector and propagate once more. For example, inverting a Walsh tie costs $1/\sqrt M$, masked splitting is orthogonal, and the skew identity costs division by two. The sum of gains on all paths is polynomial by the depth and the fixed number of dense transforms. Undoing the common halving costs another polynomial factor. The main output equations below have inverse gains at most polynomial. Thus the distance of $u$ to a legal $u'$ is at most $M^{O(1)}\|P_Y Uu\|$, with no box needed for this homogeneous error estimate. For the scalar source below one may just read the first free coordinate. By taking $a$ sufficiently large in (2) we can use
$$
                \|x-((u',0),(0,u'))\|\le M^{-10}.                \tag{3}
$$
The estimate on $w$ uses orthogonality of $D'$. The nonzero singular values are inverse polynomial as well. On the allowed coordinates of $u$ the compression of $D'$ is $(P_Y U|_X)^\top(P_Y U|_X)$. Use the bound just proved and square its positive singular values to bound the distance to its kernel, then correct $w$. This is the [conditioning argument](../hs-cube/slack.md#conditioning-of-the-exact-kernels). The gate counts give size and precision bounds in advance. The actual support maps depend on selected coordinates and data masks. They are built in the charged preprocessing.

## A prescribed product in one dimension

Set $M=d$, the order of $A$. Use one register on coordinate zero with scalar $t$, a second for $u_1=t\mathbf1$, and a third for $z=Au_1/d$. Use the scaled circuitry above, making copies of $t$ by doubling on disjoint positions, and using $d$ dyadic to divide. The exact kernel is a line. At $t=1$ its coordinates are bounded by one and its squared length is at least $d$ from the constant register alone. Consequently (1) holds with $s=d$. The whole-kernel promise follows from $n=\widetilde O(d)$.

Any answer to (2) is within (3) of that line. Read the first scalar $\widehat t$ and the vector $\widehat z$ in the plus slots. The line vector at $t=1$ has norm at most $\sqrt n$, so the scalar of the nearby exact assignment has magnitude at least $(\sqrt{d/W}-M^{-10})/\sqrt n$. This is inverse polylogarithmic. Therefore
$$
                   \|d\widehat z/\widehat t-A\mathbf1\|_\infty
                   \le 2d M^{-10}/|\widehat t|<1/2
$$
eventually. Round in the known integer range. Column signs, differences and binary expansion give exact bounded-integer products in either orientation. This part needs no rounding walk and no successive choices of support.

For example, $d=4$, $A=W_4\operatorname{diag}(1,1,1,-1)$ gives $z=t(1,1,1,-1)/2$. Reading $t=-1/8$ and $z=(-1,-1,-1,1)/16$ gives $(2,2,2,-2)$ directly. The orientation of the line need never be chosen in advance. At precision only $1/d$ in $z$ even a single changed column sign can be hidden between two possible outputs when $t=1$. The rounding argument needs absolute accuracy.

## Scored motion with no wide output test

Use the [data for a trial](../hs-cube/equations.md#data-for-a-trial). We restate the bounds that matter. Take $S$ **after** the [diagonal screen](../hs-transcripts/motion.md#paying-for-a-list), so $k_0=|S|$ and $G_{jj}\le3/k_0$ there. From $S$ keep $J$ of size $k\ge k_0/2$ by the mean bank test. Pad to $M=d\,2^{\lceil\log_2(2m)\rceil}$ with $1\le m\le d$. On $J$ the rounded symmetric score $L=k Q_{JJ}$ has trace zero and $L\succeq-4I$. The desired quotient in the original $k_0$ scaling is at most $2\nu$ for inverse-polylogarithmic $\nu\le1$. Write $T$ for the linear map giving every $A(V_i\odot v)$ and each $U_i^\top v$ once, with padding. It has rows of norm at most one and $\|T\|^2\le 3md/k$. Each actual affine test is the sum or difference of two of these outputs up to the [grid error](../hs-cube/equations.md#data-for-a-trial). The preceding product step pays for the rounded data, especially the diagonal of the Gram. The score circuit uses only the parallel gates described above.

Set $\mu=\nu/2$ and
$$
    W_*=(1000\ln(4M))^c,\qquad
    \delta=\frac{\mu}{10^8 W_*}.
$$
Start at $\Delta=5$ and multiply by $1-\delta$ until the value would be below $\mu$. Associate to each tried value the spectral subspace where $2\mu-L$ has eigenvalues in $((1-\delta)\Delta,\Delta]$. Call its dimension $p_j$. By the trace and lower bound we have $\sum_j\Delta_jp_j\ge\mu k$, since eigenvalues not covered are at most $\mu$. For each trial set $\lambda=2\mu-\Delta$ and use dyadics $|\lambda'-\lambda|\le\delta\Delta/4$, $2\delta\Delta\le\omega\le3\delta\Delta$. Use $\lceil\Delta/\mu\rceil$ copies of each trial and pad by repeats to a power of two $R$. Thus
$$
            R\le20/(\mu\delta),\qquad
            \sum_{\rm copies} p_j\ge k .                           \tag{4}
$$
Put $\theta=1/(RW_*)$, $P_0=\lceil10^4/\theta\rceil$ and $h=\lfloor M/k\rfloor\ge M/(2k)$.

The free vector in each trial is $v$ supported on $J$. The other main registers are determined by
$$
              (L-\lambda'I)v=\omega q,\qquad z=Tv .               \tag{5}
$$
Store $q$ on $J$. Crucially, **store $z$ itself**, so the solver's input box directly bounds every desired projection. To prevent the stored images and residuals from contributing all the length, also store the following length-$M$ vectors.

* Make $P_0$ copies of a packet of $h$ disjoint repetitions of the $k$ live coordinates of $v$, padded by zeros.
* Make one packet of $h$ disjoint repetitions of $q$ as well.

A public permutation packs $J$ first. Repeated doublings and the binary expansion of $h$ build a packet in $O(\log M)$ stages by sums and disjoint moves. Enforce the packet equalities and (5) through the scaled circuit. Tie extra copies of the completed packet directly. All gains are polynomial, including $1/\omega$. The two packet multiplicities serve different purposes. The $v$ packets pay for energy. Repeating $q$ ensures the leverage bound on the whole kernel even outside the chosen spectral bin.

Use common padding across all trials. Take the orthogonal direct sum of their normalized Hadamards and mix corresponding output coordinates by normalized Walsh on the $R$ trials, separately on selected and unselected outputs. This is one normalized sign Hadamard, since each resulting entry uses just one trial and one Walsh sign. Use the union of allowed columns and of the selected rows. The total number of allowed positions, again denoted by $n$, is $\widetilde O(M)$, eventually at most $M^3$. The input kernel is the direct sum of the trial kernels, with $K=Rk$. Mixing preserves residual norm and singular values. Use
$$
                            s=P_0 h k .
$$
We have $s\le n$, $n/s$ polylogarithmic and $W\le W_*$.

For a unit $v$ in its spectral bin, $\|q\|\le1$ by the choice of $\omega$. Also $\|z\|_\infty\le1$. Thus every coordinate of the entire exact tuple is bounded by one and its squared norm is at least $P_0h$. On the image of this bin every coordinate functional has norm at most $1/\sqrt{P_0h}$. The direct sum over the bins gives (1) by (4), with dimension at least $k=K/R$.

For any exact tuple of norm one we have $\|v\|\le1/\sqrt{P_0h}$ and $\|q\|\le1/\sqrt h$ from the packets. Hence $z$ also has peak at most $1/\sqrt h$. The other coordinates are no larger by the chains and internal scaling. This gives squared leverage at most $1/h\le2k/M$ on the whole kernel. The stated bound follows since $n=\widetilde O(M)$.

### Extracting a move

Choose the trial with largest squared length in any answer. It has squared length at least $P_0 h k\theta$. By (3) its corresponding exact tuple has at least half this length squared and peak at most $1+M^{-10}$. In that tuple the unscaled $v$ packets have squared length $P_0h\|v\|^2$. The $q$ packet has squared length at most $4hk$, and the stored $z$ has squared length at most $3h\|v\|^2$ by $\|T\|^2\le3md/k$ and $M\ge2md$. Counting the original $v,q$, the chains, ties, slot pairs and the two halves yields
$$
          \|x_{\rm exact}\|^2
              \le 200 P_0 h\|v\|^2+200 h k .
$$
Indeed for the main registers before copies each chain costs at most $4/3$, and each of the three duplications costs at most two, with internal squared length $o(1)$. As $P_0\theta\ge10^4$ this implies $\|v\|^2\ge\theta k/500$.

By (5),
$$
 \frac{v^\top L v}{\|v\|^2}
 \le \lambda+\delta\Delta/4+
                 6\delta\Delta\sqrt{500/\theta}
 \le 2\mu-\Delta/2.
$$
For the last step use $\delta^2/\theta\le20\delta W_*/\mu=2\cdot10^{-7}$. Read the actual plus slot for $v$ and divide by eight. The $M^{-10}$ difference in Euclidean norm changes the unscaled quotient by $O(M^{-9}/\sqrt{\theta k})$ since $\|L\|=O(k)$. The stored $z$ bounds each rounded projection in (5) by $1+M^{-10}$ on the nearby tuple. The readout changes these by at most $M^{-10}$ since each row has norm at most one. Restoring the original data costs $O(d^{-21})$ in the $k$-scale score and $O(d^{-23})$ per affine projection. Since $k_0/k\le2$ and $\Delta\ge\mu$, the original score target follows. Both input and test peaks are at most one after scaling. The squared motion is at least $\theta k_0/10^6$ eventually.

The [cumulative walk](../hs-transcripts/motion.md#paying-for-a-list) now applies. Every constructed instance has order $\widetilde O(md)$, costing at most one original sign per simulated entry. Each actual move is paid for including the products needed to prepare and use it. Larger banks can use the [existing scan](../kh-sprint-2026-12-19/h1/scan.md). This establishes the implication, leaving deterministic construction in (2) as the open algorithmic step.
