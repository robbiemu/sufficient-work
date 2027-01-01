# Filling both cubes in the kernel

For a raw sign Hadamard $A$ put $H=A/\sqrt d$, $E=2P_J-I$, $D=I-2P_R$, $C=H^\top D H$ and $B=C_{J,J}=-Z$ for halves $J,R$. Extend by zero off $J$. The [two-half question](halves.md) asks for a long direction in two cubes with $v^\top C v\ge-2\nu\|v\|^2$. On the same instances one construction lands in $\ker B$ exactly and another passes with **half** its squared length outside the spectral space $B\ge-\nu$. We use the stronger output box of the [motion test](../hs-transcripts/motion.md#paying-for-a-list).

## Repeated factors

Let $d=2n^2$. In a supplied coordinate order assume
$$
 H=W_2\otimes U\otimes U,\qquad
 E=J_2\otimes S\otimes S,\qquad D=J_2\otimes Q\otimes Q,
$$
where $W_2$ is normalized Walsh, $J_2=\operatorname{diag}(1,-1)$, $U$ is any normalized sign Hadamard of order $n$ and $S,Q$ are diagonal signs. Define
$$
 T=U^\top Q U,\qquad L=U S U^\top,\qquad
 K=\sqrt n\max(\|T\|_{\max},\|L\|_{\max}).
$$
The maximum is entrywise. A deterministic construction gives
$$
 \|v\|_\infty,\sqrt2\|Hv\|_\infty\le1,\qquad
 P_J C v=0,\qquad \|v\|^2=d/(2K^2).
$$
At $K=1$ it puts **all** $d/2$ live inputs at $\pm1$ and **all** $d$ outputs at $\pm1/\sqrt2$. Any polylogarithmic $K$ gives enough length, without a general count of near faces.

Identify each slice with a matrix so that $U\otimes U$ acts by $M\mapsto U M U^\top$. Put
$$
 F=S T,\qquad F_+=(F+F^\top)/2,\qquad F_-=(F-F^\top)/2,\qquad x=(F_+,F_-).
$$
Both $S$ and $T$ are symmetric involutions. Conjugation by either sends $F$ to $F^\top$, so it fixes $F_+$ and negates $F_-$. The first conjugation gives $Ex=x$. The second gives $Cx=(-F_-,F_+)$, since $W_2^\top J_2 W_2$ exchanges the slices. Hence $ECx=-Cx$ and $P_JCx=0$. For each $(i,j)$ exactly one slice is live and its value is $S_{ii} T_{ij}$. Moreover
$$
 Hx=(U F U^\top,U F^\top U^\top)/\sqrt2=(L Q,Q L)/\sqrt2.
$$
Thus $\|x\|^2=n$ by orthogonality, and $v=\sqrt n\,x/K$ works. At $K=1$ the unit row norms force every entry of $T,L$ to have magnitude $1/\sqrt n$.

**Obtaining the word.** Read one fiber of the first slice of each half indicator to get $S,Q$ up to global signs. Either choice just changes the sign of $x$. Apply $A^\top$ to $(Q,0)$, with $Q$ vectorized. Each returned slice is $nT$. Form $nx$ on the live positions and apply $A$ to measure the output peak. Thus one transpose and one forward product, with $O(d)$ other work, give the construction including the scale. If $K=1$ is promised, the forward product is unnecessary. On an untrusted instance check support, both peaks and length directly and use one extra transpose on $D A(nx)$ to check $P_J Cx=0$. The test is sound even for a wrong layout and can report failure. All product arguments are polynomial integers.

In the [exact-real model](../kh-sprint-2026-12-19/h1/scan.md#statement) no oracle is needed on this promise. A raw slice with leading bits and one pair of inner indices fixed gives $\sqrt n U$ up to sign in $n^2$ reads. Compute $nT,nL$ from that slice. For two $n\times n$ matrices of signed integers of magnitude at most one, encode column $a$ of the first at powers $in$ of radix $8n$ and row $a$ of the second at powers $j$ (indices from zero). Sum products of the codes over $a$. At exponent $in+j$ the coefficient is the desired dot product. Decode in decreasing order by binary search and subtraction, since lower terms contribute less than half a unit. This costs $O(n^2\log(2n))$ operations with $O(n^2\log(2n))$ bits per register. There is no corresponding bit bound.

For fixed $U$ and independent uniform diagonal signs the chance of $K>t$ is at most $4n^2 e^{-t^2/2}$ for $t>0$, by the sign tail bound. This concerns a restricted distribution of halves. For $S=Q=I$ the construction has $K=\sqrt n$ and only $n$ tight inputs. It falls short even on some repeated-factor halves.

## A small example and a mixed spectrum

With $U=W_4$ in binary order and $S=Q=\operatorname{diag}(1,1,1,-1)$, both $T$ and $L$ have entries of magnitude $1/2$. At $d=32$ the construction uses all sixteen live signs. At each index with $S_{ii}=S_{jj}$ it uses the first slice and at each unequal pair the second. The two outputs add and subtract the slices, restoring two flat matrices.

Now take the [mixed Walsh instances](halves.md#large-row-sums-and-mixed-singular-values). Write $N=2^{2s}$, $s$ positive and even, $d=2N$. Let $W_N$ act on $(a,b)$ with $s$ bits each. Use
$$
 q(a,b)=(-1)^{a^\top b},\qquad r(a,b)=(-1)^{a^\top K_0 b},\qquad
 K_0=\operatorname{diag}\left(
 \begin{pmatrix}0&1\\1&1\end{pmatrix},\ldots,
 \begin{pmatrix}0&1\\1&1\end{pmatrix}\right).
$$
Here $H=W_2\otimes W_N$, $E=J_2\otimes\operatorname{diag}(r)$, $D=J_2\otimes\operatorname{diag}(q)$. When $4\mid s$, group the binary blocks in two equal groups. This is the repeated-factor case with $n=2^s$, $U=W_n$, $S,Q$ given by the smaller $r,q$. Their normalized Walsh transforms have magnitude one, by summing over the first input of each full-rank bilinear form. Conjugating the diagonal signs by Walsh gives translated transforms divided by $\sqrt n$. Thus $K=1$ for arbitrarily large orders.

There is an exact spectral calculation for every even $s$. Let $G=EC$. After reordering blocks,
$$
 G=\begin{pmatrix}0&1\\-1&0\end{pmatrix}
       \otimes F_0^{\otimes s/2},\qquad
 (F_0)_{ij}=r(i)q(i\oplus j)/4
$$
using $s=2$ in this last formula. The order-16 identity $F_0^5=I$ is a finite integer calculation. Start from each coordinate vector $u=e_j$, replace $u_i$ simultaneously by $r(i)\sum_h q(i\oplus h)u_h$ five times and obtain $4^5 e_j$ in all sixteen cases. See <code>powers</code> in [the replay](halves_check.py), using $16F_0$ instead of $4F_0$.

Consequently $G^5$ is skew-symmetric. For $Y=(G+G^\top)/2$, orthogonality gives
$$
                  16Y^5-20Y^3+5Y=(G^5+(G^\top)^5)/2=0.
$$
In the partition $J,J^c$ the first block of $Y$ is $B$ and the cross blocks vanish. Thus every nonzero eigenvalue of $B$ is of the form $\pm\sqrt{(5\pm\sqrt5)/8}$. Multiplying by the leading-bit sign anticommutes with $B$, pairing the positive and negative spectra. There are $(N\pm\sqrt N)/2$ positions in its two bit classes and every cross entry has magnitude $1/\sqrt N$. Hence $\operatorname{tr}B^2=(N-1)/2$. Irrationality of $\sqrt5$ gives multiplicity $(N-1)/5$ at each nonzero eigenvalue and $(N+4)/5$ at zero.

Take the column $y=B e_0$ on $J$. It is supported on one bit class, so $y^\top B y=0$. It is nonzero, orthogonal to $\ker B$ and fixed up to sign by the operator pairing opposite eigenvalues. For $\nu<\sqrt{(5-\sqrt5)/8}$, exactly half its squared length is on $B<-\nu$. Still $\sqrt N\,y$ works in both boxes with $(N-\sqrt N)/2$ tight inputs. Indeed its nonzero slice after scaling is $q(1-r)/2$ and the normalized transforms of $q,qr$ have magnitude one. This direction passes the Rayleigh test even though it fails the small-leakage test for the motion tolerance. On the subsequence $4\mid s$, the two-slice construction fills both boxes and has zero leakage.

The repeated tensor and the two factorizations of the half indicators give the exact conjugations. An arbitrary Hadamard need not have these features. The unrestricted cube algorithm and [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) remain open.
