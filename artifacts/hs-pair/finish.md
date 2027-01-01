# Finishing the hidden-column signing

The [previous construction](../hs-safe/hidden.md) paid for the anchor and chose the first $k$ other signs. Section 1 of the [independent assessment](../../records/80ffd7ef-43bd-4a1c-8122-18d78e207c60.md) extends **those choices** all the way to a sharp flat signing. We verify the extension here. The private tables stay arbitrary.

Write $d=Bt$, $B,t$ dyadic and $d$ sufficiently large. From individual sign reads observe
$$
 M[(a,y),j]=\sigma_{a,y} W_B[a,b] A_b[y,h],
 \qquad j\longleftrightarrow (b,h).
$$
The column bijection and row signs are secret, the row addresses public. Each $A_b$ is an arbitrary order-$t$ sign Hadamard. The first input has magnitude $1/\sqrt d$ at every site. Absorb known signs into the word. Set
$$
 L=\lceil\ln(128d^2)\rceil,\quad k=\lfloor d/(8L^5)\rfloor,\quad
 \lambda=\sqrt{2\ln(4d)},\quad c=\lambda/\sqrt d,\quad t^2\le k.
$$
Call the anchor column $j_*$, its hidden block $b_*$. Order the blocks by $r=b\oplus b_*\oplus(B/2)$. An ordinary site can learn any bit of $b\oplus b_*$ with one new sign after caching row $(0,0)$ and the anchor, using the [four-entry ratio](../hs-safe/hidden.md#read-a-bit-only-while-it-matters).

**Conclusion.** With either anchor sign and arbitrary signs at the original partial block's selected sites, the algorithm retains the original first word, passes every remaining balanced packet and gives a complete mask with $\|Mz\|_\infty\le\lambda\sqrt d$. The mask costs $O(d\log d)$ operations and at most
$$
 \tfrac d2(\log_2 d-\log_2\log_2 d)+O(d)
$$
scalar probes in total. This matches the leading term of the [hidden Walsh lower bound](../kh-sprint-2026-12-19/h1/flat.md) under the corresponding access conditions. The promise contains all column permutations of a Walsh table. The leading term says nothing about the sharp second term. Materializing all integer packets separately takes $\widetilde O(d)$ work.

## What the prefixes must do

At a prefix with $n$ signs including the anchor, zero elsewhere in $z$, it is enough that
$$
 e^{-nc^2/2}\operatorname{avg}_{a,y}\cosh(c(Mz)_{a,y})\le1.4.            \tag{1}
$$
Indeed row normalization by the anchor preserves this quantity. In [the packet proof](../hs-safe/construct.md#one-call-commits-all-the-new-signs), $G\le\cosh$ and interpolation multiplies the upper bound by at most $1+L^{-8}$. With $w=e^{-nc^2/2}$, $B_r/d\ge1.55$ and $R=d^3$, the normalized integer cost from (8) there is at most
$$
 (1-L^{-6})\frac{1.4(1+L^{-8})-w}{B_r/d-w}+\frac{\sqrt d}{2R}
 \le\frac{1.4(1+L^{-8})}{1.55}+\frac{\sqrt d}{2R}<1.
$$
The ratio decreases in $w$. Only the anchor needs to be paid at the outset for large $d$. Divide the $d-1-k$ positions after the first packet as equally as possible over $8L^5-1$ more packets. Sizes are at most $k+1$, giving the required size and energy since $(k+1)c^2\le L^{-4}$. The construction proves (1) for every prefix, so these cuts can be taken even across a copying group.

## A mean bound for all binary prefixes

Let $f(i)=(-1)^{\sum_j i_{2j}i_{2j+1}}$ in binary, and $S_h(v)=\sum_{i<h} f(i)(-1)^{i\cdot v}$. With uniform frequency $v$ on a binary cube of length $4^m$ (number of frequencies), the assessment proves for $x\ge0$, $0\le h\le4^m$
$$
  \mathbb E\cosh(xS_h)\le\cosh^h(x),\qquad
  \mathbb E f(v)\sinh(x S_h)\ge0.                                   \tag{2}
$$
The first inequality works on shorter dyadic cubes by padding high digits with zeros on the summation index.

For a whole cube of size $N$, $S_N(v)=\sqrt N f(v)$ by the two-bit transform. Here $\log\cosh(x)/x^2$ is nonincreasing for $x>0$, since $\log\cosh(x)=\int_0^x\tanh u\,du$ and $\tanh(u)/u$ decreases. This gives (2) for full cubes. The empty prefix also works.

For the induction let $N=4M$, $h=uM+l<N$ with $0\le l<M$. Write $b=f(v_{\rm low})$, $A=\sqrt M b$, $T=S_l(v_{\rm low})$, $X=x\sqrt M$, $V=xbT$. For the two new independent signs $e,g$ the four possible formulas for $S_h$, as $u$ varies, are
$$
 T,\quad A+eT,\quad A(1+e)+gT,\quad A(1+e+g)-egT.
$$
The new frequency sign is $b(1+e+g-eg)/2$. Average first over $e,g$. The conditional hyperbolic cosine moment is $\cosh^u(X)\cosh V$ minus, only when $u=3$, $\sinh^3(X)\sinh V$. By the signed induction hypothesis the subtracted term has nonnegative expectation. Apply induction to the remaining $\cosh V$ and the full-cube comparison to $\cosh X$.

The four corresponding conditional signed hyperbolic sine moments are
$$
 \tfrac12\sinh V,\quad \tfrac12\sinh(X+V),\quad
 \tfrac12(\sinh(2X)\cosh V+\sinh V),\quad
 \tfrac14(\sinh(3X-V)+3\sinh(X+V)).
$$
Expansion gives nonnegative expectations by induction, except for the possible negative coefficient $3\cosh X-\cosh(3X)$ of $\sinh V$ in the last numerator. If negative, upper-bound $\sinh V$ by $\cosh V$ there. The resulting coefficient of $\cosh V$ is $3e^X-e^{-3X}>0$. This proves (2).

## First part of the word

Let $p_0=2^{\lceil\log_2(1024/\lambda^2)\rceil}\le1/2$ eventually. In blocks $0\le r<p_0B$ use $Y=r\bmod t$ and copy the sign at $(0,Y)$ multiplied by $f(\lfloor r/t\rfloor)$. Follow the previous selector including the order and signs on any partial block, then complete the interval in order.

At $N$ completed blocks the contribution at $y$ is, up to a common sign, $t S_{h_y}$ with $h_y\le\lceil N/t\rceil$. Only blocks assigned to $y$ contribute by orthogonality. Their relevant frequencies are uniform over the outer rows, since $r=it+y$ places the bits of $i$ above those of $y$. The retained partial signs, current incomplete block and anchor together cost at most $3t+1$ in raw perturbation. Use (2), $\cosh(x+a)\le e^{|a|}\cosh x$ and $t^2h_y\le Nt+t^2\le n+t^2$. The left side of (1) is at most
$$
                     \exp(c(3t+1)+c^2 t^2/2)=1+O(L^{-2}).
$$
This argument alone would allow reading all labels and continuing the same way to the end, skipping the paid anchor and charging at most two for replacing its ideal sign. For lower probe cost we need the ideal completed peak at this first boundary. The number $p_0B/t$ is a dyadic integer. A whole transform on paired bits (with possibly one unpaired bit) gives peak at most $\sqrt{2p_0d}\le p_0\lambda\sqrt d/16$.

## Later parts without reading every label

Set $h=\lceil\log_2(16\sqrt d/(t\lambda))\rceil$, $g=t2^h$. For $p=p_0,2p_0,\ldots,1/2$, use the interval $[pB,2pB)$ of block labels. Below its leading one write the varying bits as $(Y,u,v,e)$ of lengths $\log_2 t,h,h$ and the remainder. This fits since $16\sqrt d/\lambda\le g<32\sqrt d/\lambda$ gives $g^2\le pd$. Read only $Y,u$. Take groups of equal $(Y,u)$ in any order. Each contains $D_p=pd/g\le p\lambda\sqrt d/16$ sites.

Copy row $(0,Y)$ with phase $(-1)^{u\cdot v}$. To implement this without knowing $v$, let $a'$ have digits $u$ in the positions of $v$ and be zero elsewhere. Use
$$
              M[(a',Y),j]M[(a',Y),j_*]M[(0,Y),j_*].
$$
This uses just one further sign. The row signs cancel as required and the label displacement $B/2$ is outside the relevant bits.

At any output a complete group has zero contribution unless the inner row is $Y$, the frequency on the $v$ bits is $u$ and the frequency on $e$ is zero. Sum over the inner columns first, then over $v$ and $e$. At most one completed group in each interval can contribute, with magnitude at most $D_p$. Include the anchor virtually with its ideal sign when processing its group, skipping the physical site. The prepaid anchor costs at most two including replacement. Earlier completed intervals including the first have total fraction $p$. The current interval has at most one contributing completed group and one incomplete group. Thus
$$
 \|Mz\|_\infty\le 3p\lambda\sqrt d/16+2t+2,\qquad n\ge pd.
$$
Consequently (1) is bounded by $\exp(-5p\lambda^2/16+c(2t+2))<1$. At exit only completed groups remain and the peak is at most $\lambda\sqrt d/16+2t+2$.

For the price, retain columns discarded by the initial geometric filter according to their first nonzero high bit. These are the later dyadic intervals. The complete labels in the initial fraction cost $O(p_0 d\log B)=O(d)$ in addition to the linear screening charge. The remaining sites take $\log_2 g$ further label bits and at most one copy each. Caching, indexing, bucket construction and output fit $O(d\log d)$ operations. The proof certifies the packets without reading additional entries to measure their scores.

## A failure when the outer factors can vary

Run `python3 -B artifacts/hs-pair/finish.py`. The [replay](finish.py) checks the two moment inequalities by nonnegative polynomial coefficients for all prefix lengths through 256, small proxy schedules and 15 large dyadic parameter choices. The proxies test identities. They do not have the asymptotic budget, and some exceed 1.4. The large cases use rational bounds on $\ln 2$ without forming the matrices.

At $B=64,t=4$ use physical columns $j=4b+l$, original Walsh table $W_{64}[a,b]W_4[y,l]$, anchor zero signed $-1$, proxy $k=53$ and first region 16 blocks, $h=1$. At $y=1$ only, replace $b$ in the outer factor by the product of disjoint swaps
$$
 (1\ 33)(5\ 37)(3\ 41)(14\ 54)(15\ 47)(20\ 52)(21\ 53).
$$
This is still Hadamard by inner orthogonality across $y$ and outer orthogonality at fixed $y$. The four-sign ratio at column four and $a=32$ now differs across $y$. Both tables give exactly the same ordered 1,938 probes and word. The raw peak goes from 36 to 60, above $\sqrt{512\ln1024}=59.572\ldots$. Keeping the old partial sign $+1$ at site 180 saves a redundant copy probe. Reading that entry too, as in the first audit, gives the same two answers and 1,939 probes.

This example tests the use of a common outer Walsh factor in the assessment's construction. It rules out applying this word automatically to the larger family. It gives no obstruction to another common word or algorithm.
