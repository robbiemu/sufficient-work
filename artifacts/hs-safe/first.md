# The first flat block already needs a large family of completions

Use exactly [the block operation](construct.md#one-call-commits-all-the-new-signs) on one flat unit input. Put $\lambda=\sqrt{2\ln(4d)}$, $L=\lceil\ln(128d^2)\rceil$, $a=1/16$ and $c=\lambda/\sqrt d$. Take sufficiently large dyadic $d$. The paid head is just the anchor column, made all ones by row signs. Its committed sign can be either value. The first block $S$ has $k$ other prescribed positions. For any $1\le k\le \lfloor d/(8L^5)\rfloor$ the other positions fit in the remaining $8L^5-1$ blocks by nearly equal division, meeting (5) there. The case $k=\lfloor d/(8L^5)\rfloor$ is the ordinary balanced first block.

Call a list of surviving tables **obstructing** if no common word meets the actual rounded integer budget (1) on all its members. The list may depend on the transcript. We seek its minimum cardinality, with infinity when there is a common answer. Let
$$
                   k_*=\frac{\sqrt d\ln d}{2\lambda}.
$$

1. If $k+1\le k_*$ then every word works. For any fixed $\gamma>0$ and $(1+\gamma)k_*\le k\le d/(8L^5)$, there is no common word at the anchor transcript. Even after any deterministic strategy makes at most $d/2$ additional scalar probes, there is a path where the minimum obstructing list has size
$$
                    \exp\big(\Theta(d\ln d/k)\big).                  \tag{1}
$$
The lower estimate on the list size holds at every transcript. The strategy may read outside the block.
2. For the balanced first block this is $\exp(\Theta(L^6))$. Deterministically obtaining one acceptable word costs at least $\Omega(d\log^2d/\log\log d)$ further probes in the worst case. A deterministic near-linear probe solver for just these first blocks at all sufficiently large dyadic widths implies near-linear deterministic probes for all polynomially bounded integer products at dyadic orders.

These are results about actual packets with an allowed block ordering. A solver need not use this reduction. The list size is **not** a query lower bound of the same order. Reading the whole matrix always suffices.

## Pass and fail criteria

For independent fair block signs $z$ write $Y=A(p+v\odot z)$ where $p$ is the signed anchor of magnitude $c$ and $v=c1_S$. Set $w=\exp(-(k+1)c^2/2)=1-o(1)$ and recall $G(y)=\cosh([|y|-a]_+)$. The score is $w\sum_i G(Y_i)$. Every word of score at most $1.4d$ passes the rounded packet. Indeed the interpolated score is at most $1.4(1+L^{-8})d$. In (8) of the [construction](construct.md) the normalized real cost is
$$
          (1-L^{-6})\frac{\widehat E-dw}{1.55d-dw}
$$
and rounding costs at most $\sqrt d/(2d^3)$. Conversely every passing word has score at most $1.65d$ and $\|Y\|_\infty\le\lambda^2$ by the endpoint argument there. In particular the [public energy bound](construct.md#using-paid-entries) gives the assertion through $k_*$ since its per-row bound before multiplying by $w$ is $1+(G(cu)-1)/u$ for $u=k+1$. This increases with $u$ by convexity, reaching at most $1+\sqrt d/k_*=1+o(1)$ at the real endpoint $u=k_*$.

## Why a small list always agrees

Fix a table and write $V=kc^2\le L^{-4}$. For $h=(\ln d)/8$ the probability of any $|Y_i|>h$ is at most
$$
                2d\exp(-(h-c)^2/(2V))
                 \le\exp(-\Omega(d\ln d/k))
$$
by the fair-sign tail. Here $d\ln d/k\gtrsim(\ln d)^6$ in our range. On the complement,
$$
       \sum_i (G(Y_i)-1)\le e^h f(z)^2,\qquad
       f(z)=\left(\sum_i [|Y_i|-a]_+^2\right)^{1/2}.
$$
This follows by integrating the second derivative of cosh. Also $\mathbb E f^2=o(1)$, since $\|Y\|^2=d(k+1)c^2$ deterministically and the chance that any coordinate leaves $[-a,a]$ is at most $2d\exp(-a^2/(8V))$. Thus a failure with no large coordinate needs $f\ge\sqrt{0.4d}\,e^{-h/2}$.

Here $f$ is convex and $\lambda$-Lipschitz on all of real space, being distance to a box after an affine map of operator norm $\lambda$. For clarity we prove the concentration estimate used. For a positive random variable $Z$ put $\operatorname{Ent} Z=\mathbb E[Z\ln Z]-\mathbb E Z\ln\mathbb E Z$. On a product of coins this is at most $\sum_j\mathbb E\operatorname{Ent}_j Z$ for single-coin conditional entropies. Indeed split the entropy exactly into expected conditional entropy and entropy of the remaining conditional mean. Induct and use convexity of entropy in its argument, which follows by Cauchy–Schwarz on its second derivative $\mathbb E[B^2/Z]-(\mathbb E B)^2/\mathbb E Z$ in direction $B$.

For $Z=e^{sf}$, $s>0$, Jensen bounds each conditional entropy by $\operatorname{Cov}_j(Z,\ln Z)$. For the two values $u\ge v$ of $f$ this covariance is $(e^{su}-e^{sv})s(u-v)/4\le e^{su}s^2(u-v)^2/4$. Consequently
$$
 \operatorname{Ent} Z\le s^2\mathbb E\left[ Z\sum_j[f(z)-f(z^{(j)})]_+^2\right]
                   \le 4s^2\lambda^2\mathbb E Z ,
$$
where $z^{(j)}$ flips one sign. A single subgradient at $z$ bounds all the positive differences by twice the respective absolute components and has norm at most $\lambda$. Integrating the derivative of $\ln(\mathbb E e^{sf})/s$ from zero gives $\Pr(f\ge\mathbb E f+t)\le\exp(-t^2/(16\lambda^2))$. Thus the second failure event has probability at most $\exp(-\Omega(d^{7/8}/\ln d))$. For $k\ge k_*$ this is smaller than the first upper bound in scale. A union bound proves the lower estimate in (1), uniformly for any list, including after additional observations.

## Hiding many aligned rows

Let $m$ be the least dyadic integer at least $k+1$. Include the anchor and the active columns among the first $m$ sites in a public ordering. For independent order-$m$ Walsh tables $V_b$ with freely signed columns other than column zero, use the raw table
$$
                   A[(b,y),(r,j)]=W_{d/m}[b,r]V_b[y,j].
$$
It is Hadamard by summing over $r$ first. The anchor is all ones. Assign newly touched physical rows to consecutive slots in order, ignoring the already known anchor. Answer using fixed unsigned inner tables. After at most $d/2$ further probes, at least $d/(2m)$ whole groups of rows are untouched, since $m\mid d/2$. Their inner column signings remain arbitrary. This works against adaptive arbitrary reads. Complete the row ordering once and for all.

For each proposed word choose those signs so that row zero of every untouched inner table reinforces the anchor on the block. Those rows have magnitude $(k+1)c$. Together they contribute at least
$$
              \frac{d}{2m}\,w\,G((k+1)c).
$$
This exceeds $1.65d$ when $k\ge(1+\gamma)k_*$ for large $d$. Indeed $m<2(k+1)$ and $e^{cu}/u$ increases for $cu>1$. At $u=(1+\gamma)k_*$ the ratio grows as $d^{\gamma/2}/\sqrt{\ln d}$. Using one completion per word suffices for (1) if $k\le 2\lambda\sqrt d$ because then $k=O(d\ln d/k)$.

For larger $k$ use just one of the untouched groups. A random column signing makes its first row violate the endpoint for any fixed word with probability at least $\exp(-C d\ln d/k)$. Indeed prescribe a signed subtotal on the $k$ sites in the anchor direction equal to the least integer of parity $k$ above $\lambda\sqrt d$. It is at most $0.6k$ for large orders. Its fair binomial mass is at least $(k+1)^{-1}\exp(-C'(\lambda\sqrt d+2)^2/k)$ by tilting to a binomial having that count as its mean and hence a mode. The relative entropy from one half is at most a constant times the squared bias on this interval by Taylor's theorem. The factor $k+1$ is absorbed. Taking $\lceil 2k\exp(C d\ln d/k)\rceil$ independent tables and summing miss probabilities over $2^k$ words proves the other side of (1).

## What it costs to choose

For the balanced block, a passing word gives
$$
                  \|A(1_S\odot z)\|_\infty\le\lambda\sqrt d+1 .
$$
This follows by removing the anchor and dividing by $c$. On an arbitrary supplied table, read one column outside $S$ to normalize rows before running the selector. Absolute peaks are unchanged. The [mass bound](mass.md) for the prescribed normalized indicator gives $G_{\rm mass}=k/(\lambda\sqrt d+1)=d^{1/2-o(1)}$. Thus the lower bound on further probes follows even after subtracting the $d$ normalization reads. For any dyadic private order $t$ and fixed polynomial input cap take $d$ dyadic of order $t^2\log^{16}(2t)$. Then $G_{\rm mass}$ dominates $2^{16}tJ\ell$ in (1) of that proof. Its transfer gives near-linear deterministic probes for exact products if these first steps are cheap. This argument pays no attention to which word the selector chooses.

The example isolates the difficulty in the very first large block. Every small set of alternatives can agree even while the full transcript forces further observations. A search that asks for two completions with disjoint sets of good choices will miss this obstruction.

## Leading constant in the logarithm

The two estimates can use the same deviation threshold. In the range of (1) set
$$
       b=\frac{\ln k}{ck},\qquad
       I(x)=\tfrac12\big((1+x)\ln(1+x)+(1-x)\ln(1-x)\big).
$$
The natural logarithm of the minimum obstructing size on the constructed path is
$$
                          (1+o(1))\,k I(b).                          \tag{2}
$$
The corresponding lower bound holds for every transcript. For the balanced first block this logarithm is asymptotic to $L^6$. Indeed $b=o(1)$ there, $\ln k\sim\ln d$, $L\sim 2\ln d$, and $k I(b)\sim d(\ln k)^2/(2k\lambda^2)$.

Here $b$ decreases with $k$. At the smallest allowed $k$ it tends to $1/(1+\gamma)$, so stays bounded away from one. Uniformly $I(b)\asymp_\gamma b^2$ and $I((1+o(1))b)=(1+o(1))I(b)$ by the Taylor series at zero and continuity on positive compact subintervals. Thus $kI(b)\asymp_\gamma d\ln d/k\gg\ln d$.

In the small-list proof use $h=\ln k-4\ln\ln d$. The convex tail has exponent at least a constant times $d e^{-h}/\lambda^2$, of order $(d/k)\ln^3 d$, negligible in probability compared with the term we retain. For one coordinate the exponential bound on a sum of $k$ fair signs, optimized at tilt $\operatorname{atanh} x$ for $x=(h-c)/(ck)$, gives $2\exp(-k I(x))$. Here $x=(1-o(1))b$, and the union factor $d$ costs lower order in the logarithm. This proves the lower estimate in (2).

In the row-group construction use **one identical random signing across every untouched group**, with independent fair signs on the $k$ active positions. For any proposed word require the signed subtotal in the anchor direction to be the least integer of parity $k$ above $(\ln k+6)/c$. Its ratio $x$ to $k$ is $(1+o(1))b<1$. At least $d/(2m)$ coordinates then have magnitude above $\ln k+6$, so their score alone exceeds $1.65d$ by $m<2(k+1)$ and $w=1-o(1)$. The probability of the subtotal is at least $\exp(-kI(x))/(k+1)$ by the binomial tilt already used. Taking $\lceil 2k(k+1)\exp(kI(x))\rceil$ independent such completions covers all words with positive probability. This proves (2). The logarithm here measures how many *alternative tables* are required to refute simultaneous success. It does not estimate the time required to find any one of them.
