# Finite scores can help. Their best possible gain can be tiny.

Fix the [full-gradient oracle](finite-keys.md) with $k=16$ head winners (I), $n=48$ others (O). A perfect panel selects the identical set by full score. Require a false assurance probability of at most $\alpha=1/20$ on **each fixed failing panel**. Write $p$ for the minimum probability of assuring over perfect panels. A cap $b$ counts distinct full probes before deciding, including any used to choose later probes. The targets here are exact membership, raw update cosine at least $4/5$, or centered update cosine at least $4/5$. Require defined updates on perfect panels.

At **32 full probes**, the optimum $p_*$ on the strict 65,536-level family below satisfies, for each target separately,
$$
 \boxed{\quad 3/40 + 5\cdot10^{-647} < p_* < 3/40+8\cdot10^{-303}.\quad} \tag{34}
$$
The left side uses the finite scale adaptively. The right side holds even if all candidate lengths, head gradients, forward activations and the entire classifier function are given and each requested gradient is returned in full. The family works with binary32 coordinates and the [specified binary32 score reductions](rounded.md). The upper bound also applies to any larger domain containing this family with these oracle restrictions. The strict improvement over $3/40$ needs a known finite ordered alphabet. With arbitrary distinct real keys the exact optimum is $3/40$ by the [original comparison reduction](../../tc-overnight/t/theory/minimax.md), also recovered directly below for exact membership.

This is a minimax statement about unconditional release on perfect panels. It does not estimate correctness among released panels. The tiny increments require precise randomization and are of mathematical interest only. The [31 versus 62 probe requirements](same-function.md) for **unit** coverage are unchanged.

## A finite adaptive advantage

Choose independent uniform prefixes of 15 I and 16 O. Let $y$ be the greatest O observed, expressed as a level index from 1 (least) to $M$. Make the last probe another O with probability $f(y)=R^{1-y}$ and the last I otherwise, using uniform sampling without replacement. Test whether every sampled I beats every sampled O. Any perfect panel passes.

On any panel with an exchange, the best O beats the worst I. If both are observed the test fails. Write $z$ for that O's level and $Y$ for the greatest of 16 O sampled uniformly from the other 47. With probability $32/48$ the best O was absent from the prefix. In that case it is hit with probability $f(Y)/32$ and the worst I was seen with independent probability $15/16$. If the best O was present, avoiding a witness requires omitting the worst I from the first 15 and choosing another O. Hence the pass probability is at most
$$
 q-\frac{15\,\mathbb E f(Y)-16 f(z)}{768},\qquad q=2/3.
$$
Packing all remaining levels immediately below $z$ minimizes $\mathbb E f(Y)/f(z)$. More precisely it is at least
$$
 H(R)=\sum_{d=1}^{32}R^d\binom{47-d}{15}\big/\binom{47}{16}.
$$
The index $d$ counts the rank distance from the top. Take $R=45/44$, so $15H(R)>16$. With $\eta=(15H(R)-16)R^{1-M}/768>0$, release on a pass with probability $\alpha/(q-\eta)$. This exceeds $\alpha/q$. The rule covers all strict levels, including arbitrarily many exchanges. A known total order on a finite set of possible (score, priority) pairs works too, with its own $M$. The bound assumes private randomness of arbitrary precision. Neither sampling the coin nor invoking full fallback on refusal is free. By contrast a fixed split of 16 I and 16 O with thinning $\alpha/q$ already gives $3/40$.

## An explicit pair of adversarial measures

The following upper bound works for $n\ge k\ge2$, $2k\le b<k+n$. Set
$$
 t_0=b-k,\qquad q=1-t_0/n,\qquad
 g=\frac{n}{n-t_0+k-1},\qquad h=g/n,\quad l=1/n .
$$
Here $g>1$ and $kh\le1$. For $L\ge1$, $M\ge k+n+2L+1$, the worst perfect coverage satisfies
$$
 p\le\frac{\alpha}{q}\left(1+\frac{1-1/g}{g^L-1}\right).       \tag{35}
$$
We require free assignments from this ordered alphabet, or just the assignments below with row-local replies, identical initial observations and failure under each constructed one-exchange word.

Arrange $n$ low reserve levels for O and $k$ high ones for I, one per ID. Insert an extra level strictly between the two greatest low reserves. Between low and high reserves put $L$ successive pairs of levels $I_d<O_d$, in increasing order. Use independent random marks at integer times $1,\dots,L$. At each time, an I clock names any specified I with probability $h$ (blank for the remaining probability) and an independent O clock names any specified O with probability $l$. The clocks can repeat an ID.

At a cutoff $a=1,\ldots,L$, form a perfect panel as follows.

* Give a uniform distinguished I level $I_a$. Every other I takes its first mark **strictly after** $a$, or its high reserve if none.
* Each O takes its first mark looking backwards **strictly before** $a$, or its low reserve if none.

Independently distinguish a uniform O. Changing its reply to $O_a$ gives the corresponding bad panel. Exactly one exchange occurs. At cutoff zero use only a **bad** panel. All O take their low reserves. A uniform distinguished I takes the inserted level. Other I look forward from time one. Again there is exactly one exchange.

Use weights $\pi_a=g^a$. Let $P$ be the sum of weighted perfect laws for $a=1,\dots,L$ and $B$ the sum of weighted bad laws for $a=0,\dots,L$. They are **unnormalized**. Every marginal on any fixed $b$ labelled IDs satisfies
$$
                        B_{\rm obs}\ge q P_{\rm obs}            \tag{36}
$$
at every atom. This is enough for adaptive probes. Pad stopped histories to $b$ distinct probes, preserving the recorded decision. For each ordered list of IDs and replies the probability over private randomness of following that list and assuring is a function only of those replies and the common information. Multiply (36) by this probability and sum. Thus $\alpha\sum_{a=0}^L\pi_a\ge q p\sum_{a=1}^L\pi_a$, which gives (35). There is no conditioning on a data-dependent final split.

### Why the marginal inequality holds

For the requested IDs write $s$ for the number of I, $t=b-s$, $j=k-s$, $A=1-sh$ and $D=1-tl$. In $B$ at positive cutoffs, missing the distinguished O accounts for $(1-t/n)P_{\rm obs}$. We still need $(j/n)P_{\rm obs}$. If $j=0$ we are done. Otherwise
$$
                      A\ge g(D+j l),                            \tag{37}
$$
since $t-j=t_0$ and $s\le k-1$. A single step of either clock can hit at most one queried ID. Once its first queried mark has been exposed, the further queried marks come from fresh independent clocks. Already seen or unqueried IDs are simply ignored. This applies whether that first ID was marked by a clock or designated at the cutoff.

First suppose $s>0$. Extend the I clock indefinitely above $L$ for convenience, mapping all marks above $L$ to the corresponding high reserves at the end. Let $x$ be the earliest queried I time. Let $y$ be the latest queried O time, using $y=0$ if all queried O are at their reserves. On the support of $P$, $x>y$. For $y>0$ keep the IDs of the two extreme marks fixed. The common conditional factors for all more distant observations can be dropped. At $a=x$ the named I is distinguished with probability $1/k$. For $y<a<x$ the distinguished I is unqueried with probability $j/k$, and the named I is first hit at $x$ with probability $h A^{x-a-1}$. The corresponding O term is $l D^{a-y-1}$. Hence the perfect mass is at most
$$
 \frac{l}{k}\left[\pi_x D^{x-y-1}
            +j h\sum_{y<a<x}\pi_a A^{x-a-1}D^{a-y-1}\right].    \tag{38}
$$
We allowed extra positive terms with $a>L$ using the same formula for $\pi_a$. For $y=0$ replace the prefactor $l/k$ by $1/k$ because no O hit is needed.

Put $m=x-y-1$. The bracket in (38), divided by $g\pi_y$, is
$$
       (gD)^m + j h\sum_{r=0}^{m-1} A^{m-1-r}(gD)^r
       \ \le\ A^m
$$
by (37) and $h=gl$. Empty sums vanish, and zeroth powers equal one. At cutoff $a=y>0$ in $B$, hit the distinguished O and miss the distinguished I. The mass is $\pi_y j h A^m/(kn)$, enough to cover $j/n$ of (38). At $y=0$ the special bad panel supplies $\pi_0 j h A^m/k$ by missing its distinguished I. This handles the larger prefactor there. The same comparison survives mapping high times back to reserves.

If $s=0$, divide out the same factors on the O side. The perfect mass is bounded by $l\pi_y g/(1-gD)$ at $y>0$, and by $\pi_0 g/(1-gD)$ at $y=0$. This is a geometric series. The available extra bad masses are $\pi_y/n$ and $\pi_0$ respectively. They suffice since $1-gD\ge k h$ by (37). This proves (36).

With arbitrarily many distinct levels, let $L$ increase. The split $k+t_0$ thinned at $\min(1,\alpha/q)$ matches the limit. This gives the corresponding infinite-alphabet result without a Ramsey argument. At $b=32,L=499$ the upper error in (35) is already below $4.28\cdot10^{-8}$.

## Realizing 65,536 levels without a score reversal

Start from the [zero-logit single-function construction](same-function.md) and [binary32 scoring contract](rounded.md). Keep $D_*=2^{22}$ as the norm denominator. For $1\le j\le65536$ use
$$
 t_i=3j\,2^{-40},\quad \tau_i=2j\,2^{-40}.
$$
Complete the variable block of length $1/D_*$ with the binary expansion rule applied to $2^{36}-9j^2$, dividing the resulting entries by $2^{40}$. All entries and shear coefficients are dyadic with at most 24 significant bits. Use query head $(0,1/1024,0)$, hidden cancellation coefficient $2/1024$ and coefficient 1 at the start of the variable block. Pad with the same rule applied to $5\cdot2^{18}-5$, divided by 1024, in 31 new zero candidate columns. This gives query length $3/2$. None of the fixed-function, unit-norm, shear or one-exchange direction arguments change.

The three nonzero dot terms are $a_i/1024,-a_i/1024,3j\,2^{-40}$. All partial sums have integer numerators of magnitude less than $2^{24}$ in units $2^{-40}$, so every permitted reduction gives the exact dot. There are at most 100 nonzero squared-norm terms and no subnormal nonzero products. As in the earlier bound, each nonzero score differs from exact by a factor between $(1-u)^{110}$ and $(1-u)^{-110}$ for $u=2^{-24}$. Both $65536/65535$ and every adjacent head ratio exceed $(1-u)^{-220}$. The probe returns the actual gradient, so its individual level is readable even if the ranking procedure rounds. Take $L=32735$ in (35). The proof does not assume that checkpoint parameters can be inspected without probing.

[Exact checks](finite_coverage.py) · [Output](finite_coverage.txt). Run `python3.11 -B finite_coverage.py | cmp - finite_coverage.txt` here. The checks include three small enumerations of the labelled marginals, the coin bound and the dyadic completion. The first prototype collapsed the whole lower tail into high I reserves. This violated (36) already for $k=2,n=4,b=4,L=4$ when one queried I was at the lowest regular level and three O were at reserve. The extra **low** I in the special bad panel is essential to this proof.
