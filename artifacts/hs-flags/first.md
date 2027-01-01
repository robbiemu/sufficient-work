# A first report can pass, stall or be used a second way

Compare [product-only correction (5)](clipping.md#just-bounded-products) with the [one-row coset example](erasure.md#one-row-and-a-small-coset). On this **same initial state**, using just the winning scale, some legal replies solve the motion immediately. Others fail the measured test on the first step for every fixed inverse-log $\eta$, even simultaneously on all promised trial bins. No corrupted bit is needed. On the specific failing reports below it suffices to keep a second scale.

## Setup

Use $m=1$, $k=d$, $L_{\rm sc}=0$ and the example's fixed coset $B=\{z_{\rm bits}=0\}$ with $|B|=\rho d$ and $g=d^{1/(2p)}$ for fixed even $p\ge4$. Write $b=|B|$ and $s=(-1)^{b_{\rm bit}+x^\top y}$ on $B$. It is balanced there. The transform of $1_B s$ under raw Walsh $A$ has peak $\sqrt{2b}$ by summing the individual bit and the two strings. Use the actual rounded map $E=A\operatorname{diag}(V)$ with $V$ equal to $\beta\sim e^{-4}g/d$ on $B$, ignoring zero offsets. Thus $\sqrt d\,\beta$ is polynomially small, whereas $\beta b$ grows polynomially. The residual map $F=fI$ is scalar on each trial since the score is zero.

Use exactly the [packet-only call and parameters](clipping.md#how-large-a-subtotal-suffices). In particular $h'=M/d$ and $s_0=h'\mu\delta d/(16\ell)$, with $P$ the packet copy count. The measurements are on the $M$-packet. Use the [scale and edge extraction](lift.md#one-signed-subtotal-despite-bad-edge-information) at this width. Write $N$ for the compiled kernel side. The length promise is $P s_0$ and the required witness length squared is only $P s_0/W_N$. All choices of the free extra vector below are zero.

### Immediate success

On the bin containing $2\mu$, $|f|\le1$. Use the full sign word $w$ of the coset example, so $\|Ew\|_\infty<1/2$ and the packet has squared length $M$. The scale $1/2$ has all bits set, the scale one none, and the smaller scales lose. The signed adjacency on the packet is the conjugate of the unsigned mixing matrix by the repeated signs. Its power used for extracting signs has the same conjugation, and the unsigned power is strictly positive entrywise. Indeed its operator difference from averaging is at most $\xi_{\rm mix}^{\lceil4\log_2 M\rceil}<1/M$. Hence the aggregated signs and the subtotal are $z=\pm h'w$ and $h_0=h'd/4$. The minimum-norm input $v_b=\pm w/4$ passes before any correction, meeting both graph caps, length and score.

### Legal failure on every promised bin

For a promised bin the [copy count estimate](clipping.md#how-large-a-subtotal-suffices) on a boxed assignment of squared norm at least $P s_0$ gives
$$
        P s_0\le24P M/\max(1,f^2)+36M+1 .
$$
This uses $|v_j|,|f v_j|\le1$. Since $P\ge1024W_*M/s_0$, we have $\max(1,f^2)\le25 M/s_0$ eventually. Let $t$ be the largest dyadic power at most $1/\max(1,|f|)$. Thus $t^2\ge s_0/(100M)$ and $t/4$ is well above the smallest measured scale $1/R$.

On $B_+=\{i\in B:s_i=1\}$ take $x_i=t$, on $B_-=B\setminus B_+$ take $x_i=-t(1-1/d)$, elsewhere zero. Then $x,Fx$ are boxed and
$$
         \|Ex\|_\infty\le t\beta(\sqrt{2b}+1)=o(1).
$$
Its packet has squared length at least $(1-1/d)^2\rho M t^2\ge(1-o(1))\rho s_0/100$. This supplies a legal answer since $\rho$ is fixed and $W_N\to\infty$, even if it would not supply the initial promise. All measurements can be reported without errors. Set the scale $t/2$ bits on $B_+$ as forced, and clear the free bits on $B_-$. At $t$ and above every bit must be clear. At $t/4$ the bits on both parts are forced set. Thus $t/2$ wins by a factor two over $t/4$, and over every smaller scale.

This gives $d'=h'b/2$, $a'=t/2$, $h_0=th'b/8$. In aggregating signs on $B_+$, up to global reversal only $o(d')$ packet signs can disagree by the signed subtotal estimate. In particular $z$ is supported there, $\|z\|_\infty\le h'$,
$$
              \|z\|^2=(1+o(1))(h')^2b/2,\qquad
              |\mathbf1^\top z|=(1+o(1))h'b/2 .
$$
Now $v_b=h_0 z/\|z\|^2$ has input peak at most $(1+o(1))t/4$ and residual peak at most $(1+o(1))/4$. Its zeroth output has magnitude $(1+o(1))t\beta b/8\to\infty$.

In the notation of (5), $J_0v=(v,Fv,Ev)$, $K=J_0P_z$ and $e$ is the residual beyond the cap two. Only physical outputs overflow. These outputs are constant over the coset-frequency bits for fixed remaining frequency, so their clipped residual $e_E$ has the same property. Thus $A^\top e_E$ is supported on $B$. With $d_*=K^\top e$ this gives
$$
      \frac{\|d_*\|^2}{\|e\|\,\|Kd_*\|}
       \le\frac{\|P_z E^\top e_E\|}{\|e\|}
       \le\sqrt d\,\beta =o(\eta).
$$
Here $d_*\perp z$ so the identity component of $K$ gives the first inequality. The gradient is nonzero by feasibility of the subtotal with caps one and the nonzero overflow, as in the descent proof. Each promised bin can receive its own such reply. An unpromised bin can simply return unusable data. This defeats a guarantee for that particular measured test at the first step.

### A second scale

For this specific report choose the active mask at $t/4$ and put a plus sign wherever the $t/2$ bit is set and a minus sign elsewhere on that mask. The result on one repetition is exactly $1_B s$. The vector $v=(t/4)1_B s$ has both input and $F$ peaks at most $1/4$, test peak $o(1)$ and zero score. Its squared length is
$$
          t^2 b/16\ge \rho s_0 d/(1600M)
                    = \rho\mu\delta d/(25600\ell) .
$$
This exceeds the required $\mu\delta d/(2^{18}\ell^2 W_*)$ for large $d$. The bits alone give this proposal, which can be tested by the same products without assuming the signs have this explanation. It is a different proposal and need not retain the first subtotal exactly.

For example on eight live positions of a larger packet, four values $1$ and four $-(1-1/d)$ give scale scores $4/4=1$ and $8/16=1/2$. The winning subset alone has a constant component. The difference between the two halves cancels it. The score calculation here illustrates selection only. The failure estimate needs growing cosets. This example does not show that more scales always help, or a lower bound against algorithms using the full replies.
