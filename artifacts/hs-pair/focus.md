# Can the actual requests stay dense?

One particular legal oracle can make the [weight update](mean.md#sufficient-for-the-fully-mixed-pair-if-the-weights-can-concentrate) concentrate, even on a fully aligned, balanced flat pair. This is a limitation of the update **with arbitrary legal answers**. There are very good answers on this same instance.

Take $n=4^k$, $F_b=W_n$ raw Walsh in every block, $D_2$ the diagonal of a nonconstant character $\chi_h$, $D_1=I$, and use the aligned layout with $B/n\ge 10^{12}\ln(8d)$, $d=Bn$. Write $\theta=10^{-5}$. Start with $z_0(a,b)=(-1)^{a\cdot b}$ on two $k$-bit words. Summing in $b$ gives $W_nz_0=\sqrt n z_0$. This unmodified sign word keeps all weights equal.

Instead pick $t=\lfloor\theta\sqrt n/8\rfloor$ distinct negative sites of $z_0$ such that
$$
                  \left|\sum_{j\in T}\chi_y(j)\right|\le t/2
                          \qquad(y\ne0).
$$
For independent uniform negative sites, the single-character mean is $-z_0(y)/(\sqrt n-1)$. Eventually its absolute value is below $1/4$, so the probability of any failure is at most $2n\exp(-t/32)$ by the sign tail bound. The probability of any repeated site is at most $t(t-1)/(n-\sqrt n)<1/4$. Thus such a set exists.

Flip those sites, producing $z$. For sufficiently large $n$, $\alpha=t/\sqrt n$ lies in $[\theta/9,\theta/8]$. Put $x_i=W_nD_i z/n$. Then $\sqrt n x_1(0)=1+2\alpha$ while $|\sqrt n x_1(y)|\le1+\alpha$ elsewhere. The other output is shifted by $h$. Because $(1+2\alpha)^2\le(1+\theta/4)^2<1+\theta$, repeating this answer meets **every** local average constraint, including those after concentration.

After $B/2$ updates every test except those with $(i,y)=(1,0),(2,h)$ has weight at most
$$
          \exp(-B\theta^2/(9n))\le (8d)^{-100/9}
$$
times the largest. This follows by taking the difference of the two squared bounds in the update. All physical copies with the same label evolve together. Aggregating and normalizing by the largest weight gives joint mean at most $1/n+(8d)^{-100/9}$. In particular no fixed density guarantee holds throughout the run merely because the previous answers were legal. A selector choosing its answers more carefully could behave differently.

## Intermediate sizes really occur

Take $n=n_1n_2$ with both factors powers of four and $n_1\to\infty$. Tensor the perturbed word at $n_1$ with the unmodified word at $n_2$. Since the second has Walsh magnitudes $\sqrt{n_2}$ everywhere, the scaled magnitudes $\sqrt n|x_i|$ are independent of the second label. The same legality and gap estimates now hold for $n_2$ dominant labels per table. Choose the relative character on the first factor. The heavy sets are $\{0\}\times[n_2]$ and $\{h\}\times[n_2]$. The normalized joint mean is at most $1/n_1+(8d)^{-100/9}$ halfway through. Equal factors give $\sqrt n$ heavy labels per table.

There is also a way to put **arbitrary** sets of this size in the next request. Use independent private tables in the aligned layout. In all previous blocks keep the same Walsh inputs as above, but allow the same public relabelling of the private rows in each. This puts the two disjoint heavy sets on any prescribed disjoint sets of that size. The next block can carry a completely unrelated private table. These conclusions concern possible histories. They do not force an algorithm to choose them.
