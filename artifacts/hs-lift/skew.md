# A common reply from a sparse input to the Cayley transform

Use the [first flat call](whole.md), with $U=KH^\top$ and
$\lambda=\ln(100d)$. Choose any diagonal sign matrix $D$ for which
$I-DU$ is invertible. Put
$$
        V=DU,\qquad C=2(I-V)^{-1}-I=(I+V)(I-V)^{-1}.
$$
This matrix is skew-symmetric by orthogonality. Write its singular
values as $s_1\ge\cdots\ge s_d$. For even $0\le r\le d$, set
$$
       \Delta=\frac1d\sum_{j\le r}\ln(2+s_j),\qquad
       \nu=1+\frac1d\sum_{j>r}s_j^2 .
$$
There is a **complete common reply without errors** if
$$
        \nu\left(\Delta+
               \frac{\ln(2\lambda)\ln(2\nu)}{\lambda}\right)=o(1).
                                                               \tag{1}
$$
For instance, $r=0$ works when $\|C\|_F^2/d$ is bounded or grows
as any fixed power of $\ln d$ below one.

One can always choose $D$ maximizing $\det(I-DU)$. The maximum is
positive since the uniform mean is one by multilinearity in the
rows. Flipping the signs on $S$ multiplies that determinant by
$\det C_{SS}$. Indeed, right multiplication of the new matrix by
$(I-V)^{-1}$ gives the identity off those rows and $C$ on them.
Every principal minor of $C$ is then between zero and one. For
$t>0$ this gives
$$
       (1+t^2s_j^2)^{j/2}\le\det(I+tC)\le(1+t)^d
$$
using the paired imaginary eigenvalues on the left. Set $t=j/d$
to get $s_j\le ed/j$. Consequently $\Delta=O((r/d)\ln(ed/r))$
for $r>0$ by summing the logarithms. In particular, for these signs
one may discard $o(d)$ leading singular values if the remaining
mean square stays bounded.

## A sparse set of coordinates

For any $w$, set $x=(I+C)w$. Then
$$
          Vx=(C-I)w,\qquad \|x\|^2=\|w\|^2+\|Cw\|^2 .
$$
The magnitudes agree wherever $w$ vanishes. We will use
$w_i\in\{0,2,-2\}$ and keep $|(Cw)_i|\le1/2$ on its support.
There the larger magnitude is at most $5/3$ times the smaller one.

Split $C=R+C_0$ along its first $r$ singular directions, keeping
whole two-dimensional skew blocks so that $C_0$ still has zero
diagonal. Choose $p$ such that
$$
   \Delta+\frac{\ln(2\lambda)\ln(2\nu)}{\lambda}=o(p),\qquad
                               p\nu=o(1).
$$
For example take the geometric mean of the expression on the left
and $1/\nu$. Write $m=\lfloor pd\rfloor$. There is an inclusion
$J$ of $m$ coordinates such that
$$
   \|C_0J\|_F^2\le3m\nu,\qquad
   \|J^\top C_0J\|_F^2\le3mp\nu .
$$
For a uniform subset the means are at most $m\nu$ and $mp\nu$,
respectively. A pair of distinct coordinates is included with
probability at most $(m/d)^2$, and the diagonal vanishes. Apply
Markov's inequality to both bounds.

## Keeping many sign vectors in one class

Use natural logarithms for entropy. For an integer vector $Y$ of
dimension $n$, comparison with probabilities proportional to
$\exp(-t\|Y\|^2)$ gives
$$
       H(Y)\le t\,\mathbb E\|Y\|^2+
                   n\ln\left(\sum_{k\in\mathbb Z}e^{-tk^2}\right).
                                                               \tag{2}
$$
The logarithm on the right is $O(e^{-t})$ for $t\ge1$ and
$O(\ln(2+t^{-1/2}))$ for $0<t\le1$ by summation or integration.
Write $[\,\cdot\,]$ for nearest-integer rounding, with any fixed
tie convention. We use $|[z]|\le2|z|$.

Take a uniform sign vector $\varepsilon$ in dimension $m$. Write
$R=\sum_{j\le r}s_j u_jv_j^\top$ in singular vectors. Record the
integers $b_j=[s_jv_j^\top J\varepsilon]$. Each has second moment
at most $4s_j^2$. Using $t=(1+s_j^2)^{-1}$ in (2), these labels
together cost $O(d\Delta)=o(m)$ entropy. Subtract their contribution
before making the next labels, putting
$$
        u=CJ\varepsilon-\sum_{j\le r} b_j u_j .
$$
Then $\|u-C_0J\varepsilon\|^2\le r/4$ by orthonormality. Since
$r=o(m)$, we have
$$
   \mathbb E\|J^\top u\|^2\le6mp\nu+r/2=o(m),\qquad
   \mathbb E\|u\|^2\le6m\nu+r/2 .
$$
Record $[2J^\top u]$ and $[u/\lambda]$. The former costs $o(m)$
entropy by (2) with $t$ tending to infinity sufficiently slowly.
The latter also costs $o(m)$ by (2) with $t=2\ln\lambda$, since
$\nu=o(\lambda)$ and $m\gg d/\lambda$.

For further comparisons put $y(\varepsilon)=H^\top(J\varepsilon+u)$.
We have $\mathbb E\|y\|^2\le16m\nu$ eventually, so at least half
the sign vectors have $\|y\|^2\le32m\nu$. All the labels together
have entropy $o(m)$ by subadditivity. With probability $1-o(1)$
the negative logarithm of the label probability is $o(m)$ by
Markov's inequality. Thus among the vectors satisfying the length
bound some one label class has size at least $2^m\exp(-o(m))$.

For any two members let $w=J(\varepsilon-\varepsilon')$. The first
labels cancel, giving $Cw=u-u'$ and $H^\top x=y-y'$. The remaining
labels guarantee
$$
            \|J^\top Cw\|_\infty\le1/2,\qquad
                            \|Cw\|_\infty\le\lambda .
$$

## Controlling the input relative to its length

Start with $E=128m\nu$, an upper bound on the squared diameter in
the $y$ coordinates. Choose any $y_0$ in the current class, and
subdivide by the label
$$
                   [(y-y_0)/\sqrt{E\lambda/d}] .
$$
Each label has squared norm at most $4d/\lambda$. There are at most
$\exp(O(d\ln(2\lambda)/\lambda))$ labels by applying (2) to the
uniform distribution on them with $t=\ln\lambda$. Keep a largest
subclass. If two members there have squared distance at least $E/2$,
their difference gives
$$
         \|H^\top x\|_\infty\le\sqrt{2\lambda/d}\,\|x\| .
$$
Otherwise halve $E$ and repeat.

We must find such a pair before $E$ falls to $m/2$. The
$O(\ln(2\nu))$ subdivisions up to that point cost $o(m)$ in log
cardinality by the choice of $p$. The retained class still has
$2^m\exp(-o(m))$ or more members, so two differ on at least $m/4$
positions by the binomial tail bound. Their squared distance is
$\|x\|^2\ge\|w\|^2\ge m$. Thus the selected pair also has
$\|x\|^2\ge m/4$.

Use $a^2=s_0/(MW_N)$ from the [physical call](marginals.md) and
take $v=a\sqrt d\,H^\top x/\|x\|$ with zero free register. This
supplies the packet length, and the input and residual peaks are
at most $5\sqrt{2\lambda/W_N}<1$ eventually. Both test peaks are
$O(a\lambda/\sqrt p)=o(1)$ since $\beta\sqrt d\le1$,
$p\gg1/\lambda$ and
[the packet parameters](../hs-flags/clipping.md#how-large-a-subtotal-suffices)
give $a^2=O(\lambda^{-3-2c})$. The ratio bound survives all halvings,
so the [common flag rule](whole.md#from-the-draw-to-all-physical-bits)
works on every copy.

## Examples and a boundary

Take $K=HP$ for a signed column permutation $P$ made of paired
quarter-turns, for example $(u,v)\mapsto(-v,u)$ on each pair.
Then $U^2=-I$ and with $D=I$ the transform is $C=U$, giving
$\nu=2$ at $r=0$. In a single quarter-turn, $w=(2,0)$ gives
$x=(2,2)$ and $Vx=(-2,2)$. The proof selects many coordinates
while also controlling the peak after $H^\top$.

For a single cyclic shift, every signing with $I-DU$ invertible
has negative sign product around the cycle. The eigenangles are
$(2k+1)\pi/d$ for $0\le k<d$, so the singular values are the
absolute cotangents of their half angles. In decreasing order
$s_j$ is bounded below by a positive constant times $d/j$ for
$j\le d/2$. Condition (1) would require $r=o(d)$, but then
$\nu\gtrsim d/(r+1)$ and $\Delta\ge(r/d)\ln2$. Thus (1) fails.
The [signed permutation construction](blocks.md#the-common-word)
already gives the common word in this case.
