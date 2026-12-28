# A one-state four-bit encoder with the full budget curve

In the [finite-rate model](finite-shifts.md) take $N=1$. The decoder uses **no random state**. Its quantized values are half-integers from $-7.5$ to $7.5$ and $d$ times half-integers from $-127.5$ to $127.5$. The encoder still uses private randomness to implement the constant-variance law and sends every label. It chooses a common step from a 16-bit field and transmits one sign per output row. The rate is
$$
                       16+m+64(4m+512)\ \text{bits}.
$$
This serves two supplied batches of 32 columns with one weight realization. It does not prescribe how to serve later unseen columns. As before, orthogonal output inversion is part of decoding, and the encoder can bias both mean factors through its common linear maps.

Only one design feature changes from the one-state cosine-transform experiment. Use a fixed **flat** output basis at the native height $m$. For this comparison shape determines the basis once and for all. There is no instance-dependent choice between the earlier cosine decoder and this one. The earlier failures remain failures at their fixed steps. [Plan](../plans/native.md)

## Public matrices

For $m=128$ take the ordinary Sylvester sign matrix. For $896$ take the tensor product of Sylvester order 32 with a Paley sign matrix of order 28. For $4864$ take Sylvester order 64 with a Paley sign matrix of order 76. To fix the latter convention, for $q=13,37$ define the $(q+1)$-by-$(q+1)$ symmetric matrix $C$ indexed by $\infty,0,\ldots,q-1$. Use zeros on the diagonal and ones elsewhere in the first row and column. In the remaining off-diagonal positions take $1$ for a nonzero square difference modulo $q$ and $-1$ otherwise. Use
$$
             \begin{bmatrix} C+I & C-I\\ C-I & -C-I \end{bmatrix}.
$$
The [small integer check](../calibration/native.py) generates the matrices and verifies every dot product equals the order on the diagonal and zero elsewhere. The Sylvester recursion replaces $S$ with $[S,S\,;\,S,-S]$ in block notation, giving the same property by induction. Taking tensor products preserves it by multiplication of dots. Scale the resulting matrix by $1/\sqrt m$. Every squared entry is $1/m$. This argument works with **any** pre-agreed real flat orthogonal matrix of the right shape.

## Header and criterion

Write $C_i=AB_i$, $F=\max_i\|C_i\|_F$, $f=\min_i\|C_i\|_F$ and $c$ for the largest column norm. As in [the sign argument](rotation.md#proof-of-22-and-23), use width 64, an inner signed Hadamard and an output sign vector followed by the public matrix. Put
$$
 p=m/4,\qquad q=8d^2,\qquad \sigma^2=2md^2,\qquad v=2429/8000 .
$$
The basic sign test uses $u_0=\min(1,(347/250)\lceil\log_2(256m)\rceil/m)$. The tighter test uses $u=\min(u_0,x^2/m)$ from the table.

| $m$ | $x$ | $c_0=x-3/x$ used below | Upper probability of outer failure |
| ---: | ---: | ---: | ---: |
| 128 | 4.34 | $4.34-3/4.34$ | 0.864 |
| 896 | 4.73 | $4.73-3/4.73$ | 0.873 |
| 4864 | 5.05 | $5.05-3/5.05$ | 0.883 |

For either test put $P=pu$ using the corresponding choice of $u$. On these three heights $P\le49$. Choose the least header step $d$ such that
$$
       \sigma\ge \frac{P}{8(49+P)}F,\qquad
       \sigma\ge \frac{\sqrt{8v}}{254}c .                          \tag{28}
$$
Abstain on exhaustion. For a simultaneous quarter-error guarantee check $f>0$ and $64\sigma\le f$. The three norms have an operational meaning. Two similar-sized batches at a common output scale can satisfy the comparison. For the tighter test at all three heights, $P/[8(49+P)]<0.0145$, $\sqrt{8v}/254<0.0062$. Thus if the requested step is within header range and $F/f\le 1.07$, the ceiling factor $257/256$ still gives $64\sigma/f<1$. Outside that simple sufficient condition use the actual test. For substantially unbalanced batches the irreducible $64\sigma^2$ alone can exceed the smaller target. For instance take both batches with only one nonzero column in the same direction, of lengths $1$ and $1/100$. Even the first threshold in (28) then precludes the second quarter target.

**Every budget.** For any header satisfying (28), use (27) and the [all-budget construction](finite-shifts.md#exact-product-frontier-at-fixed-header) with this $\sigma$. Thus the exact lower envelope is the weighted singular values of the two products after shrinkage at $\sigma$, including the additive $64\sigma^2$. The scalar lower bound in (24) uses variance $1/4$ at $N=1$, which is forced as a universal constant by adjacent midpoints. It is attained by the private trits there. The centered weight and input coordinates are restricted to $[-7,7]$ and $[-127d,127d]$. The effective noise moments, price lower bound, continuous sweep and endpoint conclusions carry over verbatim because they require only orthogonality of the output transform. The needed new step is the sign bound.

## Why the tighter sign test is valid

After inner balancing every nonzero output-frame weight column has the same squared norm $p\sum_j z_j/64$, where $z_j=(\tau_j/\sigma-1)_+$. For a fixed row and column, normalize by that column length and multiply by $\sqrt m$. The result is a Rademacher sum $S=\sum b_i\epsilon_i$ with $\sum b_i^2=1$. At the basic choice $u_0$ the exponential moment argument from the sign proof costs at most $1/2$ after the union over $64m$ entries. The improvement uses a classical comparison for functions with convex second derivative, discussed by [Pinelis, section 1](https://arxiv.org/pdf/1007.2137#page=2). Here is a proof for the only function needed.

Let $\phi(z)=(z-c_0)_+^3$. For fixed $a$ the function
$$
       h(t)=(\phi(a+\sqrt t)+\phi(a-\sqrt t))/2,\qquad t\ge0,
$$
is convex. Its derivative on $t>0$ is one half the average of $\phi''$ over the interval $[a-\sqrt t,a+\sqrt t]$. This average is nondecreasing since $\phi''$ is convex and paired symmetrically around $a$. The right limit exists at zero. Replace a single sign term by $b_i G$ for a standard independent Gaussian $G$. Conditioning on the other terms and then on $G^2$ gives an expectation at least $h(b_i^2)$ by Jensen. Replacing all signs this way gives $\mathbb E\phi(S)\le\mathbb E\phi(G)$.

For $0<c_0<x$, symmetry and the positive-part bound give
$$
 \Pr(|S|\ge x)\le \frac{2}{(x-c_0)^3}
 \int_0^\infty\frac{y^3 e^{-(y+c_0)^2/2}}{\sqrt{2\pi}}\,dy
 \le \frac{12 e^{-c_0^2/2}}{\sqrt{2\pi} c_0^4(x-c_0)^3}.
$$
The last step drops $e^{-y^2/2}$ and integrates by parts. For the rational table use $5/2<\sqrt{2\pi}$ and the degree-64 Taylor **lower** sum for $\exp(c_0^2/2)$. Multiply the upper probability by $64m$. The lookup uses hundredths between 3 and 6. For $c_0=x-3/x$, the Taylor sum, $c_0$ and $c_0^4(x-c_0)^3=27x(1-3/x^2)^4$ increase, so binary search is valid. The rounded bounds in the table are below $9/10$. At least one sign pattern therefore works. Fixed frame and input signs can be followed by deterministic enumeration or fresh output sign trials with a check and at most ten attempts in expectation. Capping the draws does not give a worst-case guarantee. The same inner sign argument as before applies to the inputs. Substituting these constants in (26) gives (28).

## Work

The sender still obtains both products, scans the norms, checks the header, obtains a common frame at the chosen price and validates the rotated centers. Price optimization and verification are separate operations. For $m=r h$ with Sylvester order $r$ and small order $h\le76$, one length-$m$ fast transform takes $m\log_2 r$ additions or subtractions and at most $m(h-1)$ more from direct small-matrix applications, plus normalization. Storing the small public sign matrix literally uses $h^2$ bits once. Its construction and verification can be done in $O(h^3)$ small-integer operations. Charge 64 such transforms per outer sign trial and 64 inverse transforms at decoding, plus sign multiplications. Factor decoding and the $64^2m$ product multiply-adds remain. The 16-bit header and $m$ signs are charged even if all signs happen to be positive. The one-state setting saves transmitted bits and needs no public random tape. It still requires private random choices with real probabilities. The guarantee concerns expected squared error, without a claim of latency savings, exact floating-point deployment or downstream language-model quality.

[Exact matrix and norm checks](../calibration/native.py) · [Transcript](../calibration/native.txt).
