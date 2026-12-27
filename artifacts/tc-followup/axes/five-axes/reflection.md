# Five coordinates suffice for a four-dimensional image

Let $J:\mathbb R^4\to\mathbb R^m$ be a linear Euclidean isometry. For $m\ge5$ there is a linear Euclidean isometry $Q:\mathbb R^4\to\mathbb R^5$ such that
$$
                        \|Qz\|_1\le\|Jz\|_1
                    \qquad\text{for every }z\in\mathbb R^4.          \tag{1}
$$
The same $Q$ works for any number of product columns, without knowing them. The [simplex obstruction](../compression.md#a-four-dimensional-obstruction) shows that five is the smallest universal width. The [shared rounding consequence](README.md) uses the fifth axis in the decoder while retaining just four inner slots for the rank factorization. [Plan](../../plans/five-axes.md)

## Six rows at a time

Choose any six remaining rows. Among their dependencies choose a two-dimensional subspace. Take its orthonormal basis as the columns of a six-by-two matrix $V$. Write its rows as vectors $v_i$ in the plane. We claim that there is a unit vector $u$ in this dependency space with
$$
                        \|u\|_1-2\|u\|_\infty\le1.                  \tag{2}
$$
Once this is proved, choose a largest absolute entry, take its sign positive, and denote it by $a=u_j$. Reflect in the normal $u+e_j$ on these six coordinates. Since every image point $w$ is perpendicular to the dependency, this sends
$$
                   w\longmapsto w-\frac{w_j}{1+a}(u+e_j).
$$
It zeros coordinate $j$ and increases the sum elsewhere by at most $|w_j|(\|u\|_1-a)/(1+a)\le|w_j|$. Deleting that coordinate preserves all inner products and never increases the norm. Repeating gives (1). This is the [earlier reflection](../compression.md#eliminate-one-coordinate-by-a-reflection) with a different choice of dependency.

If some $v_i$ vanishes or two are parallel, take a unit direction in the plane perpendicular to a nonzero row so that at least two coordinates vanish. Its image $u$ under $V$ is a unit vector with at most four nonzeros. Then $\|u\|_1\le2$ and $\|u\|_\infty\ge1/2$.

Otherwise sign and order the six rows so their directions have strictly increasing angles in a half-open semicircle. These changes can be undone because the norms in (2) are unchanged. Set $d_{ij}=|\det(v_i,v_j)|$. The direction perpendicular to row $i$ gives coordinate magnitudes $d_{ij}/\|v_i\|_2$. It thus suffices that for some $i$, with indices modulo six,
$$
                   \sum_j d_{ij}-2d_{i,i+3}\le\|v_i\|_2 .           \tag{3}
$$
The opposite index $i+3$ need not maximize the magnitude. Using a maximum only improves (2).

## Why one of the six choices works

Since $\sum_i\|v_i\|_2^2=2$, one of the two alternating triples has squared lengths summing to at most one. Start the cyclic order there, reversing any representative carried through the cut of the semicircle. Denote this triple by $0,2,4$ and put
$$
           \alpha_0=d_{24},\qquad \alpha_2=d_{04},\qquad
           \alpha_4=d_{02},\qquad W=v_1-v_3+v_5 .
$$
The odd-index terms in the left side of (3) for $i=0,2,4$ are respectively
$\det(v_0,W),-\det(v_2,W),\det(v_4,W)$. Their weighted sum vanishes because
$$
                     \alpha_0 v_0-\alpha_2 v_2+\alpha_4 v_4=0 .
$$
Every weight is positive. If all three choices failed, the remaining terms would give
$$
  2(\alpha_0\alpha_2+\alpha_2\alpha_4+\alpha_4\alpha_0)
     >\sum_{i=0,2,4}\alpha_i\|v_i\|_2 .                             \tag{4}
$$

Let $A,B,C$ be the three successive gaps between lines of the chosen triple, around the circle of length $\pi$. Write $a,b,c$ for their sines, matched with the opposite row. For example $\alpha_0=\|v_2\|_2\|v_4\|_2 a$. Divide (4) by the product of the three lengths. Its right side becomes $a+b+c$. Its left side becomes
$$
             2\big(\|v_0\|_2 bc+\|v_2\|_2 ca+\|v_4\|_2 ab\big)
               \le 2\sqrt{a^2 b^2+b^2 c^2+c^2 a^2}.
$$
The next inequality gives a contradiction. Hence (3) holds and the construction is complete.

## The triangle inequality needed above

For positive angles summing to $\pi$ and their sines $a,b,c$,
$$
                 4(a^2b^2+b^2c^2+c^2a^2)\le(a+b+c)^2.             \tag{5}
$$
Use $a,b,c$ as sides of the triangle with these angles. Its circumradius is $1/2$. Write $s$ for the semiperimeter and $\rho$ for the inradius. Its area is $\rho s=abc/2$. In this normalization the upper [Gerretsen inequality](https://cms.math.ca/wp-content/uploads/crux-pdfs/CRUXv42n1.pdf#page=33) is
$$
                        s^2\le 1+2\rho+3\rho^2 .                   \tag{6}
$$
For a direct check put $x=s-a,y=s-b,z=s-c$, $p=xy+yz+zx$, $q=xyz$. Then $x+y+z=s$, $abc=sp-q$, $q=\rho^2s$ by Heron's formula, and $abc=2\rho s$. Thus $p=2\rho+\rho^2$. Also $abc=(x+y)(y+z)(z+x)\ge8q$ gives $\rho\le1/4$. Multiplying the right side of (6) minus the left by $4sq$ gives
$$
 s^2p^2+2spq+9q^2-4s^3q
 =(x-y)^2(y-z)^2(z-x)^2+4(p^3-4spq+9q^2)\ge0 .
$$
The last bracket equals $\sum_{\rm cyc} u(u-v)(u-w)$ for $u,v,w=xy,yz,zx$. In decreasing order the first two terms sum to $(u-v)^2(u+v-w)$ and the third is nonnegative.

Now $\sum a^2=2(s^2-p)$. The expanded area identity gives
$$
            4\sum a^2 b^2=(\sum a^2)^2+16\rho^2s^2 .
$$
Consequently (5) is equivalent to $(s^2-p)^2/s^2\le1-4\rho^2$. The function $(t-p)^2/t$ increases for $t\ge p$, and $s^2\ge p$. Substitute (6) and use
$$
 (1-4\rho^2)(1+2\rho+3\rho^2)-(1+2\rho^2)^2
           =\rho(1-4\rho)(2+3\rho+4\rho^2)\ge0 .
$$

## Equality and a limit of the construction

For the six rows $(\cos(i\pi/6),\sin(i\pi/6))/\sqrt3$, $0\le i<6$, the columns are orthonormal and every perpendicular choice gives equality in (2). The magnitudes before division by $\sqrt3$ are $0,1/2,\sqrt3/2,1,\sqrt3/2,1/2$ in cyclic order. There is no uniform strict margin in this test.

In seven coordinates there is a two-dimensional dependency space where **no** vector passes (2). Use rows $(\cos(i\pi/7),\sin(i\pi/7))\sqrt{2/7}$ for $0\le i<7$. The columns are again orthonormal by summing roots of unity. At every perpendicular direction (2)'s left side is
$$
            2\sqrt{2/7}\big(\sin(\pi/7)+\sin(2\pi/7)\big)>1 ,
$$
using $\sin(\pi/7)>\sin(\pi/8)>1/3$ and $\sin(2\pi/7)>\sin(\pi/4)>2/3$. Between successive perpendicular directions each coordinate has fixed sign. The 1-norm is linear on this sector, so its difference from twice the infinity norm is superadditive there. Every unit direction in the sector is a nonnegative combination of its unit boundary directions with coefficient sum at least one. Hence the strict bound persists. This only obstructs the sufficient test (2) on the corresponding five-dimensional image. It leaves other reductions in rank five open.
