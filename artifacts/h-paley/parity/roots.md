# Five moment conditions at a quadratic pair

This tests the proposed [24-edge exception](orbits/zero_local.md#the-small-exception) in the single-zero case of [the local Klein rules](orbits/klein.md#statement). Fix $q\equiv7\bmod16$. Let $t,u$ be distinct critical roots of $X^2+X+2$, so
$$
 t+u=-1,\qquad tu=2,\qquad t-1=u^2,\qquad u-1=t^2.
$$
Here critical means $\chi(t)=-1,\chi(t-1)=1$. Both roots have the same character since 2 is a square. Let $F(x)$ be the restored triple product sum on $0,1,x$. The question is whether the following three tests can all hold.
$$
\begin{array}{ll}
 A & F(t)=F(u)=8[q\equiv23\bmod32],\\
 B & F(-t)=0,\\
 C & F(t^2)=F(u^2)=0.
\end{array}
$$
The proof of the reduction is separate from the computations here. These tests concern one precise configuration with the two stated local rules.

## Two redundant coordinates

For the ordinary sum $S(x)=\sum_z\chi(z(z-1)(z-x))$ one has $F(x)=S(x)+4[x\ {\rm critical}]$ by the [diagonal calculation](arithmetic.md). Since $-u=1+t$ and $-t,-u$ are squares, the change $z\mapsto1-z$ gives $F(-u)=-F(-t)$. Thus B is symmetric.

Test C needs just one computation as well. For any $a\notin\{0,1,-1\}$ put $\lambda=(1+a)^2/(4a)$. Then
$$
\begin{aligned}
 S(a^2)
 &=\sum_{z\ne0}\chi(z+a^2/z-1-a^2)\\
 &=\sum_v \chi((v^2-4a^2)(v-1-a^2))\\
 &=\chi(a)S(\lambda).
\end{aligned}
$$
The substitution $v=z+a^2/z$ has $1+\chi(v^2-4a^2)$ preimages, all nonzero. The constant part contributes zero. In the last line put $v=4az-2a$. For $a'=(1-a)/(1+a)$ we have $(a')^2=1-1/\lambda$. Since $S(1-x)=-S(x)$ and $S(1/x)=\chi(x)S(x)$, this gives $S((a')^2)=-S(a^2)$. In the quadratic pair $u=(1-t)/(1+t)$, so
$$
                            F(u^2)=-F(t^2).
$$
Both squares are noncritical. No extension-field enumeration or elliptic point count is needed for either identity.

## Exact prime check

At all primes $p<10000000$ in the necessary residue class there are **20776** eligible unordered pairs. The prime 7 itself has a repeated root and is excluded. Only two pairs pass A, 44 pass B and 119 pass C. No pair passes even two of the tests.

| $p$ | $t,u$ | $F(t),F(u)$ | $F(-t)$ | $F(t^2),F(u^2)$ |
|---:|---|---|---:|---|
| 71 | 31,39 | 8,−8 | −8 | 0,0 |
| 263 | 123,139 | 0,0 | 8 | 16,−16 |
| 599 | 129,469 | 8,40 | −32 | −32,32 |
| 108343 | 14111,94231 | 8,8 | 192 | −256,256 |
| 6124231 | 2732501,3391729 | −3584,−1792 | −3072 | 1280,−1280 |

At 6124231 all five tests pass **modulo 256**. None holds exactly. This example rules out the strategy of finding a universal obstruction using only the five required congruences through this precision, critical signs and the quadratic relation. The exact problem over arbitrarily large primes remains open.

## Replay

[The enumerator](roots.cpp) sieves primes and tries the square root $(-7)^{(p+1)/4}$ of the discriminant, verifying it before use. It constructs a square mask by first differences and counts positive triples by shifted intersections, so $F(x)=8I(x)+7-p$. Each line gives $p,t,u$ followed by the values at $t,u,-t,-u,t^2,u^2$. The [reader](roots.py) sieves independently, checks the two identities at every pair and compares sample rows to physical square masks with one byte per field element. It includes both fields passing A and the example modulo 256.

~~~sh
work=$(mktemp -d)
c++ -std=c++17 -O3 -Wall -Wextra -pedantic roots.cpp -o "$work/roots"
"$work/roots" 10000000 | python3 -B roots.py 10000000
~~~

The [combined replay](replay.py) tests below 250000 by default, adding the ten-million range with `--survey`. Both runs have [output digests](digests.txt).
