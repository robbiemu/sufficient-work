# Arithmetic filters for the 24-edge exception

**Exploratory notes awaiting independent proof review.** The [subfield exclusion](descent.md) and the [root calculation](roots.md) have independent checks. The additional filters below are leads only and were not used in the census or any other result.

Assume the five tests of [the small exception](orbits/zero_local.md#the-small-exception). Put
$s=-1-t,\ ts=2,\ 1-t=-s^2,\ 1-s=-t^2$, with distinct roots, both critical. Write
$$
 S(r)=\sum_x\chi(x(x-1)(x-r)),\qquad
 (A,B,C,D,E)=(S(t),S(s),S(-t),S(t^2),S(s^2)).
$$
The restored entries are $(A+4,B+4,C,D,E)$. Thus the target is $A=B=4\tau,\ C=D=E=0$.

## Proper prime powers are impossible

Let $q=p^f\equiv7\bmod16$. Then $f$ is odd, $p\equiv3\bmod4$, and the quadratic roots already lie in $\mathbb F_p$. For the Legendre curve at $t$, let $T_m$ be the Frobenius trace over $\mathbb F_{p^m}$, so $T_m=\alpha^m+\beta^m,\ \alpha\beta=p$. Since the full 2-torsion is rational, $4\mid T_1$. If $d\mid f$, then $T_d\mid T_f$ by the symmetric factorization of $x^n+y^n$ for odd $n=f/d$. Thus $T_f=\pm4$ forces $T_d=\pm4$ for all such $d$, using $T_1\mid T_d$.

Suppose an odd prime $\ell\mid f$. The binomial theorem gives $T_\ell\equiv T_1^\ell\equiv T_1\bmod\ell$, so $T_\ell=T_1$. Change both eigenvalue signs if necessary so $T_1=4$. Put $w^2=4-p,\ \alpha=2+w,\ \beta=2-w$. Then $U=\alpha^2-1=7-p+4w$ belongs to $4\mathbb Z[w]$, and likewise its conjugate. For $k\ge1$,
$$
 T_{2k+1}-4=\sum_{j=1}^k \binom{k}{j}\operatorname{Tr}(\alpha U^j).
$$
The first trace is $12(5-p)$ of 2-adic valuation three. For $j\ge2$ the summand has valuation at least $v_2(k)-v_2(j)+2j+1$, since the trace of each member of $\mathbb Z[w]$ is even. This is at least $v_2(k)+4$. Hence $v_2(T_{2k+1}-4)=v_2(k)+3$, contradicting $T_\ell=4$. Thus $q=p$. This argument only requires one critical target and the quadratic label.

## One zero test is redundant

For nonzero $t$, group $x\ne0$ by $u=x+t^2/x$, whose fiber has size $1+\chi(u^2-4t^2)$. The linear sum vanishes, so
$$
 D=\sum_u\chi((u^2-4t^2)(u-1-t^2)).
$$
Substitute $u=1+t^2-(1+t)^2 v$. Since $(1-t)/(1+t)=s$ and $\chi(-1)=-1$, this is $-S(s^2)=-E$. Also $S(-s)=-C$ by reflection.

## A simple obstruction modulo three

At $r=-t$ set $v=2t+1$, so $v^2=-7$. Translate the cubic by $x=X+(1-t)/3$, giving
$$
 y^2=X^3+X/3-4v/27.
$$
For $y^2=X^3+aX+b$ the 3-division polynomial is $3X^4+6aX^2+12bX-a^2$, by the tangent doubling formula. With $Y=3X$, multiplying by 27 gives
$$
 Y^4+6Y^2-16vY-3=(Y^2-5)^2+(4Y-2v)^2.
$$
No root exists over this field. Both squares would vanish, forcing $v^2=20=-7$ in characteristic greater than three. The original curve and its quadratic twist therefore have no rational points of order three. Neither $p+1+C$ nor $p+1-C$ is divisible by three. Hence $3\mid C$ exactly when $p\equiv1\bmod3$. In particular **$p\equiv7\bmod48$** is necessary.

## Cubic residue and mod-nine filters

Now $p\equiv1\bmod3$. For the Legendre parameter $r$ put $\Delta_r=(4r(1-r))^2$. For the four roots of its monic translated 3-division quartic, the three partitions into two pairs give the three values $z=(x_i+x_j)^2=(x_k+x_l)^2$. Their cubic is
$$
 (z+4a/3)^3+\Delta_r/27=0,\quad
 a=-(1-r+r^2)/3.
$$
This follows by expanding the monic quartic $X^4+2aX^2+4bX-a^2/3$ as two quadratics with opposite linear coefficients and eliminating the constants. Its discriminant equals the discriminant $-\Delta_r^2/27$ of the cubic, by factoring the differences of the three $z$'s. This is a nonzero square since $-3$ is a square. Frobenius permutes the four roots evenly.

If $3\mid S(r)$, neither the curve nor its twist has rational 3-torsion. There is no rational quartic root, as any such root gives a point on one of the two curves. Frobenius must be a double transposition, fixing all three partitions. Thus $\Delta_r$ is a cube. For $r=t^2$, $\Delta_r=(2t)^4s^6$, as $1-t^2=s^3$, so **$2t$ and $2s=8/(2t)$ must both be cubes**.

If 2 is a cube too, then $s$ is a cube, so $\Delta_t=64s^2$ is a cube. All three partitions are fixed. At the desired $A=4\tau$, one of the two curve orders $p+1\pm4$, namely $p+5$, is divisible by three, and the other is not. A quartic root is fixed. Together with the three fixed partitions this forces all four roots to be rational. The eight nonzero 3-torsion points must all lie on that same curve or twist. Hence $9\mid p+5$, giving **$p\equiv4\bmod9$** when 2 is a cube.

For a sharper check, $3\mid S(r)$ iff at least one of the three $4(1-r+r^2)-3e$, with $e^3=\Delta_r$ and $e\in\mathbb F_p$, is nonsquare. Indeed these values equal $9z$. If the cubic splits and every $z$ is square, all three pair sums with the first quartic root are rational, and their sum equals twice that root. Conversely a rational quartic root together with three fixed partitions makes all four rational. When there is no cube root, the double transposition case is already excluded.

## Powers of two

The five-curve formula (1) in artifacts/h-paley/parity/arithmetic.md at $(c,d)=(t,-t^2)$ and $(t,1/t)$ gives, respectively,
$$
 A+B\equiv3(p+1)\equiv8\tau,\qquad
 2A-D-2C\equiv3(p+1)\pmod{32}.
$$
In each instance $X=Y=U=V=-1,\ T=+1$, and only the fifth $\beta$ is negative. The last three parameters are $(-1/t,-1/s,1/2)$ and $(t^2,-1/t,-t)$. Thus $A-B\equiv D+2C\bmod32$.

There is an elementary extra check on $C$. Choose $u^2=1+t=-s$. Then **$16\mid C$ iff $\chi(1+u)=-1$**. In addition **$16\mid D$** always. Here are details.

For a split cubic $f(x)=\prod_i(x-e_i)$, doubling gives
$$
 x(2P)-e_i=\frac{((x(P)-e_i)^2-(e_i-e_j)(e_i-e_k))^2}{4 f(x(P))}.
$$
A finite point of abscissa $x$ is divisible by two if and only if all $x-e_i$ are squares, allowing zero. For sufficiency choose $r_i^2=x-e_i$, take $X=x+\sum_{i<j} r_i r_j$ and $Y=\prod_{i<j}(r_i+r_j)$, and substitute. Negating the half if needed gives the required sign.

For $r=-t$ only $(1,0)$ can be halved. Its halves have abscissae $1\pm u$, whose product is the square $-t$. Both occur by the construction. One can be halved again exactly if their common character is positive, by choosing the sign with $\pm u$ square. For $r=t^2$ only $(t^2,0)$ can be halved. Its halves have abscissae $t^2\pm2u=-(u\mp1)^2$, both nonsquares. In each case the rational 2-primary subgroup has rank two with exactly one nonidentity 2-torsion point divisible by two. Its order is 8 when there is no point of order eight and divisible by 16 otherwise. Since $p+1\equiv8\bmod16$, the assertions follow.

## Boundary checks

Run `python3 -B prime-notes.py` for fixed examples. At $p=263,\ (t,s)=(123,139)$ both critical targets hold exactly, but the last three restored entries are $8,16,-16$. At $p=5527,\ (1189,4337)$, $C=0$ while $D=-80$ and $2t$ is a noncube. At $p=4663,\ (255,4407)$ all five target congruences modulo 32 hold and $D=0$, but the mod-nine filter excludes it. At $p=34759,\ (9893,24865)$ all five tests hold modulo three, yet the exact restored entries are $24,-216,120,288,-288$. These are necessary filters. They do not settle the remaining prime case.

## Candidate single congruence for the next review

One way to use these filters is to study
$$
          A^2+B^2+C^2+D^2\equiv32\pmod p.
$$
This is necessary. For the proposed converse, each term is divisible by 16 and the Hasse bound gives a total between 0 and $16p$. Hence for the eligible primes $p>7$ the total must be exactly 32. Since $A,B$ are both four modulo eight this forces $|A|=|B|=4$ and $C=D=0$. To force the desired signs it would suffice to verify the proposed relation $A+B\equiv8\tau\bmod32$ independently. Then use $E=-D$. For $n=(p-1)/2$ odd, each ordinary sum at $r$ can be replaced modulo $p$ by $\sum_{j=0}^n\binom nj^2r^j$, by extracting the coefficient of $X^{p-1}$ after Euler's criterion. This approach retains the characteristic instead of discarding high bits.

On the 20776 rows of the [large prime search](roots.md), none met the square-sum congruence. All met the proposed relation on $A+B$, the corresponding difference relation and the test on $C\bmod3$. These additional observations can be replayed by piping `roots 10000000` to the following command.

~~~sh
python3 -Bc '
import sys
n = 0
for line in sys.stdin:
    p,t,u,a,b,c,g,d,e = map(int, line.split())
    x,y = a-4,b-4
    tau = 1 if p%32 == 23 else -1
    assert (x+y-8*tau)%32 == (x-y-d-2*c)%32 == 0
    assert (c%3 == 0) == (p%3 == 1)
    assert (x*x+y*y+c*c+d*d-32)%p
    n += 1
assert n == 20776
'
~~~

The next proof check is the sign relation. Even if it holds, excluding the single congruence over unbounded primes remains open.
