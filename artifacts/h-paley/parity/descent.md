# Descending the five tests

Let q=p^e be 7 modulo 16. Then e is odd, p is 7 modulo 16 (raise p^e to an odd inverse exponent modulo the exponent 4 of the unit group), and both roots t,u, if present, are in the prime field since their degrees divide e and are at most two. Quadratic signs on the prime field are unchanged.

Write S_n(x) for the ordinary cubic sum over the degree n extension of the prime field at a prime-field label x distinct from 0 and 1. Then
$$
 S_n(x)=(-1)^{n+1} V_n(s,p),\qquad s=S_1(x),\quad
 V_0=2,\quad V_1=s,\quad V_{j+2}=sV_{j+1}-pV_j.
$$
Here is a direct verification. Give a monic polynomial f over the prime field weight
$$
 w(f)=\chi_p((-1)^{\deg f} f(0)f(1)f(x)).
$$
For an irreducible P of degree d with root z, this is the character of z(z-1)(z-x) in the degree d extension by the norm identity. Hence the formal generating series L(T) summing w(f)T^{deg f} over monic polynomials has
$$
 T L'(T)/L(T)=\sum_{n\ge1} S_n(x) T^n.
$$
Indeed unique factorization gives one term d w(P)^{n/d} for each P whose degree d divides n, accounting for all d roots in that extension. For degree at least three, the three evaluations are uniform and independent, so these coefficients of L vanish. The degree-one coefficient is s. At degree two let r=f(0), h=f(1), so f(x)=(1-x)r+xh+x(x-1). For each h, summing the weight over r gives
$$
 \chi_p(h(1-x))(p[h=1-x]-1).
$$
This follows from summing the character of r(r+b), using that 1+b/r ranges over the field except 1 for r nonzero when b is nonzero. Summing over h gives p. Thus L(T)=1+sT+pT^2 and the identity follows by formal division.

In particular S_e=0 implies s=0 by reduction modulo p and |s| at most p-3. This alone descends tests B and C. Their disjointness for primes below ten million rules out every extension of those primes.

In fact the whole test descends. On a critical label passing A we have S_e=4 or -4. For odd d dividing e, S_e=V_{e/d}(S_d,p^d), since V_j is the sum of the jth powers of the two roots of X^2-sX+p. Thus S_d divides S_e. Moreover S_d is 4 modulo 8 by the restored moment formula, so S_d is 4 or -4. When an odd prime l divides e/d, Frobenius orbits give S_{ld} congruent to S_d modulo l. The signs cannot change since no odd prime divides 8. Consequently S_d=s for every divisor d. The recurrence gives
$$
 V_{2m+1}(s,p)/s\equiv(2m+1)(-p)^m\pmod{s^2}
$$
by induction, using V_{2m} congruent to twice (-p)^m modulo s^2. Applying this to any d=2m+1 dividing e gives 1 congruent to d(-p)^m modulo 16. First d is 1 modulo 8, then m is even and d is 1 modulo 16. In particular p^e=p modulo 32, so the critical target is unchanged. Existence in any finite field is therefore equivalent to existence in some prime field. This argument leaves unbounded primes open.

Check: in the cubic extension with p=71 represented by X^3+X+1, direct restored sums at 31,39,-31,-39,31^2,39^2 are -784,832,1192,-1192,0,0. This agrees with S_3=s^3-3ps.

## Proper extensions cannot pass even test A

In fact over any $q\equiv7\bmod8$, if a critical label has restored triple moment 0 or 8, it lies in no proper subfield. Suppose it lies in a maximal proper subfield of size $r$. Write $q=r^\ell$ for an odd prime $\ell$. Then $r\equiv7\bmod8$. The norm and polynomial argument above works for base field size $r$, and the signs on that subfield are preserved. Thus $S_\ell=\pm4$, $s=S_1\equiv4\bmod8$ and $s\mid S_\ell$. The prime-step orbit congruence gives $S_\ell=s=\pm4$. As above $1\equiv\ell(-r)^{(\ell-1)/2}\bmod16$, hence $\ell\equiv1\bmod8$, then $\ell\equiv1\bmod16$ since $(-r)^2\equiv1\bmod16$.

The roots $\alpha,\beta$ of $X^2-sX+r$ form a Lucas pair. The sum and product are nonzero coprime integers, and $\alpha/\beta$ cannot be a root of unity since its sum with its inverse is the nonintegral rational $16/r-2$. Write $U_n=(\alpha^n-\beta^n)/(\alpha-\beta)$. By [Bilu, Hanrot and Voutier, Theorem 1.4](https://doi.org/10.1515/crll.2001.080), $U_{2\ell}$ has a primitive prime divisor since $2\ell\ge34$. But
$$
 U_{2\ell}=U_\ell V_\ell(s,r)=U_\ell s=U_\ell U_2,
$$
so every prime divisor already occurred earlier. This contradiction proves the claim.

For the [quadratic test](roots.md), both roots lie in the prime field. Consequently the [24-edge exception](orbits/zero_local.md#the-small-exception) under the two local rules is impossible over every nonprime field. This does not exclude larger families. At 263 the two critical labels 123 and 139 give zero restored moments, but both give 3096 over its cubic extension. The [direct extension check](descent.py) runs with `python3 -B descent.py` here.
