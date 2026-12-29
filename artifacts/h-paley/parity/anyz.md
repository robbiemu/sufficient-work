# A shorter geometric contraction allowing any moving position

This replaces the contraction in [transitive.md](transitive.md). The moving mark $z$ may now be anywhere in the transitive order. The exact-star argument there still applies. The meridians to the left and right of an internal mark can all use arcs from $z$ on the same side of the real axis, disjoint except at $z$. Inside a disk about each arc, moving either endpoint gives the same full twist by winding in the two-strand pure braid group.

Use the **signed** direction $v_i$ equal to the sum of the intervals from $i$ to $z$ if $i<z$ and the negative sum from $z$ to $i$ if $i>z$. This does not change the transvections. The pairing matrix restricted to common indices does not change on adding marks. Its off-diagonal entries have absolute value one. Telescoping gives
$$
             (V^* C V)_{ij}=d_z+[i=j]d_i,\qquad
             d_i=(-1)^{1+\#\{\text{marks after }i\text{ in }S\}} .
$$
Thus the sum of the four restrictions of $V^* C V$ still has the all-ones and diagonal form with all coefficients divisible by four. The reference cancellation and coefficient argument of [transitive.md](transitive.md) go through unchanged.

Write $P=\{p,r\}$ for the omitted pair, $X=\{z,j\}$ and $Y=\{a,b\}$. For two disjoint pairs put $c(X,Y)=1$ if they cross in the cyclic order, zero otherwise. The leading bit is $[k=6]+c(X,Y)$. Use words with that bit zero.

For a sign-kernel generator $I+4Z$, set $u=v_a+v_b$ and $v=v_j$. Its contribution to the parity change is
$$
 \sum_{S\supseteq[k]\setminus P}\frac12\operatorname{tr}((u\vee v)Z_SC_S)
   =\sum_{S\supseteq[k]\setminus P} \langle v,[Z_S,A_S]u\rangle\bmod2 ,
 \qquad A_S=(C_S-I)/2 .
$$
The first equality uses exactly the replacement by $M_0$ in [transitive.md](transitive.md). For the second, $Z^\dagger=-Z\bmod4$, $C^\dagger=-C$, so the trace is $v^*(ZC-CZ)u$ modulo four.

Use the binary endpoint coordinates of [sixlaw.md](sixlaw.md#discarding-fourth-and-higher-commutators). Now $v$ and $u$ are the two indicator vectors of $X,Y$. Each summand equals
$$
                      (Z v)^t M_S u + v^t M_S (Z u)
$$
where $M_S$ has off-diagonal $[i<j]$ and diagonal $1+\#\{\text{later marks}\}$. For a square $Z$ is the outer square of the pair vector, for a triangle it is adjacency on that triangle, and for missing endpoints it is zero. The sum vanishes if neither $p,r$ belongs to its support by affinity in the two inclusion bits. When just $p$ is in the support, the two surviving summands differ only in the diagonal, so a contribution requires a triangle $pij$ with $i\in X,j\in Y$. Its coefficient is $[r\text{ between }i,j]$. Interchange $p,r$ for the reverse case. When both belong, a triangle $pri$ with $i\in X$ sends $v$ to $e_p+e_r$ and $u$ to zero, giving $c(P,Y)$, and symmetrically for $i\in Y$. Thus all squares have zero response. The linear test is
$$
 c(P,Y)\sum_{i\in X}t_{pri}+c(P,X)\sum_{j\in Y}t_{prj}
 +\sum_{i\in X,j\in Y}
   \big([r\text{ between }i,j]t_{pij}+[p\text{ between }i,j]t_{rij}\big).
$$
On seven marks, at each of the seven possible positions of $z$ the zero-leading-bit words give rank 16, annihilating the separable profiles. This finite calculation in `anyz_check.py` also verifies the annihilation of each outer-pair indicator on six marks with **either** crossing status. Thus the displayed test indeed applies to the actual triple parities, since it ignores the reference constant and square changes. For larger sizes restrict to each seven-set containing $z$. For any two possible middle marks between two given ends, those four marks and $1,k,z$ fit in a seven-set. Using $Z_j=t_{1jk}$ proves the same kernel statement as [transitive.md](transitive.md).
