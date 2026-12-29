# Five transitive rows

This is an elementary proof of [the first fifth-order law](five.md#two-laws).

Take five distinct finite marks $(a_1,a_2,a_3,a_4,a_5)=(a,b,c,d,e)$ in that order, with all later-minus-earlier differences nonzero squares, over $\mathbb F_q$ for any $q\equiv3\bmod4$. Use the common positive counts, including the border, of the [four-row chord proof](chords.md). Abbreviate $N(a_i,a_j,a_k)$ by $ijk$ in parity formulas. Then
$$
 N(12345)+125+235+345
 =(124+125+134+135)(135+145+235+245)\pmod2.
$$

By the four-row law $N(ijkl)=jkl+ijl+(q+1)/4$ modulo two for increasing indices. Thus the left side is the parity of the cell $-+-++$, by expanding
$$
 M=N(12345)-N(1245)-N(2345)+N(245).
$$
No marked column, including infinity, belongs to this cell.

## The elliptic group and the triple signs

Use $G=E(\mathbb F_q)$ with $E\colon y^2=f(x)=(x-a)(x-b)(x-c)$ and the profile of the chord proof, in order $a,b,c$. At a branch root $l$ replace its vanishing component by $\chi(f'(l))$. As there, the profile is a homomorphism onto the four signs of product $+1$ with kernel $H=2G$. The points $O,\tau=(c,0)$ have trivial profile, and $(a,0),(b,0)$ both have profile $(+,-,-)$. Put
$$
 D=\{Q:\text{profile }(-,+,-)\},\qquad K=H\cup D .
$$
Thus $H[2]=K[2]=\{O,\tau\}$ and $2K=H$ by counting. It follows that $2D=H\setminus 2H$. In particular $D$ is the union of two cosets of $2H$ interchanged by inversion. Choose one, $D_0$, to represent $D/\pm$.

Here is a useful formula for any transitive triple $i<j<k$. Let $u_i,u_j$ be the unique square roots of $a_k-a_i,a_k-a_j$ which are themselves squares, using $\chi(-1)=-1$. Then
$$
 \lambda_{ij}(a_k)=\chi(u_i+u_j)=(-1)^{ijk}.
$$
Indeed on that triple curve $|G|=8N(ijk)$ by the three-row expansion. The single and pair row sums vanish, and the three diagonal terms of the triple product sum to $-1$, canceling the border. Hence $|2H|=N(ijk)$, which is even exactly when $\tau\in2H$ for $\tau=(a_k,0)$, the unique involution in $H$. A rational half $P$ of $\tau$ has $x_P=a_k+u_i u_j$ by the half formula. We have $\tau\in2H$ exactly when $P\in H+G[2]$, or equivalently when its first sign is positive. This sign is $\chi(u_i(u_i+u_j))$, proving the formula. In general changing the signs of the two roots gives
$$
 \chi(\sigma_i u_i+\sigma_j u_j)=\sigma_i\lambda_{ij}(a_k),
$$
since $u_i^2-u_j^2=a_j-a_i$ is square.

## Edges in a profile coset

For $s\in H$ and $Q\in D$ put $(-1)^{p_s(Q)}=\chi(x_s-x_Q)$, with $p_O=0$. Also $p_\tau=0$. We claim that an even function $\phi:D\to\mathbb F_2$ exists with
$$
 p_s(Q)=\phi(Q+s)+\phi(Q-s).                                           \tag{1}
$$

Join every two vertices in the same coset of $2H$ inside $D$. Write them as $Q-s,Q+s$ with $Q\in D$ and $s\in H$, and weight this edge by $p_s(Q)$. This is independent of orientation and of the choice of $s$. The other possible choice adds $\tau$ to both $s,Q$. Translation by a branch point $(l,0)$ sends
$$
 (x,y)\longmapsto\left(l+\frac{f'(l)}{x-l},\frac{-f'(l)y}{(x-l)^2}\right).
$$
At $l=c$ we have $\chi(f'(c))=1$ and $\chi((x_s-c)(x_Q-c))=-1$ off the diagonal case, so the sign is unchanged.

Every triangle has zero total weight. For three distinct vertices in one coset choose halves $U,V,W$ over an extension field with $V-U,W-U\in H$. Such choices exist by taking one half and adding rational halves of the differences. Their pairwise sums belong to $D$, their differences to $H$, and the three $x$-coordinates are distinct since no two points are equal or opposite. Their doubles lie in $D$, so their $y$-coordinates are nonzero. The first edge sign is the character of the rational element
$$
 x_{V-U}-x_{V+U}=\frac{4y_U y_V}{(x_U-x_V)^2}
$$
by the chord slopes. The product of the three arguments is the square of
$$
 \frac{8y_U y_V y_W}{(x_U-x_V)(x_V-x_W)(x_W-x_U)} .
$$
Frobenius translates the three halves by the same element of $G[2]$ because their differences are rational. By the translation formula the numerator and denominator acquire the same factor, so this square root is rational. The triangle sign is therefore positive.

On $D_0$ take $\phi$ to be the edge weight from a fixed vertex, with value zero there. The triangle identity proves (1) on this component. Set $\phi(-Q)=\phi(Q)$ for the other component, which works because inversion preserves the edge weights.

## The two extra marks

Lift $d,e$ to $s,t\in H$ respectively, using their trivial profiles. The candidate columns for the first three signs are exactly $x_Q$ for $Q\in D_0$. Since $\chi(-1)=-1$, the two positive tests have indicators $p_s,p_t$. Thus
$$
 M=\sum_{Q\in D_0}p_s(Q)p_t(Q)\pmod2 .
$$
Expand (1). If $s\equiv t\bmod 2H$, the four sums cancel in pairs. Indeed the sums for $(\epsilon,\eta)$ and $(-\epsilon,-\eta)$ are equal by shifting the variable to exchange the arguments $Q+\epsilon s,Q+\eta t$, since $\epsilon s+\eta t\in2H$.

Otherwise $C=D_0+s=D_0-s$ and $D_0\pm t=-C$. Using evenness of $\phi$, each of the four sums becomes
$$
 \sum_{R\in C}\phi(R)\phi(k-R)
   =\sum_{R\in C,\ 2R=k}\phi(R),\qquad k=\epsilon s-\eta t .
$$
This pairs the terms under the involution $R\mapsto k-R$. Combining opposite $k$ by inversion gives
$$
 M=\sum_{U\in D,\ 2U=s+t}\phi(U)+\sum_{U\in D,\ 2U=s-t}\phi(U)\pmod2.
$$

Choose $V,W\in K$ with $2V=s,2W=t$. In this mixed case one lies in $H$ and one in $D$. The four terms above are at $V+W,V-W$ and their translates by $\tau$, counted with multiplicity. If $V\in H$ these give $p_V(W)+p_V(W+\tau)$ by (1) and evenness. If $W\in H$ interchange $V,W$.

Put $X=x_V-c$, $Z=x_W-c$, $k_0=f'(c)$ and $A_d=\chi(X)$, $A_e=\chi(Z)$. These signs distinguish membership in $H$ from membership in $D$. When $V\in H$, the sign of the sum is the character of
$$
 (X-Z)(X-k_0/Z)=X(X+k_0/X-Z-k_0/Z).
$$
When $W\in H$ the difference in parentheses changes sign. Hence in both mixed cases
$$
 (-1)^M=A_d\chi(X+k_0/X-Z-k_0/Z).                                    \tag{2}
$$

## Evaluating the two signs

Let $r_i$ and $s_i$ be the square roots which are squares of $d-a_i$ and $e-a_i$ respectively for $1\le i\le3$, and let $h$ be that root of $e-d$. Write
$$
 \epsilon_d=\lambda_{12}(d)\lambda_{23}(d),\qquad
 \epsilon_e=\lambda_{12}(e)\lambda_{23}(e).
$$
In the half formula for $s$ take $v_i=\sigma_i r_i$ with $v_1v_2v_3=-y_s$ and $\sigma_1\sigma_2=\epsilon_d$. Then $x_V-a_i=(v_i+v_j)(v_i+v_k)$ for distinct $i,j,k$. By the root sign formula its second profile sign is positive, so this chooses a half in $K$. It gives
$$
 A_d=\lambda_{12}(d)\lambda_{13}(d),\qquad
 X+k_0/X=2(d-c+\epsilon_d r_1r_2),
$$
since $X=(v_3+v_1)(v_3+v_2)$ and $k_0/X=(v_3-v_1)(v_3-v_2)$. The same formulas hold for $e$ with $s_i$. Thus $[A_d\ne A_e]$ is the first factor of the stated law. Equal signs give the cancellation case already proved.

In the mixed case put $L=-h^2+\epsilon_d r_1r_2-\epsilon_e s_1s_2$ and let $L'$ change the sign of the middle term. Since $r_i^2=s_i^2-h^2$,
$$
 LL'=h^2(s_1+\epsilon_e s_2)^2,\qquad
 \frac{(L+h(s_1+\epsilon_e s_2))^2}{L}
      =-2(s_1-h)(\epsilon_e s_2-h).
$$
The factors are nonzero by distinctness of the marks. Taking characters and applying the root sign formula gives $\chi(2L)=-\epsilon_e\lambda_{14}(e)\lambda_{24}(e)$. In (2), using $A_d=-A_e$, this leaves
$$
 (-1)^M=A_e\epsilon_e\lambda_{14}(e)\lambda_{24}(e)
  =\lambda_{13}(e)\lambda_{23}(e)\lambda_{14}(e)\lambda_{24}(e).
$$
This is exactly the second factor in parity notation, as required.
