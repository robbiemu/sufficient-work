# Auditing the five-curve argument

The arithmetic argument on pages 4–6 of the [supplied note](verification.md) works. Its $q\equiv7\bmod8$ formula has a correction at $q\equiv3\bmod8$. Here are the calculation, the inputs to the geometric step and the precise boundary of the formalization. The [chord proof](chords.md) gives a second derivation of the row theorem. The conversion below is reversible, so it also supplies a way to obtain the curve result without the geometric argument.

## Five curves and four rows

Take an odd prime power $q\equiv3\bmod4$, $n=q+1=4g$, and write $\chi$ for quadratic character with $\chi(0)=0$. A restored row is $h_a(x)=\chi(x-a)-[x=a]$ at finite columns, with $h_a(\infty)=1$. Write $N(S)$ for common pluses and $W(S)$ for the product summed over those $n$ columns.

Given four distinct labels, choose the order of the first two making their difference a square, then subtract the first and divide by that difference. This permutes columns and labels without changing signs. Write the labels as $B=(0,1,c,d)$ and use
$$
 (X,Y,U,V,T)=(\chi(c),\chi(d),\chi(1-c),\chi(1-d),\chi(d-c)).
$$
Write the corresponding bits as $(x,y,u,v,t)$, with negative sign represented by one. Put $\epsilon=x+y(1+u+v)\bmod2$.

For $E_\lambda\colon Y^2=X(X-1)(X-\lambda)$ set $\delta_i=\#E_{\lambda_i}(\mathbb F_q)$, including the point at infinity, $a_i=\chi(\lambda_i)$, $b_i=\chi(1-\lambda_i)$, and $\beta_i=-1$ if $a_i=b_i=1$, $+1$ otherwise. In the following order of subsets $S_i$ use weights $w$ and twists $\tau$.

| $i$ | $S_i$ | $\lambda_i$ | $a_i$ | $b_i$ | $w_i$ | $\tau_i$ |
|---|---|---|---|---|---|---|
| 1 | $01c$ | $c$ | $X$ | $U$ | $1$ | $1$ |
| 2 | $01d$ | $d$ | $Y$ | $V$ | $-1$ | $1$ |
| 3 | $0cd$ | $c/d$ | $XY$ | $YT$ | $-1$ | $Y$ |
| 4 | $1cd$ | $(1-d)/(1-c)$ | $UV$ | $UT$ | $-1$ | $-U$ |
| 5 | $01cd$ | $c(1-d)/(d(1-c))$ | $XYUV$ | $YUT$ | $1$ | $-YU$ |

The relation is
$$
  \boxed{\displaystyle A=\sum_i w_i\beta_i\delta_i
                    \equiv16g\epsilon\pmod{32}.}                     \tag{1}
$$

Orient $a\to b$ by $\chi(b-a)=1$, denote outdegree by $d_a$, directed triangles through $a$ by $c_a$ and presence of a source by $S=[\max d_a=3]$. Then (1) is equivalent to
$$
  \boxed{\displaystyle N(B)\equiv
    \sum_{a\in B}(d_a+c_a)N(B\setminus\{a\})+gS\pmod2.}               \tag{2}
$$
For $q\equiv7\bmod8$ both corrections vanish. Even triples then force every cell even by inclusion-exclusion, since the smaller intersections have sizes $n,n/2,n/4$. A uniform panel first forces $16\mid n$ and all triples even, and then $32\mid n$. At $47$ the rows $0,1,36,39$ have four triple counts of six, yet the all-positive cell has size two. Eight cells have size two and eight have size four. At $31$ the rows $0,1,12,13$ attain balance.

### Keeping the diagonal and border

For $R_i=\sum_{a\in S_i}\prod_{b\in S_i\setminus\{a\}}\chi(a-b)$ the diagonal replacement contributes $-R_i$. For triples, scaling the three roots by the step $1,1,d,c-1$ respectively gives the listed twists. For the quartic substitute $x=1/z$ off zero. The ordinary character sum becomes that of $(1-z)(1-cz)(1-dz)$ minus one for the excluded $z=0$, canceling the border. The three roots $1,1/c,1/d$ and leading coefficient $-cd$ give the fifth parameter and twist. Thus
$$
 W_i=D_i+\tau_i(\delta_i-n),\qquad
 D_i=\begin{cases}1-R_i&i\le4,\\ -R_i&i=5.\end{cases}
$$
Directly $D_i=(1-a_i)(1-b_i)$ for $i\le4$, and $D_5=XY(1-a_5)(1-b_5)$. Hence $\beta_i D_i=D_i$. Expanding gives
$$
   D_1-D_2-YD_3+UD_4-YUD_5=0 .
$$
Put $\gamma_i=w_i\beta_i\tau_i$, $H=\sum_i w_i\beta_i$ and $D=(H-\sum_i\gamma_i+4\gamma_5)/4$. The product of the twists is one, so the number of negative twists is even and $D$ is integral. Then $A=nH+\sum_i\gamma_i W_i$ exactly. Orthogonality gives $8N_i=n+W_i$ for triples and $16N_5=n+\sum_i W_i$. Substitution yields
$$
 A=16\gamma_5 N_5 +8\sum_{i=1}^4(\gamma_i-\gamma_5)N_i+16gD .      \tag{3}
$$

For each choice of the five signs, the four entries $[\gamma_i\ne\gamma_5]$ in **reverse** order are $d_a+c_a\bmod2$ in label order, and $\epsilon+D\equiv S\bmod2$. To check these 32 elementary cases, form the skew matrix with upper triangle $(1,X,Y,-U,-V,T)$ in lexicographic order. Count positive entries in each row, then compute $c_a=\sum_{b:a\to b}d_b-\binom{d_a}2$. The [formal sign identities](../../../lean/WalshSigns/PaleyParity.lean) check the translation with the actual vertex order. One can also expand the correction in the Boolean ring to get
$$
     \epsilon+D=(1+x)(1+y)+x(1+u)(1+t)+y(1+v)t,
$$
the three possible sources $0,c,d$. Dividing (3) by 16 and reducing modulo two proves the equivalence. For example, at $(q,c,d)=(11,2,8)$ the five signed terms are $12,-8,16,-16,12$. The source is $8$ and the weighted triple sum is even while $N_5=1$. Both corrections are necessary.

## The common geometric word

Use the scheme over $\mathbb Z[1/2]$ with coordinates $c,d$ where $cd(1-c)(1-d)(c-d)$ is invertible. All five groups of 16-torsion and all the square roots of $\lambda_i,1-\lambda_i$ give finite étale covers there. Compute the characteristic-zero geometric image by [complex comparison and Riemann existence](https://www.jmilne.org/math/CourseNotes/LEC.pdf#page=27). In the chamber $0<c<d<1$ all five parameters are between zero and one. Use the two lifts of the segments from zero to $\lambda$ and from $\lambda$ to one as homology basis, then divide by 16 on the complex torus. They have intersection number one up to sign. Complex conjugation acts by $J=\operatorname{diag}(1,-1)$ since the first lift is real and it exchanges the two arcs of the second.

In suitable orientations the meridians around zero and one give
$$
 M=\begin{pmatrix}1&2\\0&1\end{pmatrix},\qquad
 N=\begin{pmatrix}1&0\\-2&1\end{pmatrix}.
$$
These are the [Legendre transvections](https://www.math.columbia.edu/~chaoli/docs/PureMotives.html) with the two vanishing directions labeled. The local equation after dividing out a unit is $Y^2=z(z-v)$, where $v$ is the separation of the colliding branch points. The product $(z-v/2-Y)(z-v/2+Y)=v^2/4$ gives two twists on a full turn. Skew intersection gives opposite off-diagonal signs.

Approach each degeneration within the chamber, circle once positively and return. Substitution gives the following rows of simultaneous turns, using $I$ for identity. The square roots of $\lambda,1-\lambda$ change sign respectively at $M,N$.

| Degeneration | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|
| $c\to0$ | M | I | M | I | M |
| $d\to1$ | I | N | I | M | M |
| $c\to d$ | I | I | N | N | N |
| $c,d\to0$ at fixed $c/d$ | M | M | I | N | I |
| $c,d\to1$ at fixed $(1-d)/(1-c)$ | N | N | N | I | I |

The whole geometric image on these covers is a finite 2-group. On each elliptic factor reduction modulo two is trivial, and the remaining tower and square-root covers have 2-power degrees. Projection to $c$ gives a punctured-plane fibration with two punctures on the base and three on the fiber. Locally one moves the puncture $c$ in a disk avoiding the other two. Thus first homology modulo two has dimension at most five. The winding vectors on $c,1-d,d-c,d,1-c$ are independent by the first three and then the last two pivots. A proper subgroup of a finite 2-group is contained in an index-two subgroup. Its character would vanish on all five loops, contradicting this spanning calculation. Thus the table generates the joint image, including the signs.

## The arithmetic translate

The map on fundamental groups from the generic fiber over $\mathbb Q$ to this integral model is surjective by [normality](https://stacks.math.columbia.edu/tag/0BQM), since the map from the generic point factors through it. Lift the chosen **arithmetic** Frobenius of the finite-field panel to the generic fiber. Its projection $\sigma$ to the absolute Galois group of $\mathbb Q$ acts on $\zeta_{16}$ by the $q$-power map, since these roots of unity also give an étale cover. By the [fundamental group sequence](https://stacks.math.columbia.edu/tag/0BTX) a second lift of $\sigma$ differs from the first by a single geometric element on the left.

Compute this second lift at $c=t,d=1-t$, acting on the coefficients of Puiseux series and fixing compatible positive roots of $t$. This is the [tangential basepoint construction](https://sites.math.duke.edu/~kgw/papers/3NilP1.pdf#page=5). Convergent algebraic branches for small positive real $t$ identify this fiber with the chamber fiber, compatibly with complex conjugation. Each parameter tends to zero except $\lambda_2$, which tends to one. The small quantity $\lambda$ or $1-\lambda$ is $t^l(1+O(t))$ with leading coefficient one, so the lift fixes the chosen square roots of both.

From [Tate uniformization](https://people.math.harvard.edu/~ctm/home/text/others/tate/tate-unif/tate-unif.pdf#page=5), invert the split Tate series $j=Q^{-1}+744+\cdots$ at $j=256(1-\lambda+\lambda^2)^3/(\lambda^2(1-\lambda)^2)$. This gives
$$
 Q=\frac{t^{2l}}{256}(1+O(t)),\qquad
 Q^{1/16}=\frac{t^{l/8}}{\sqrt2}(1+O(t)),
$$
with rational coefficients in the units. To check the twist explicitly, the Legendre invariants are
$$
 c_4=16(1-\lambda+\lambda^2),\qquad
 c_6=32(1+\lambda)(2\lambda-1)(\lambda-2).
$$
For the split curve they have leading terms $1,-1$. The ratio of $c_6/c_4$ for the two curves determines the quadratic twist class. Indeed equality of $j$ gives equality of $c_6^2/c_4^3$ and twisting by $\eta$ multiplies the invariants by $\eta^2,\eta^3$. The ratio has leading term $-4$ at zero and $4$ at one. The units with constant term one are squares. Thus the extra sign at zero is $-1$ since $\sigma(i)=-i$.

In the split basis $\zeta_{16},Q^{1/16}$ the coefficient action has diagonal $q,1$ and upper-right entry $8g\bmod16$, as $\sigma(\sqrt2)=(-1)^g\sqrt2$. Apply the quadratic twist at zero, or reverse the basis at one. The results modulo 16 are
$$
 B_0=\begin{pmatrix}-q&8g\\0&-1\end{pmatrix},\qquad
 B_1=\begin{pmatrix}1&0\\8g&q\end{pmatrix}.
$$
In these ordered bases **complex conjugation** has matrix $J$ as in the chamber. A transition matrix commuting with $J$ has off-diagonals divisible by eight and odd diagonal entries. It commutes with both displayed matrices modulo 16, by oddness on the diagonals and reduction to identity modulo two on the $8g$ terms. Thus in the chamber bases the actual Frobenius tuple has entries
$$
             F_i=P_i B_{[i=2]}\pmod{16},
$$
where the five $P_i$ come from *one* word in the table. In particular the extra off-diagonal term is necessary at $q\equiv3\bmod8$.

## The integral word identity

For a single coordinate start from $(r,s,h)=(0,0,0)$. Prepending $M^j$ adds $j$ to $r$. Prepending $N^j$ adds $j$ to $s$ and subtracts $jr$ from $h$. By direct multiplication the matrix modulo 16 is
$$
 P=\begin{pmatrix}
 1-4rs-4h&2r+8h(1+r)\\
 -2s+8h(1+s)&1+4h
 \end{pmatrix}.
$$
The two square-root characters are $(-1)^r,(-1)^s$. For signed generator totals $a,b,k,l,e$ in the table, the five coordinates satisfy
$$
 r=(a+l,l,a,b,a+b),\qquad s=(e,b+e,k+e,k+l,k).
$$
For $L=rs+2h$ we have $\sum_i w_i L_i=0$ **over the integers** with these recursive lifts. Indeed concatenating two words adds the respective $L$ values and $rs'-sr'$. In the weighted sum these extra terms cancel by the displayed formulas, and individual generators have $L=0$. In particular $\sum_i w_i r_i s_i=-2lb$, $\sum_i w_i h_i=lb$ and $\sum_i w_i r_i=a$.

The [Frobenius polynomial](https://jmilne.org/math/Books/EC2.pdf#page=76) gives $\delta_i=\det(I-F_i)$ on the 2-adic Tate module. Its reduction modulo 32 uses only $F_i\bmod16$ since every cofactor of $I-F_i$ is even. Substitute the matrix above into this determinant. Before multiplying by $\beta_i$, the result modulo 32 is
$$
 4rs-8h+16h(rs-r-s)+
 \begin{cases}
 16g(h+r)& i=2,\\
 8g+16g(rs+h+s)& i\ne2.
 \end{cases}
$$
The four choices of parities for $r,s$ now give
$$
       \beta_i\delta_i\equiv 4L_i+16g(r_i+h_i)-8g[i\ne2]\pmod{32}.
$$
The four constant terms cancel with the weights. Hence $A\equiv16g(a+lb)$, and $a=x+y$, $l=y$, $b=u+v$ modulo two give (1).

## What is checked in Lean

* [PaleyWords](../../../lean/WalshSigns/PaleyWords.lean) proves the displayed word formula, the exact weighted relation and the determinant congruence for arbitrary words with signed multiplicities. It also proves invariance modulo 32 under the choices of integral lift.
* [PaleyParity](../../../lean/WalshSigns/PaleyParity.lean) treats normalized finite-field panels, the root corrections, actual column counts, the tournament translation, evenness and the balance conclusion. The end of `PaleyWords` composes the two developments under `Panel.joint_action`. This asks for one word giving the five basic signs and all five point-count residues via integral matrix lifts. It only asks for the numerical consequence of the geometric calculation.
* The choice of normalization for arbitrary labels, comparison of fundamental groups, arithmetic lift, Tate uniformization and occurrence of that word for every panel remain written arguments. The [independent proof by chords](chords.md) is also a written proof.

See [verification](verification.md) for build and audit commands. Neither proof requires a degree condition on the graph.
