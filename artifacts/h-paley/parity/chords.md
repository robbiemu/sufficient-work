# Four-row parity by the chord law

Let $q$ be any odd prime power with $q\equiv3\pmod4$, and let $\chi$ be the quadratic character of $\mathbb F_q$, extended by zero. On the projective line, put $A_i=\{\infty\}\cup\{x:\chi(x-i)=1\}$ for finite $i$ and $N(U)=|\bigcap_{i\in U}A_i|$. On four distinct finite labels $B$ orient $i\to j$ when $\chi(j-i)=1$. Let $d_i$ be the outdegree and $c_i$ the number of directed triangles through $i$. Then

$$
 N(B)\equiv \sum_{i\in B}(d_i+c_i)N(B\setminus\{i\})
       +\frac{q+1}{4}\,[\max_i d_i=3]\pmod2.
$$

The argument uses the elementary group law of an elliptic curve and the quadratic character of 2. All the required doubling and translation identities are given below.

## Two sign patterns

Write $w_i=(d_i+c_i)\bmod2$ and $s=\sum_i w_i$. Select the cell of the four rows with sign $(-1)^{w_i}$ at $i$, where the row sign is $+1$ on $A_i$ and $-1$ elsewhere. Its size $M$ satisfies

$$
 M\equiv N(B)+\sum_i w_i N(B\setminus\{i\})+\binom{s}{2}\frac{q+1}4\pmod2 .
$$

Indeed a negative row contributes the indicator $1+1_{A_i}$ over $\mathbb F_2$. Single and empty intersections are even, and pair intersections have size $(q+1)/4$. The latter follows by summing $\chi((x-i)(x-j))$, whose sum is $-1$ by the substitution $(x-i)/(x-j)$, and removing the two diagonal contributions.

Represent the finite marks by $v_i=(1,i)$, the fifth mark by $v_4=(0,1)$ at infinity. First multiply each finite $v_i$ by $(-1)^{w_i}$ and multiply $v_4$ by $-1$. For an unmarked column $v=(1,x)$ membership in the selected cell means the five signs $\chi(\det(v_i,v))$ are all equal after these multiplications. This uses $\chi(-1)=-1$.

The following table gives a direct reduction. Before multiplication, record the six finite determinant signs in order $01,02,03,12,13,23$. The four rows represent all four-vertex tournaments up to permutation. After multiplication, permute the five marks in the indicated order. In every case the first four have signs $--+---$. The final column gives the signs from the first four to the fifth.

| Original | $w_0w_1w_2w_3$ | New order | Signs to fifth |
|---|---|---|---|
| $------$ | $0101$ | 02413 | $++--$ |
| $----+-$ | $0111$ | 41203 | $-+-+$ |
| $--+---$ | $1010$ | 10324 | $-+-+$ |
| $--+--+$ | $0010$ | 20143 | $-+-+$ |

Neither resulting tournament has a source or a sink. Hence no marked column can belong to the cell. Even the four signs away from that column's own mark cannot agree. This also treats the original infinity column.

Apply a determinant-one linear change sending the fourth vector exactly to $(0,1)$. Rescaling the others by squares gives, in the displayed order,

$$
 (1,a),\quad -(1,b),\quad -(1,c),\quad (0,1),\quad \rho(1,d),
$$

where $\rho=1$ for $++--$ and $\rho=-1$ for $-+-+$. Column representatives can be rescaled freely since agreement is unchanged. Set $A=b-a$, $C=b-c$, $t=b-d$, $X=b-x$. The first four signs imply $\chi(A)=\chi(C)=\chi(A-C)=1$. Writing the profile of $X$ as $(\chi(X-A),\chi(X),\chi(X-C))$, agreement of the first four signs requires profile $(+,-,-)$. The profile of $t$ is $(-,+,-)$ for $\rho=1$ and $(-,-,+)$ for $\rho=-1$. The remaining test is $\rho\chi(t-X)=-1$.

We will show

$$
 (-1)^M=\begin{cases}1&\rho=1,\\ \chi(2)&\rho=-1.\end{cases}
$$

Since $\chi(2)=(-1)^{(q+1)/4}$ for $q\equiv3\bmod4$, the table and the cell expansion give the theorem. The only rows with $[\rho=-1]+\binom{s}{2}$ odd are the first and last, exactly those having a source.

## The four cosets

Use the group $G$ of rational points on
$$
 E:\ y^2=f(x)=x(x-A)(x-C),
$$
with origin $O$, and write $x_P,y_P$ for affine coordinates. Extend the profile to a homomorphism $\sigma:G\to\{(+,+,+),(+,-,-),(-,+,-),(-,-,+)\}$. At $O$ use $(+,+,+)$, and at $(L,0)$ replace the zero component by $\chi(f'(L))$. Indeed a nonvertical chord $y=\ell(x)$ cuts out three roots $x_j$ of $f(x)-\ell(x)^2$, with multiplicities. For each root $L$ of $f$, $\prod_j(x_j-L)=\ell(L)^2$. If $\ell(L)=0$ the product of the two other factors is $f'(L)$. Vertical chords are immediate.

The kernel is $H=2G$. To see the reverse inclusion take a finite point $(x,y)$ of trivial profile. Choose $r_i$ with squares $x-A,x,x-C$ and product $-y$. Write $s_1=\sum r_i$ and $s_2=\sum_{i<j}r_i r_j$. Then
$$
 f(x+u)-(-y-s_1u)^2=u(u-s_2)^2.
$$
The tangent thus gives a rational half of $(x,y)$. The kernel has index four because $G[2]$ has order four, so all four profiles occur.

Write $\tau=(A,0)$ and $B_0=(0,0)$. The points $O,\tau$ are in $H$ and $B_0,(C,0)$ have profile $(-,+,-)$. Let $D$ be the coset of profile $(+,-,-)$. It has no point of order dividing two. Its pairs $\{Q,-Q\}$ correspond exactly to the candidate $X$ values. Define
$$
 F(z)=\prod_{Q\in D/\pm}(z-x_Q).
$$
The prescribed $t$ lifts to a point $P\in G$ because its profile has positive product. Our desired signs are $\chi(F(x_P))=1$ in the first case and $\chi((-1)^{\deg F}F(x_P))=\chi(2)$ in the second.

## The first target coset

For $P=B_0$, every $-x_Q$ is square, so $\chi(F(x_P))=1$. Any other point in that coset is $P+2R$. We can choose $R$ with first profile sign positive by adding $B_0$ if necessary. Thus $R\in H$ or $D$. Assume $2R\ne O$ and set $W=P+R$. The first profile sign of $W$ is negative, so $W$ is finite and $x_W\ne x_R$.

The chord law gives, when $x_Q\ne x_R$,

$$
 (x_{W+R}-x_Q)(x_{W-R}-x_Q)
 =\left(\frac{x_R-x_Q}{x_W-x_R}\right)^2
       (x_W-x_{Q+R})(x_W-x_{Q-R}).
$$

When $x_Q=x_R$, the right side becomes
$$
 -\left(\frac{2y_R}{x_W-x_R}\right)^2(x_W-x_{2R}).
$$

For a direct check, put $a=-(A+C)$, $b_0=AC$. Multiplying the left side by $(x_W-x_R)^2$ and writing $u=x_W$, $v=x_R$, $z=x_Q$ gives
$$
 (uv-b_0)^2-2z[(u+v)(uv+b_0)+2auv]+z^2(u-v)^2.
$$
This is symmetric in $u,z$. At $z=v$ it is $-4f(v)(u-x_{2R})$ by the tangent formula.

Multiply over $Q\in D/\pm$. Up to squares the right side runs over the points of $D+R$, since $x_{Q-R}=x_{-Q+R}$. If $R\in H$, this is $D$, and opposite points pair off. If $R\in D$, this is $H$, where $O$ contributes $-1$ by the exceptional formula and $\tau$ contributes $x_W-A$. The character of their product is $+1$. This proves the first sign.

## Pairing the product for the other coset

Let $K=H\cup D$, the subgroup where the first profile sign is positive. Its only points killed by doubling are $O,\tau$, so $2K=H$. With $b_0=AC$, put
$$
 g(U)=\chi(x_U^2-b_0),\qquad g(O)=1.
$$
Translation by $B_0$ sends $x$ to $b_0/x$, so the expression inside the character cannot vanish. Indeed equality of these two coordinates would force $2U=B_0$, impossible. Translation by $\tau$ sends $x$ to $A(x-C)/(x-A)$, and
$$
 \left(\frac{A(x-C)}{x-A}\right)^2-b_0
   =\frac{A(A-C)}{(x-A)^2}(x^2-b_0).
$$
Thus $g(U+\tau)=g(U)=g(-U)$, including $O,\tau$. Consequently $h(2U)=g(U)$ for $U\in K$ defines an even function $h:H\to\{\pm1\}$.

Write the target as $P=S+B_0$ with $S\in D$. For each $Q\in D$ take $V\in K$ with $2V=Q-S$ and put $U=V+S$, so $U-V=S$, $U+V=Q$. The chord law gives
$$
 x_{U+V}x_{U-V}=\frac{(x_Ux_V-b_0)^2}{(x_U-x_V)^2},\qquad
 x_Q-x_P=\frac{(x_U^2-b_0)(x_V^2-b_0)}{(x_U-x_V)^2 x_S}.
$$
The second equality subtracts $b_0/x_S$. Hence
$$
 \chi(x_Q-x_P)=-g(U)g(V)=-h(Q+S)h(Q-S).
$$
This also holds for $Q=\pm S$ by $x_Q-x_P=(x_S^2-b_0)/x_S$ and $h(O)=1$. Otherwise all denominators are nonzero since $Q,S$ are finite and $x_S$ is nonsquare.

Put $m=|H|/2=\deg F$. As $Q$ runs through $D/\pm$, the two factors on the right run through $h$ on $H$, since $h(Q-S)=h(-Q+S)$. Opposite points cancel, giving
$$
 \prod_{Q\in D/\pm}\chi(x_Q-x_P)
   =(-1)^m\prod_{T\in H}h(T)=(-1)^m h(\tau).
$$

Choose $R\in K$ with $2R=\tau$. Then $R\in H$ exactly when $m$ is even. Indeed $|2H|=m$, and $2H$ contains $\tau$ exactly when its order is even, by pairing opposite points. The two halves in $K$ differ by $\tau\in H$. Hence $\chi(x_R)=(-1)^m$. Finally $R+\tau=-R$, so the translation formula gives $x_R^2-b_0=2x_R(x_R-A)$. Its character is $\chi(2)(-1)^m$ since $R\in K$. This proves the second sign and completes the proof.

## Scope and examples

For $q\equiv7\pmod8$ the correction is zero. When all triple intersections are even, so are all intersections through four, hence all sixteen cells by inclusion-exclusion. A balanced panel has triple intersections $(q+1)/8$ and cell sizes $(q+1)/16$. Integrality first forces $16\mid q+1$, so the triples are even and the cells force $32\mid q+1$. At $q=31$, $(0,1,12,13)$ balances. At $q=11$, $(0,1,2,8)$ has $N=1$, weights $(0,0,0,1)$ and weighted triple sum 2, illustrating the correction.

A five-row analogue based on lower intersection parities fails. At $q=71$, $(0,1,6,14,31)$ has triple counts $8,8,10,10,10,8,10,8,10,8$ in lexicographic order and all four-way counts 4, yet the only common column is infinity. At $q=31$ the two lists $(0,1,3,8,14)$ and $(0,1,3,5,16)$ have the same labelled tournament and the same parities below degree five, yet their five-way counts are 1 and 2.

Balanced five rows need not force $64\mid q+1$. At prime $3167$, the labels $(0,1,97,1478,2366)$ give all 32 cells of size $99$. This can be checked by evaluating the Legendre symbols at every finite column, treating zero as negative, and adding the all-positive column.
