# A logarithmic certificate gap from one two-row switch

Even with **the entire regular center known**, there are orders $d=4^a$ and centers at which ruling out negated two-row exchanges costs $\Omega(d\log d)$ observed signs. This is an integral certificate lower bound with unrestricted adaptivity. The fractional cost is at most $d$ by assigning $1/d$ to every cell. The [earlier certificate argument](../hs-structure/certificates.md) allowed longer cycles and used typical column signings with no regularity requirement. Here one rectangle suffices.

Take binary $a$-tuples and any Boolean function $g$ on them. Put
$$
 A[(x,y),(u,v)]=(-1)^{x\cdot y+g(y)+x\cdot u+y\cdot v+u\cdot v+g(u)} .
$$
This is signed Walsh. Summing over $v$ forces $u=y$, giving every row sum $2^a$. Exchanging and negating two distinct rows flips exactly the two rows on their $d/2$ agreement columns. It gives a genuine rank-one minimum rectangle and makes both sums negative. Excluding all these changes at a fixed center costs $O(d\log d)$ by reading column zero and the binary unit columns in every row, since those signatures distinguish even unoriented rows.

## A certificate encodes many orientation bits

Fix $x$ and put $h(y)=x\cdot y+g(y)$. Call a row in this slice cheap if it has at most $q=\lfloor a/10\rfloor$ observations. For each cheap row form the binary polynomial
$$
 P_y(z)=\prod_{(u,v)\ \mathrm{observed\ at}\ (x,y)}(1+v\cdot(y+z)).
$$
For opposite $h$ labels, if $P_y(z)P_z(y)=1$, all observed columns on either row are disagreement columns of the pair. The switch would be missed. Therefore the product is zero for such pairs of cheap rows.

In the space of squarefree monomials of degree at most $q$ write $P_y(z)=p_y^\top b(z)$, of dimension $D=\sum_{j\le q}\binom aj$. Put $Z_y=p_y b(y)^\top$. Then $\operatorname{tr}(Z_yZ_z)=P_y(z)P_z(y)$. The spans of these matrices on the two cheap classes are trace-orthogonal. Describe the two spans by bases using at most $2D^2$ actual cheap rows, recording $y$ and the list of tested $v$ at each. These take $O(D^2 a(q+1))=o(2^a)$ bits, since the binary entropy at $1/10$ is less than $1/2$.

From the description alone predict $h(y)$ by checking which span contains a matrix $p b(y)^\top$ with $p^\top b(y)=1$. Both cannot qualify since the two witnesses would have trace pairing one. If neither does, use a default. Every cheap row is predicted correctly because $P_y(y)=1$.

For uniform random $g$, at fixed $x$ the labels are independent fair bits. A fixed prediction agrees on at least three quarters of the slice with probability at most $\exp(-\Omega(2^a))$ by the sign tail bound. A union bound over descriptions and over $2^a$ slices gives some fixed $g$ for which no slice can have that many cheap rows in any certificate. Thus at least a quarter of all rows need more than $q$ observations. This counts the actual addresses on an adaptive path at that center. No probability distribution is imposed on the verifier.

## A boundary at a quadratic signing

For $g=0$ at most $2d$ observations hit every negated row exchange. Read column zero everywhere and one further column per row, namely $(y,0)$ if $x\cdot y=0$ and $(0,x)$ otherwise. Rows of the same class agree at column zero. On opposite-class rows $(x,y),(x',y')$ of classes zero and one respectively, avoiding both supplementary observations would force $(x+x')\cdot y=x'\cdot(y+y')=0$. Their sum is one.

Thus identical row sums and identical signed-permutation class can conceal quite different costs for this restricted certificate. This result does not give a super-near-linear lower bound, nor does the last example hit every kind of switch.

Run `python3 -B artifacts/hs-flags/verification_check.py`. In dimension $a=2$ take all Boolean $g$, all slices, and all choices of no observation or one frequency at each row. Of 40,000 schedules, 15,208 miss an opposite-class swap among included rows. In the rest the span test predicts all 74,080 included labels. This checks the inference with small parameters. The two-observation rule for $g=0$ is checked through order 256.
