# Removing the public coordinates from the reflection obstruction

The [reachable obstruction](../hs-pair/reached.md) defeats adaptive products through the relative action, even with whole physical lines. Its three-product escape uses public row coordinates. The [scalar recovery](../hs-pair/slots.md) also uses public portions of the column labels and special private bases. Here **both signed axes can be completely hidden, and the private bases can be arbitrary** under the reflection promise. Physical products and scattered reads suffice together. We do not recover the private bases.

## Statement

Write $t$ for the local width called $n$ in the [two-set question](../../docs/hs-pair.md#next-investigation). Given a raw sign Hadamard $F$, the relative sign diagonal $D$, and two disjoint sets $R,T$ of size $\sqrt t$, the test asks for one sign word $z$ with
$$
 \frac{\|1_R Fz\|^2+\|1_T FDz\|^2}{2t}\le (1+10^{-5})\sqrt t .
$$
In the family below a deterministic algorithm makes **both** $Fz$ and $FDz$ vanish on **both** sets. It returns the products exactly. It uses $O_\delta(1+\log\log t)$ adaptive physical products through $F,F^\top$ on polynomially bounded integers, and $\widetilde O_\delta(t)$ additional work including all scattered probes. One can use $O_\delta(\log t\log\log t)$ products with zero-one inputs by splitting digits.

Let $m$ be a large power of two, $s=m/2$, $N=m^2$, $n=Ns$, $q=2n$ and $t=mq=m^4$. Take the binary field $K$ of order $m$, a linear surjection $\phi:K\to Z$ onto a binary space of size $s$ with kernel $\{0,\kappa\}$, and a binary linear form $\tau$ with $\tau(\kappa)=1$. Put $\chi(a,j)=(-1)^{\tau(aj)}$. In latent coordinates the entries are
$$
 F[(a,i,u,z),(j,b,x)]
     =\epsilon_{a,i,u,z}\,\sigma_{j,b,x}\,\chi(a,j)(-1)^{ib}
        P_{j,i}[(u,z+\phi(aj+i f(j))),x] .                          \tag{1}
$$
Here $a,j\in K$, $i,b$ are bits, $0\le u<N$, $z\in Z$, $0\le x<n$. The signs $\epsilon,\sigma$ and both permutations are arbitrary. The polynomial $f$ has fixed odd degree at least three. The public data specify $D=(-1)^b$ and the sets $R,T$ of rows with $u=0,1$ respectively. No other labels, field maps, signs or groups are supplied.

Each $P_{j,i}$ is a raw order-$n$ sign Hadamard. With $H_l=\{(l,z):z\in Z\}$, $H=H_0\cup H_1$, assume
$$
 U_j=P_{j,0}P_{j,1}^{\top}/n=I
       \quad\text{or}\quad U_j=I-vv^\top/(2p_j),
$$
where $v$ has $p_j$ entries of magnitude one in each $H_l$, $2p_j$ more outside $H$, and is zero elsewhere. Allow $1\le p_j\le P$ with an integer bound $P\le m^{1/2-\delta}$ for any fixed $0<\delta<1/2$. The constants and large-width cutoff can also depend on the degree bound. These assumptions include the entire layout of the obstruction at $m=2p^3$, $P=p$, $f(j)=j^3$. Orthogonality in (1) follows from the same mixing maps as there. Within a type $i$ and index $u$ two distinct rows with different $a$ agree on the inner label on a fiber where $\chi(a+a',j)$ cancels. Equal $a$ gives the diagonal count. Equivalently
$$
 O_i[(a,i,u,z),(j,w)]=m^{-1/2}\epsilon_{a,i,u,z}\chi(a,j)
                        1_{w=(u,z+\phi(aj+i f(j)))}
$$
is orthogonal. With $C=FDF^\top/t$, the operator in these coordinates swaps the two types and applies $U_j$ independently at each $j$.

The argument has three steps. One failed copy marks physical columns where all the unsuitable replacement rows agree up to sign. A restricted operator turns any marked column into a signed group of rows that exposes its whole column class. Learning just a few of these groups lets us expose many classes at once.

## One failed copy marks its own switches

Set $H_* = 1_R+1_T$, $S=1_R-1_T$, using coordinate projections. Take **any** physical row $y$ outside $R\cup T$, let $z_0=F^\top e_y$, and form
$$
 a_*=H_* C e_y,\qquad b_*=S C S C e_y,\qquad
 w=F^\top b_* -D F^\top a_* .                                      \tag{2}
$$
Write $J_j$ for the $q$ physical columns of latent label $j$. A row outside $R\cup T$ is unsuitable at $j$ if this is a reflection and its inner label belongs to the support of $v$. Otherwise copying its restrictions to $J_j$ gives zero on $R\cup T$ in both responses, for this class alone. Indeed summing over $b$ selects exactly one type for each response, and both bases send the copied row to the same low label up to scale and sign.

If $y$ is suitable, $w$ vanishes throughout $J_j$. Otherwise let $i$ be its type and $\alpha$ the product of its row phase $\epsilon_y\chi(a_y,j)$ and the entry of $v$ at its label. In the $O$ coordinates $a_*$ at $j$ is $-\alpha v_H/(2p_j\sqrt m)$ in type $1-i$, where $v_H=1_Hv$. The same value occurs in $b_*$ in type $i$. Indeed the difference of the two high parts of $v$ is fixed by $U_j$ since their sizes agree. Applying $S$ again restores their sum. Also $U_jv_H=-1_{H^c}v$. Hence
$$
 w(j,b,x)=-\alpha\,\sigma_{j,b,x}(-1)^{ib}
                   (P_{j,i}^{\top}v)_x/(2p_j).
$$
A nonzero sum in parentheses has magnitude $4p_j$. In fact applying the reflection to the column gives another sign column, and a nonzero change on its support must have magnitude two. So all signed entries there agree and the opposite type negates them all. Parseval gives exactly $n/(4p_j)$ such $x$ in each class of $b$. We call $w\ne0$ a mark and call these $j$ hit.

For fixed $j$ and $b=0$, **every unsuitable row** has constant relative sign to $y$ on all marks of this group. This also holds across the two types. A nonconstant relative sign proves suitability. No test of individual entries of $C$ is involved.

## How to finish given just the hit groups

For each hit group use $M=\lfloor n/(4P)\rfloor$ marked columns with $b=0$. If no bound $P$ was supplied one can use the largest $p_j$ among the hit groups, obtained from the mark counts. With no hits keep the original copy. Otherwise find a row outside $R\cup T$ with nonconstant relative sign on the $M$ sites. Use its full restriction to $J_j$ instead of the original copy. Do this by scanning pools of arbitrary distinct low rows, using the **same pool** for all groups at a stage. A group still unresolved on a pool uses at most $q/M\le16P$ distinct labels $(i,u,z+\phi(aj+i f(j)))$ there. Indeed the table on these labels against $J_j$ is a sign Hadamard of order $q$ up to the row copies and signs in (1). Each distinct row agrees with the original on all $M$ columns after orientation. Bessel's inequality gives the count.

* Try $64P$ rows for all hit groups. Two different rows have the same label at at most two slopes, by the kernel size of $\phi$ and the equality of their types in any coincidence. Each unresolved group has at least $((64P)^2/(16P)-64P)/2$ colliding pairs. Thus at most $O(P)$ groups remain.
* Try $1024P^2$ rows for each remaining group. At two distinct slopes any prescribed pair of labels occurs on at most two rows. Subtract the two label equations to determine $a$ up to two choices, then determine $z$. So two unresolved groups would allow at most $2(16P)^2$ rows, a contradiction.
* For the last group, $16Pm+1$ rows suffice since every label has multiplicity $m$.

The total is $O((mP+P^3+Pm)M+t)=O(t)$ operations and scalar probes, including writing the spliced word. In particular a single hit group needs no discovery of the other classes.

## Recover one signed line from one mark

Use the following operation on the known rows $R$. With $A=1_R C1_R$, set
$$
                         B=(7A-4A^3)/3 .                              \tag{3}
$$
In $O$ coordinates on $R$, $B$ swaps types with identity inner action. Indeed the restricted $U_j$ is identity on the complement of the $H_0$ part of $v$ and has eigenvalue $1/2$ on that part. The polynomial in (3) sends $\pm1,\pm1/2$ to their respective signs.

Choose one marked column $c$ of an unknown hit group $j$. Form $g=1_RF e_c$ and $L=\operatorname{supp}(g-D_{cc} B g)$. In each type, $L$ consists precisely of the $p_j$ labels of the reflection in $H_0$, including all $m$ physical occurrences of each. This follows from the sign change at a mark. In this paragraph a **line** means these $m$ occurrences of one fixed label at one type, with row signs $\epsilon_r\chi(a,j)$ up to common reversal. The line is a signed indicator.

**Filtering claim.** On $L$ the operator $1_L B1_L$ swaps the paired signed lines. Its norm on their orthogonal complement is $O(P/\sqrt m)$. Consequently a constant even power applied to any $e_r$, $r\in L$, and rounding each entry to the nearest multiple of $1/m$ gives the signed line through $r$ divided by $m$, oriented positively at $r$. Applying $B$ gives its partner. Multiplying a signed line by $F^\top$ gives magnitude $m$ on all of $J_j$ and zero elsewhere, by orthogonality of $O_i$. This recovers $J_j$ and one signed line in **each** type with no previous labels.

Here is the estimate. Conjugate by the line signs for the proof. Within a line use $a$ as coordinate, and write $\ell,\ell'$ for the $Z$ parts of the two inner labels. The entry between the two types at $a,a'$ is
$$
 \frac1m\sum_{k\in K}(-1)^{\tau((a+a')(k+j))}
      1_{\phi((a+a')(k+j)+f(k)+f(j))=\ell+\ell'} .                     \tag{4}
$$
Use the additive characters $x\mapsto\psi(\lambda x)$, $\psi(x)=(-1)^{\operatorname{Tr}_{K/\mathbb F_2}(x)}$, on these coordinate axes. Write $\tau(x)=\operatorname{Tr}(\nu x)$ with $\nu\ne0$. At frequency zero the $k=j$ term gives the identity between the labels, and all other summands cancel in pairs. At nonzero frequency $\lambda$, $k=j$ gives zero. Put $x=k+j$, $h(x)=f(x+j)+f(j)$ and choose $d$ with $\phi(d)=\ell+\ell'$ and $\tau(d)=0$. The two solutions in $a+a'$ are $(d+h(x)+e\kappa)/x$ for $e=0,1$. Thus each Fourier block entry is
$$
 \frac1m\sum_{e=0}^1(-1)^e\sum_{x\ne0}
             \psi\!\left(\nu h(x)+\lambda(d+h(x)+e\kappa)/x\right).
$$
The phase $\nu h(x)$ is important. The rational function in parentheses has a pole of odd order $\deg f$ at infinity, independent of $\lambda$. Each inner sum is $O(\sqrt m)$ uniformly. Indeed the curve $Y^2+Y$ equal to that function is geometrically irreducible on $x\ne0$. A rational root over the algebraic closure of the constant field would give an even pole order. Its projective closure has bounded degree, and deleting $x=0$ and infinity costs only boundedly many points. The [Lang–Weil estimate for curves, Theorem 2.1](https://websites.umich.edu/mmustata/lecture7.pdf#page=2) gives $m+O(\sqrt m)$ rational points. For each nonzero $x$ the count over it is one plus the displayed sign.

Each nonconstant block therefore has norm at most $O(p_j/\sqrt m)$ by its size. This proves the claim. For example, for sufficiently large $m$ the norm is at most $m^{-\delta/2}$, so an even power greater than $4/\delta$ suffices. The signed line projection of $e_r$ is exactly the stated rounded vector.

## Learn several slopes at once

Repeated single-group discovery could require $m$ products. The following procedure only invokes the filtering claim $O(1+\log\log m)$ times. Keep each discovered group and its two lines. Unless all marks have already been covered, discover three distinct groups by taking marks outside the groups found so far.

Use **signed copies** of physical rows in $R$. In one type the signed copy $(r,o)$ with $o=\pm1$ has coordinates $(a,w)\in K^2$ defined by
$$
              \phi(w)=z,\qquad (-1)^{\tau(w)}=o\epsilon_r .
$$
For a fixed slope $j$, the partition by equality of the signed restrictions to $J_j$ within this type is exactly the partition by
$$
                              w+aj .
$$
Indeed this value determines the label and orientation in (1), and distinct signed labels give distinct signed words. Different types never have equal words, since the two type tables sit in a single sign Hadamard of order $q$. A signed line from the filtering step chooses one such class. Two different slope partitions have a single point at every intersection within the same type. Antipodes correspond to $w\mapsto w+\kappa$.

Once three groups have been discovered, recover their partitions explicitly on $R$. To recover the partition at $j$, use the two signed lines of **another** filtered slope as representatives. These signed rows give each of the $2m$ distinct signed restrictions to $J_j$ exactly once. Read their $q$ entries, costing $2mq$. Greedily choose $O(\log m)$ columns distinguishing them. Among still colliding pairs at least half can be split on one column by averaging over columns using orthogonality and antipodes. Counting both signs in each current class finds such a column in $O(mq)$ work per pass. Read those columns at all rows of $R$ to assign the signed classes. Intersections of the first two recovered partitions identify the two types, as the two connected components of their bipartite incidence graph. Keep either one.

In that type use the first two partitions as row and column coordinates of a square with $m^2$ entries. The third partition is a Latin square on those coordinates. Choose any origin. Index both axes by the symbols of this third square along their intersections with the origin axes. The square now gives addition on a binary vector space $G$ of size $m$. In fact, in latent coordinates let $X_0=w+aj_0$, $Y_0=w+aj_1$. Every slope value is $\alpha X_0+\beta Y_0$ with $\alpha+\beta=1$. Both coefficients for the third slope are nonzero. Relative to the origin the new coordinates $X,Y$ are the two differences in $X_0,Y_0$ multiplied by their respective third-slope coefficients. Thus the symbol at $(X,Y)$ is $X+Y$. Obtain binary coordinates by repeatedly adjoining a symbol outside the current span and tabulating its sums with that span.

Each further recovered partition, except the second axis, has the form
$$
                        X+M Y=\text{constant},                       \tag{5}
$$
where $M$ is multiplication by some field element in the unknown identification $G\simeq K$. Determine $M$ by matching the class at $(0,Y)$ to its class at $(X,0)$. Start with the scalar maps zero and identity. Generate the binary algebra of the known maps by linear closure under sums and products. It is a subfield of a copy of $K$, since a finite subring with identity in a field is a field. Enumerate its elements by binary elimination. Include also the second axis, viewed as the direction at infinity.

These directions all give true slope partitions except possibly one. In the original plane the $m$ forms $w+aj$ omit precisely the direction $a$. That direction alone puts both signed copies of a physical row in the same class. Discard it if present by checking one antipodal pair. For each remaining direction take the class through the origin as a signed indicator on the physical rows, using the signs of the copies. Distinct directions use distinct integer codes from $1$ through $m$. One product by $F^\top$ on the sum of the indicators times their codes gives magnitude $m$ times the corresponding code on every covered group and zero elsewhere. Thus even without assigning actual field names we obtain all these groups at once.

If a mark outside the covered columns remains, filter at that column and learn the new partition as above. Its map in (5) must be outside the previous field. Each strict extension at least doubles the field dimension over $\mathbb F_2$, and that dimension is at most $\log_2 m$. This proves the claimed bound on the number of stages. The algebra computations take polynomial time in $\log m$ per basis operation, with at most $m$ elements to enumerate. Even scanning all $m^2$ points for every enumerated direction fits the additional work bound.

Finish by the replacement scans and two forward products for the reports. All operator powers used here have length bounded in terms of $\delta$. Clear the denominators from (2) and (3), including each $t$ in $C$, and restore them after each operation. Intermediate sizes are $t^{O_\delta(1)}$. No denominator accumulates across discoveries, since the filter outputs are rounded to signed indicators. Other work uses short integer arithmetic, sorting and elementary binary linear algebra.

## Checks and boundary

For one reflection with $p_j=1$, $v=(1,1,1,1)$, take the high parts to be its first two coordinates. A copy of the third coordinate has opposite-type high part $(-1/2,-1/2)$. After changing the sign of the second coordinate that vector is fixed by the reflection, explaining the two $S$ operations in (2). In the private bases $W_4$ and $(I-vv^\top/2)W_4$, the marked site is column zero. At $p_j>1$ it matters that the high parts are equally large. Otherwise their signed difference need not be fixed, and the marker calculation changes.

An exact check of the spectral step uses the two labels $0,1$ in (4), $\phi(x)=\lfloor x/2\rfloor$, the low bit as $\tau$, and $f(x)=x^3$. The two-by-two block has equal diagonal entries and equal off-diagonal entries. At $m=16$ every slope has an unwanted norm-one mode. At $m=64$ the largest unwanted norm is $48/64$, and at $m=128$ it is $88/128$. Thus the large-width qualification on the filter matters. The test computes the Fourier blocks directly from (4), without using the curve bound, building the big table or testing the full algorithm.

~~~sh
python3 -B - <<'PY'
def mul(x,y):
    a=0
    while y:
        if y&1: a^=x
        x*=2
        if x>=m: x^=mod
        y//=2
    return a
def walsh(v):
    k=1
    while k<m:
        for i in range(0,m,2*k):
            for j in range(i,i+k):
                v[j],v[j+k]=v[j]+v[j+k],v[j]-v[j+k]
        k*=2
    return v
for m,mod,expected in [(16,19,16),(64,67,48),(128,131,88)]:
    K=range(m)
    assert all(len({mul(x,y) for x in K})==m for y in range(1,m))
    f=[mul(mul(j,j),j) for j in K]
    norms=[]
    for j in K:
        a,b=[0]*m,[0]*m
        for z in K:
            for k in K:
                v=mul(z,k^j)
                label=(v^f[k]^f[j])//2
                if label<2: (a if not label else b)[z]+=1-2*(v&1)
        walsh(a)
        walsh(b)
        assert a[0]==m and b[0]==0
        norms.append(max(abs(x)+abs(y) for x,y in zip(a[1:],b[1:])))
    assert max(norms)==expected and (m!=16 or min(norms)==m)
    print(m,max(norms))
PY
~~~

The cheapest test on any supplied table is the original copy and its two responses. On the promise, zero marks already certify the stronger four vanishings. A mark is followed by a concrete filter check, which must return exactly $m$ signed sites after rescaling, with transpose image of magnitude $m$ on exactly $q$ columns. The final two products test the requested inequality even off the promise. Failure of a structural check, exceeding the stated budgets, or failure of the final test can lead to reading both panels in full. This gives no near-linear worst-case bound outside the promise.

The result excludes extending the relative-action obstruction just by hiding its axes, changing its private Hadamards subject to the reflections, or using the bounded odd-degree shifts above. It supplies no method to pay for the physical products from arbitrary raw tables. The equal high masses and the signed line structure have both been used. In particular it neither forces a solver controlling its own history to encounter these weights nor settles unrestricted HS. A further test is whether a measured failure like (2) can reveal a useful restricted operator without the prescribed reflection structure.
