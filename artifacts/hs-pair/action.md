# Why an adaptive search through the relative actions can fail

Use the aligned family in [the paired comparison](profile.md) with public block labels, outer signs all positive, $B$ the next power of two at least $t\log_2^6(2t)$, $d=Bt$. The first flat row has all positive signs. The other differs on **exactly half of every block**, in the same prescribed pattern. Let $A$ denote the raw order-$t$ inner table of one block, $D$ the relative sign diagonal, and
$$
              C=ADA^\top/t,\qquad T_{iy}=C_{iy}^2.
$$
These are actual Hadamard actions. The question here is how much one can get from the two operations used to test a copied row, even with stronger access to the first one.

**Experiment.** In one call to one block the selector may obtain

* $Cx$ for any integer vector of maximum magnitude $t^c$, where $c\ge0$ is any fixed constant, or
* a whole row or column of $A$.

Thus a row or column of $T$ is available, together with all the unsquared entries. Queries may depend on all previous replies across all blocks. Other computation is free. The matrices $A$ are independent. We count calls separately on the different blocks.

**Result.** Put $q=\lfloor t^{1/4}/(\log_2 t)^{3/2}\rfloor$ at large dyadic widths. In this experiment, every deterministic strategy has a transcript on which its returned sharp signing or named copies can agree with a signed inner row on even **one** of the two disagreement classes in at most
$$
               \frac{\#\mathrm{calls}}{q}+O_c(B/\log t)
$$
blocks. The statement still holds allowing $\Omega_c(\sqrt t\log t)$ errors in that half per block, with the precise budget given below. Here the strategy returns the mask. Alternatively it can **name** a signed row to be copied on either class, with no restrictions on the other half. The named row need not have been read, and signs on the other half may even be chosen after seeing the whole table.

Consequently selecting one copied row per block, copying different rows on the two classes, or using arbitrary signs on one class with the other copied requires $\Omega(Bq)$ calls, even for just the final peak and even allowing exceptions on a fixed fraction less than one of the blocks. If each call is charged its length this is $\widetilde\Omega(d^{1+1/8})$ work.

There is a quantitative version for **weaker peaks**. Take any $1\le q\le t^{1/4}/(\log_2 t)^{3/2}$. If a strategy uses at most $\alpha Bq/2$ calls in total and always nearly copies one class in at least $\alpha B$ blocks for fixed $\alpha>0$, then its worst normalized peak is
$$
                         \Omega_{c,\alpha}\left(\frac{\sqrt t}{(q\log_2 t)^2}\right)
$$
even allowing a sufficiently small constant times $t/(q\log_2 t)^2$ errors per copied class. For polylogarithmic $q$ this is $\widetilde\Omega(\sqrt t)$. Up to logarithms this last scale is attained by an arbitrary copied row in every block at $2B$ calls, fitting the budget when $q\ge4/\alpha$. A single $C e_Y$ and a raw row per block give the coefficients, all bounded by one in units of $t$. Thus every coefficient vector in the outer Walsh step has squared norm at most $t$ in normalized units.

The precision restriction matters. With arbitrary real inputs, powers of a sufficiently large base in one such product encode the whole rational matrix $C$. The lower bound concerns this experiment. Arbitrary scalar reads and general products by $A$ are stronger in a crucial way on the examples below.

## A signed relation on any sufficiently large set

Write $p$ for a power of two and use integer labels with at most $3q$ coordinates of magnitude at most $t^{c+1}$, increasing $c$ to zero if necessary. Choose
$$
 p=\operatorname{pow2ceil}(32(c+4)q\log_2 t),\quad
 m=64p,\quad n=t/(2m),\quad h=8p.
$$
Then $n$ is dyadic, $n/(mp^2)=\Theta_c(t/(q\log_2 t)^4)=\Omega_c(\log^2 t)$ and $n/(4p)>q$ eventually.

On **any** $6p$ indices there is a signed indicator on $2p$ indices having zero sum against the labels, with $p$ plus and $p$ minus signs. Here is the [subset argument](../hs-cube/packed.md#a-large-reflection-after-arbitrary-exclusions). Color the $(2p-1)$-subsets by their integer label totals. There are at most $(4pt^{c+1}+1)^{3q}<2^p$ colors. If a color has no two distinct members meeting in $p-1$ indices, the matrix $\binom{|X\cap Y|}{p-1}$ modulo two within this color is the identity. Indeed $(1+z)^j$ factors into binary powers over this field, so among $0\le j\le2p-1$ its coefficient at $z^{p-1}$ is one just for $p-1$ and $2p-1$. Factoring through containment of $(p-1)$-subsets bounds the size by $\binom{6p}{p-1}$. But $\binom{6p}{2p-1}/\binom{6p}{p-1}\ge2^p$, by the product formula. Subtracting a colliding pair gives the relation.

In particular among any larger collection fewer than $6p$ indices fail to lie in any such relation in that collection. Apply the assertion just to $6p$ putative exceptions.

## Independent choices in a genuine inner table

Use physical row addresses $(a,i,y)$ of orders $m,2,n$ and column addresses $(j,b,x)$ of the same orders. Use $D(j,b,x)=(-1)^b$, and put
$$
 A[(a,i,y),(j,b,x)]=W_m[a,j](-1)^{ib}P_{j,i}[y,x].
$$
Here $P_{j,0}=P_j$, $P_{j,1}=Q_j$ are raw order-$n$ Hadamards. Summing over $b,x,j$ gives row orthogonality in that order. Fix a public set $H$ of $h$ indices $y$ and let $R$ be the physical rows with $y\in H$. For each $j$ use either $U_j=I$ or
$$
 U_j=I-2vv^\top/(4p),
$$
where $v$ is a signed indicator of $2p$ indices in $H$ and $2p$ indices outside it. We use $Q_j=U_jP_j$.

In the reflection case choose $P_j$ to be a signed row permutation of $W_n$ sending the support of $v$ to an affine coset of a fixed binary subspace of size $4p$, with the row signs there equal to $v$. On each Walsh column the coset sum vanishes or is $\pm4p$, the latter only when all those column entries agree before signing. Hence $Q_j$ remains a sign Hadamard. This construction also respects any previous commitments to at most $q$ rows of $P_j=Q_j$ outside the support, as long as their Walsh labels are distinct. Choose a coset missing all committed labels, possible since $n/(4p)>q$, and extend the permutation arbitrarily.

Conjugating $C$ on the $a$ address with normalized Walsh gives, separately for each $j$,
$$
                       \begin{pmatrix}0&U_j\\ U_j&0\end{pmatrix}.
$$
This follows by summing $b$ in $ADA^\top$. In particular $C$ is symmetric with zero diagonal. If $y\notin H$ belongs to the support of **even one** chosen reflection, every $Y=(a,i,y)$ satisfies
$$
           \|1_R C e_Y\|^2=\frac1m\sum_j\|1_H U_j e_y\|^2
                          \ge\frac1{2mp}=:\delta.                 \tag{1}
$$
Here $1_R$ acting on a vector denotes restriction. For $y\in H$ the direct term $1_R e_Y$ already has squared length one. In both cases
$$
                   \|1_R(I\pm C)e_Y/2\|^2\ge\delta/4,             \tag{2}
$$
since the cross term vanishes. Here $\delta/(h/n)=t/(32m^2p^2)=\Theta_c(t/(q\log_2 t)^4)$, of order $\log^2 t$ at maximal $q$. Thus a single affected $j$ suffices even after spreading it across all $a$.

## Choose the reflections while answering adaptive calls

Work independently for up to $q$ calls on each block. A reserved index $j$ has a completed fixed pair of Hadamards. All unreserved $j$ provisionally use $U_j=I$ with only the already read rows of $P_j=Q_j$ committed. A low index is one outside $H$. Mark a low $y$ as soon as we have assigned it a reflection in a reserved $j$.

Maintain labels on the $n$ indices separately for **each** $j$, including reserved ones. A query $Cx$ adds two integer coordinates to these labels, the vectors $\sum_a W_m[a,j]x_{a,i,:}$ for $i=0,1$. A request for a row $(a,i,y)$ of $A$ adds the coordinate $e_y$ at every $j$. The magnitude bound and count of the subset argument hold. A relation on the low indices at $j$ must annihilate the current labels for that $j$. Say $j$ is available for $y$ with respect to the labels if there is such a relation containing $y$, **ignoring** any reservation. At the beginning every $j$ is available for each low $y$. We maintain that at least $m/2$ are available for each as yet unmarked low $y$.

On seeing the next request, consider the labels including it, before giving any reply. At most $12p$ low indices now have fewer than $m/2$ available indices $j$, by counting the fewer than $6p$ exceptions per $j$. For each **unmarked** such $y$, reserve a different still unreserved $j$ available under the **previous** labels. Use the preceding low relation containing $y$ together with any relation on $H$ under the same previous labels, to form $v$. Reserve this reflection, marking $y$. Indeed $h\ge6p$. The new $v$ vanishes on the earlier requested rows by their $e_y$ coordinates, so we can complete the two tables as above. Both parts of every earlier transformed product argument are perpendicular to $v$. Hence the change from identity to reflection preserves every earlier $C$ reply exactly.

For a requested column of $A$, reserve its $j$ if necessary with the identity action, completing the row permutation and signs consistently. Give the actual requested reply after the reservations. For a row request commit its sign and unused Walsh label at each unreserved $j$ if needed. Its low index must now be marked since the new $e_y$ precludes every relation through it. For a product use the currently fixed and provisional actions.

Crucially, the sets of indices with fewer than $m/2$ available choices can only grow. Labels are appended, and availability here ignores reservations. Thus during all $q$ calls **together** fewer than $12p$ low indices ever need marking. The count of reserved indices never exceeds $12p+q<m/4$. Thus even during the new reservations each required old list of at least $m/2$ has room. This proves the invariant without charging for a search for the relations. If a block exceeds $q$ calls, complete it arbitrarily and answer any further requests on the completed matrix. Such blocks number at most $\#\mathrm{calls}/q$.

For a strategy naming one copied row per remaining block, mark its low index if still necessary, using a fresh available $j$ with the final labels. This has no effect on any issued reply and (2) now applies to every named row.

For a strategy returning actual signs there is an alternative completion, so the identity of the nearly copied row need never be reported. Complete all unreserved $j$ with identity actions, using independent fair signs on all uncommitted Walsh rows. On a specified class $b$ the mask is now fixed by its transcript. For each unmarked low $y$, each row $(a,i,y)$ and each global orientation of that row, the Hamming distance on a given unreserved $j$ is less than $n/2$ for at most one choice of the fair sign on that row. Low unmarked indices have no row commitments. The probability of total distance less than $n/2$ on the class is therefore at most $2^{-3m/4}$. Union over at most $4t$ choices, and choose a completion avoiding all these matches. This can be done separately on every eligible block.

## Why arbitrary remaining signs and outer phases cannot repair the peak

In a block write $z$ for the signs after absorbing the first input. Set $u=A1_{D=+1}z/t$ and $w=A1_{D=-1}z/t$, using zero extension of the restrictions. The normalized inner responses are $u+w$ and $u-w$. Their squared energies on $R$ sum to $2(\|1_Ru\|^2+\|1_Rw\|^2)$.

If either class copies row $Y$ exactly up to sign, its contribution $u$ or $w$ is $\pm(I\pm C)e_Y/2$ with the inner sign determined by the class. For a near copy at distance
$$
                     f\le \delta t/64=n/(64p)<n/2
$$
the change has norm at most $2\sqrt{f/t}\le\sqrt\delta/4$ by orthogonality. In the explicit-mask completion every such $Y$ is marked or in $R$. Hence (2) gives a sum of squared energies at least $\delta/8$ per such block in either version. No information on the signs on the other half is used.

Write $L_{ib}$ for the two normalized inner responses, in units of $t$. Sharp HS for the full pair requires for each $i,y$ that $|(t/\sqrt d)\sum_b W_B[a,b]L_{ib}(y)|\le\lambda_2=\sqrt{2\ln(8d)}$ at every $a$. Averaging squares in $a$ gives $\sum_b L_{ib}(y)^2\le(B/t)\lambda_2^2$. Summing over both inputs and $R$ gives at most $2B(h/n)\lambda_2^2$. Consequently the number of near-copy blocks with at most $q$ calls is at most
$$
                  16B(h/n)\lambda_2^2/\delta=O_c(B/\log t).
$$
This proves the result, including global strategies with uneven budgets. More generally replace $\lambda_2$ by the actual peak. If at least $\alpha B/2$ nearly copied blocks use at most $q$ calls, the squared peak must be at least $\alpha\delta n/(32h)=\Omega_{c,\alpha}(t/(q\log_2 t)^4)$, with $n/(64p)=\Theta_c(t/(q\log_2 t)^2)$ errors allowed.

The weighted local search also fails in this model. In (1) of [the squared profile test](balanced.md) take both weight vectors equal to $1_R+t^{-1}\mathbf1$. The average is $2(h/n+1/t)$, whereas every named candidate can incur at least $\delta$, a factor of order $\log^2 t$ or larger.

## Small witness and scope

Take $m=2$, $n=64$, $p=1$, $H=\{2,3\}$ and the reflection at $j=0$ with $v=(1,-1,1,-1,0,\ldots,0)$. Use the identity Walsh ordering with these signs on rows $0,\ldots,3$ of $P_0$ and positive signs elsewhere. Take $P_1=Q_1=W_n$. The unswitched and switched versions agree on $C\mathbf1$ and on every raw row with $y=4$. The low index zero has squared leakage zero before and $1/4$ after. A copy on just one class then has squared energy $1/16$ on $R$, so even optimal signs on the other class cannot bring the pair's combined squared energy below $1/8$. This is a local calculation with proxy parameters.

The following exact check uses the integer numerator $tC$.

~~~sh
python3 -B - <<'PY'
def W(i,j):
    return (-1)**((i & j).bit_count() % 2)
n, m = 64, 2
t = 2*m*n
addresses = [(a,i,y) for a in range(m) for i in range(2) for y in range(n)]
v = [1,-1,1,-1]+[0]*(n-4)
def A(r,c,flip):
    a,i,y = r
    j,b,x = c
    sign = v[y] if j==0 and y<4 else 1
    switched = flip and j==0 and i==1 and y<4 and x%4==0
    return W(a,j)*W(i,b)*sign*W(y,x)*(-1 if switched else 1)
D = [(-1)**b for j,b,x in addresses]
def dot(x,y):
    return sum(a*b for a,b in zip(x,y))
def test(flip):
    T = [[A(r,c,flip) for c in addresses] for r in addresses]
    for i,x in enumerate(T):
        assert all(dot(x,y)==t*(i==j) for j,y in enumerate(T))
    total = [sum(col)*d for col,d in zip(zip(*T),D)]
    assert all(dot(x,total)==t for x in T)
    R = [x for x,r in zip(T,addresses) if r[2] in (2,3)]
    u = [d*z for d,z in zip(D,T[0])]
    w = [z if d==1 else 0 for d,z in zip(D,T[0])]
    assert sum(dot(x,u)**2 for x in R)==flip*t*t//4
    assert sum(dot(x,w)**2 for x in R)==flip*t*t//16
    return [x for x,r in zip(T,addresses) if r[2]==4]
assert test(0)==test(1)
print("Both Grams, common product and rows, and all four energies checked")
PY
~~~

**Escape by scalar access.** In this public layout, at $a=0$, $i=0$, read the $n$ entries over $y$ for each $j$, at $b=0$ and $x=0$ or one of the $\log_2 n$ bit addresses. They recover all signs and Walsh row labels of $P_j$. The same reads at $i=1,x=0$ reveal each reflection support by disagreement since zero is constant on every Walsh coset. The signs of $P_j$ on that support give $v$. Even $1+\log_2 n$ transpose products and one forward product by $A$ on zero-one inputs suffice. Use $x$ supported at $a=0$ with one designated slice $i$, giving $1$ or individual bits of $y$ there. The output at each $(j,0,:)$ is a Walsh transform of the signed permuted input in slice $i=0$. Invert it to recover row positions and signs. In slice $i=1$, to recover $v$ directly, use instead one forward product by $A$ with ones on $(j,0,0)$ for all $j$, zero elsewhere. Walsh inversion over $a$ gives all $P_{j,i}[:,0]$. Thus $O(t\log t)$ **scalar reads** actually recover all private data for this example. There is no lower bound here on the original charged or scalar HS problem, on general products by $A$ or on arbitrary masks. The balance obstruction shows why it can matter to exploit the physical factorization of $C$ before choosing the row, or to leave even partial row copying. It does not separate raw row sums from HS.
