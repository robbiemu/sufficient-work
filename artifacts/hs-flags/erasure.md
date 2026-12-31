# A small clipping error can require a large change of direction

At the first state of the [relative walk](../hs-transcripts/converse.md#spending-the-products), a [scored trial](../hs-actions/dense.md#scored-motion-with-no-wide-output-test) can have many long directions on **one signed slice** with the following properties. Write $d$ for the order of the supplied Walsh table and $T$ for the map storing the physical tests once each. Fix any even $p\ge4$ and put $g=d^{1/(2p)}$.

* All positions survive both screens. The score is zero and each physical test row has norm bounded below by an absolute positive constant.
* There are $\Omega(d)$ candidate directions $v_j$. Each input peak is below $1/2$. On the outputs only a constant number of entries exceed $1/2$, at magnitude $G=\Theta(g)$. These sets are pairwise disjoint. Each candidate is zero on the other candidates' exceptional **outputs**.
* Cutting those exceptional magnitudes in half requires Euclidean input motion $\Omega(\sqrt d)$, even without preserving the slice, the input box or the score. Yet the slice contains a long point meeting both boxes. On the compiled kernel the candidates meet the [fixed moment estimate](moments.md) with any fixed log saving on excess.
* The span of any polylogarithmic number of **distinct** candidates contains no vector with both polylogarithmic test peak and length $\sqrt d$ divided by any fixed log power.

One example uses two orthogonal bank rows, each with every absolute entry $(1+o(1))/\sqrt d$. Another uses just one row with $\sqrt d$ times its input peak as close to one from above as desired. The second example has a small fixed fraction of very light positions.

Thus small aggregate error alone gives no local repair guarantee here. Even selecting a fresh candidate that vanishes on every previously offending row and taking arbitrary linear combinations can fail if only these response properties are used. We show that the subtotal can arise from a legal initial flag report. We make no claim that a particular refinement procedure produces the listed candidates. The construction and the extra tests at the end use the public Walsh labels.

## Common setup

Use raw Walsh $A$, with characters $\chi_j$ indexed by bit strings. Products of characters add their labels over $\mathbb F_2$. The [initial data and grid](../hs-cube/lift.md#implementing-the-request-in-the-walk) have $s=0$ in the walk, $U_i=0$ and
$$
 \Lambda=\sqrt{2\ln(4md)},\qquad C=\lceil e^4\Lambda\rceil,\qquad
 V_{ij}=\tanh(\Lambda u_{ij})/C
$$
before rounding toward zero on the $d^{-24}$ grid. The cutoff at two never applies for sufficiently large $d$. Below we use the rounded values. Every nonzero magnitude here is $O(d^{-1/2})$, with $\tanh(\Lambda u)/C=(e^{-4}+o(1))u$ uniformly before rounding. The two orientations of the affine tests just negate one another. We use $Ty=(A(V_i\odot y))_i$, omitting the zero offsets and padding.

All weights are $1/(2md)$, exact on the grid for $m=1,2$. Thus the Gram is diagonal by column orthogonality and $L=0$, with or without rounding. Each $|V_{ij}|$ is at most $2e^{-4}/\sqrt d$ eventually in both examples. This gives the initial diagonal test $G_{jj}\le5/(2d)$ and the mean test $\sum_i V_{ij}^2\le 2m/d$, both with slack. Hence $k_0=k=d$.

We give a sign word $w$, orthogonal words $\phi_j$ of peak one with $\langle w,\phi_j\rangle=0$, and sets $S_j$ of physical outputs. The candidate and a good point will have the forms
$$
          v_j=c_j w+\phi_j/8,\qquad v_*=c_*w,\qquad
          c_*,c_j=1/4+o(1) .                                      \tag{1}
$$
For the plain subtotal $w^\top y=d/4$ all coefficients equal $1/4$. The small freedom in them will also handle the subtotal in the compiled trial.

## Two orthogonal, nearly flat rows

Use labels $(a,b,x,y)$ with two individual bits $a,b$ and $x,y\in\mathbb F_2^r$, $r$ even. Thus $d=4\cdot 2^{2r}$. Let $F$ have diagonal blocks $\left(\begin{smallmatrix}0&1\\1&1\end{smallmatrix}\right)$ and zero elsewhere. Both $F$ and $I+F$ are invertible. Use the signs
$$
 D=(-1)^{a+x^\top y},\qquad
 w=(-1)^{b+x^\top F y},\qquad
 R=(-1)^a=\chi_\eta .
$$
The Walsh images of $D,w,Dw$ are supported respectively at first two frequency bits $10,01,11$ and have magnitude $2\sqrt d$ there. Summing over $a,b$ forces the two bits and gives a factor four. Summing over $x$ then forces a unique $y$ by invertibility and gives a factor $2^r$.

Put $\epsilon=g/\sqrt d$. Use the two unit bank rows
$$
 u_+=\frac{1+\epsilon D}{\sqrt{d(1+\epsilon^2)}},\qquad
 u_-=\frac{R(1-\epsilon D)}{\sqrt{d(1+\epsilon^2)}} .
$$
They are orthogonal since their pointwise product is a multiple of $R$. The rounded rows have the form
$$
 V_+=\alpha+\beta D,\qquad V_-=R(\alpha-\beta D),
 \qquad \alpha\sim e^{-4}/\sqrt d,\qquad \beta\sim e^{-4}g/d .
$$
Indeed $\alpha,\beta$ are the half-sum and half-difference of the two rounded positive levels. For the difference use the mean value theorem with $\tanh'(t)=1+o(1)$ on the range in question. The grid error is $o(g/d)$. These rows are still orthogonal. Each physical test has norm $\sqrt{d(\alpha^2+\beta^2)}$.

Take $j$ ranging over the $d/4$ labels with first bits $00$ and put
$$
 \phi_j=D\chi_j,\qquad S_j=\{(+,j),(-,j+\eta)\}.
$$
The $\phi_j$ are orthogonal by the character identity and are orthogonal to $w$ by the support of $A(Dw)$. Reindex the minus outputs by adding $\eta$, which cancels $R$. At every frequency with first bits $00$, the terms $Aw,A(Dw),A(D\chi_j)$ vanish. The remaining term $\pm\beta A\chi_j/8$ gives opposite spikes $\pm G$ at $S_j$, with $G=\beta d/8$. Off those two frequencies in the respective rows, the other terms have magnitude at most
$$
           2\sqrt d\,[\alpha(|c_j|+1/8)+\beta|c_j|]<1/2 .
$$
Also $\|Tw\|_\infty\le2\sqrt d(\alpha+\beta)<1/2$.

For **any** input $z$ the half-difference at $S_j$ equals $\beta\langle \phi_j,z\rangle$. If both new magnitudes are at most $G/2$, taking this difference on $v_j-z$ shows
$$
                   \|v_j-z\|_2\ge\frac{G}{2\beta\sqrt d}
                                  =\frac{\sqrt d}{16}.             \tag{2}
$$
For the actual excess $e=Tv_j-\operatorname{clip}_{[-1,1]}(Tv_j)$ we have $\|T^\top e\|_2/\|e\|_2=\sqrt{2d}\,\beta=o(1)$, since $e$ is proportional to the signed pair. The small quantity comes from two different output indices despite the orthogonality of the two bank rows.

## One row and a small coset

Fix any even $q\ge2$ and write $\rho=2^{-q}$. Use labels $(z,b,x,y)$ with $z=(z_1,z_2)$ in two halves of $q/2$ bits, one bit $b$ and $x,y$ of $r$ bits. Thus $d=2^{q+1+2r}$. Put $B=\{z=0\}$, of size $\rho d$. Use a positive bank row with entries
$$
           u_B=g/d,\qquad
           u_{B^c}=\sqrt{\frac{1-\rho g^2/d}{(1-\rho)d}} .
$$
Its norm is one and $\sqrt d\|u\|_\infty\le(1-\rho)^{-1/2}$. Write $\beta$ for the rounded $V$ value on $B$ and $\alpha$ for the value elsewhere. Then $\beta\sim e^{-4}g/d$, $\alpha\sim e^{-4}/\sqrt{(1-\rho)d}$, and every test has norm tending to $e^{-4}$.

Take $w=(-1)^{b+x^\top y+z_1^\top z_2}$. For each frequency $j$ on the $(x,y)$ bits take $\phi_j=1_B\chi_j(x,y)$. There are $\rho d/2$ choices, mutually orthogonal with squared norm $\rho d$. Summing over $b$ gives $\langle w,\phi_j\rangle=0$. Put
$$
            S_j=\{(h,0,j):h\in\mathbb F_2^q\}.
$$
The image $Tw$ is supported on the frequencies with $b$-bit one. Its peak is at most $2^{r+1}\alpha(2^{q/2}+1)<1/2$ eventually. Indeed replacing $\beta$ by $\alpha$ gives an ordinary sign transform of magnitude $2^{q/2}$ on the $z$ bits before multiplying by $\alpha$, and changing back costs at most $\alpha$ there. Meanwhile $T\phi_j$ is $\beta\rho d$ on $S_j$ and zero elsewhere. Thus $G=\beta\rho d/8$.

For any $v$ the mean of $Tv$ on $S_j$ is $\beta\langle\phi_j,v\rangle$ by character orthogonality on $z$. Reducing those magnitudes to at most $G/2$ requires distance at least $\sqrt{\rho d}/16$ from $v_j$. Now $\|T^\top e\|_2/\|e\|_2=\sqrt d\,\beta$ for the clipping excess, by the same mean identity.

The dependence on the light entries is real. For a single row on full support, $\|T^\top e\|_2\ge\sqrt d\,\min_i |V_i|\,\|e\|_2$ by orthogonality. A uniform positive lower bound on $\sqrt d |V_i|$ precludes this particular small ratio for errors supported on the physical outputs alone.

## One subtotal on the actual trial

Use the [dense trial and its copies](../hs-actions/dense.md#scored-motion-with-no-wide-output-test), with $M=2md$, $h=M/d$, multiplicity $P_0$, density $s=P_0hd$ and total kernel side $n=\widetilde O(d)$. Work on one copy of the bin containing $2\mu$, with all other trials zero. Since $L=0$, the stored residual is $q_{\rm trial}=-(\lambda'/\omega)v$ with $|\lambda'/\omega|\le5/8$ by the bin and rounding bounds. Denote the exact linear assignment by $X(v)$. Use the option of one extra tied copy of each register throughout the [compiler](../hs-actions/dense.md#compiling-linear-constraints).

For $v=w$ the exact assignment is boxed. Let $I$ be the positions containing unscaled copies of $w$ from the primary register and its repeated packets. They have equal multiplicity for every input coordinate, and $|I|\ge s$. All other entries have magnitude strictly below one. The total squared norm outside $I$ is at most $|I|/3+O(hd)+1$. The primary halving chains give the first term. The residual and its packet, the tests and their chains cost $O(hd)$ including copies. The scaled internal arithmetic costs at most one. Thus the norm outside $I$ squared is at most $(1/3+o(1))|I|$, since $P_0$ tends to infinity.

Use $X(w)$ in the [initial subtotal call](lift.md#one-signed-subtotal-despite-bad-edge-information), filling its measurement registers truthfully, with no errors and all gray scale flags clear. Its length meets the initial promise before any allowed loss. At scale $a=1/2$ exactly $I$ is set and $a^2|I|=|I|/4$. At $a=1$ no bit is set. At any smaller dyadic scale the contribution from $I$ is at most $|I|/16$, and the other set bits contribute at most $(1/3+o(1))|I|/4$ since they require magnitude at least $2a$. Thus $1/2$ is selected.

The signed adjacency argument in that call gives signs $z'$ agreeing, up to one reversal, with $X(w)$ on all but $o(|I|)$ of $I$. Use that orientation, reversing all assignments if necessary. Define $f(v)=(z')^\top X(v)$ with $z'$ zero off $I$. Then
$$
            f(w)=(1-o(1))|I|,\qquad
            |f(\phi_j)|=o(|I|)\quad\text{uniformly in }j .
$$
The latter follows from equal multiplicities, $\langle w,\phi_j\rangle=0$ and the unit peak of $\phi_j$. The actual subtotal is $f(v)=|I|/4$. In (1) take
$$
       c_*=\frac{|I|}{4 f(w)},\qquad
       c_j=c_*-\frac{f(\phi_j)}{8 f(w)} .
$$
All points now have exactly this subtotal. In particular $X(v_*)$ is a boxed survivor. The candidates $X(v_j)$ are exact kernel vectors with squared length at least $s/64$ eventually from the primary packets. Their only excess beyond $1/2$ comes from the exceptional outputs and their copies and halving chains. Even at the larger main peak $O(g)$ the internal signals stay below $1/2$ by linearity and the common scaling. Summing a geometric series of $p$-th powers gives
$$
           \|(|X(v_j)|-1/2)_+\|_p=O_q(g)
                        =o\big(n^{1/p}/(\log n)^b\big)
$$
for every fixed $b$. A common division by a polylogarithmic factor scales the spikes and the motion needed to halve them by the same factor.

## Retrying, and extra tests that help

In either family the tests on $S_j$ are exactly zero for every other candidate. For a linear combination of $t$ different candidates with coefficients $a_j$ and test peak at most $B_0$, therefore $|a_j|\le B_0/G$ for each $j$. Its input length is at most $tB_0\sqrt d/G$. This proves the span assertion and still permits a fresh choice after any polylogarithmic number of exclusions of the previous exceptional outputs. It says nothing about a decoder introducing other directions. Here the known $w$ itself already gives one.

For a polylogarithmic bank, orthonormalizing its rows costs $O(m^2d)$ exact-real operations by Gram–Schmidt. Testing the resulting bank can expose a nearly cancelling difference at a common Walsh index. In the two-row example the input rows are already orthonormal. One can instead read $R$ as the sign of their pointwise product and use the unit vector proportional to $u_+-R\odot u_-$, namely $D/\sqrt d$. In the one-row example use $1_B/\sqrt{\rho d}$. These additional tests give magnitude $\sqrt d/8$ or $\sqrt{\rho d}/8$ respectively on a candidate at the matching frequency. The contribution from $w$ vanishes there. Even one such magnitude violates the fixed moment allowance for $p\ge4$ at side $\widetilde O(d)$. The new rows are formed in linear work and give one more Walsh transform, costing $O(d\log d)$ here. Both examples admit these special choices. The argument does not find a small sufficient list of additional tests on a general supplied table.

## Integer check of the exceptional sets

Use $r=4$ and $q=2$ in the one-row case. This checks the identities with integer levels $\alpha=2,\beta=1$ on $8v_j=2w+\phi_j$. It omits normalization, the walk, the compiler and the asymptotic estimates.

~~~sh
python3 -B - <<'PY'
def walsh(a):
    a = a.copy()
    h = 1
    while h < len(a):
        for k in range(0, len(a), 2*h):
            for i in range(k, k+h):
                a[i], a[i+h] = a[i]+a[i+h], a[i]-a[i+h]
        h *= 2
    return a

def chi(i, j):
    return (-1)**((i & j).bit_count() % 2)

def F(y):
    return sum((0, 2, 3, 1)[(y >> h) & 3] << h for h in (0, 2))

for m, d in ((2, 1024), (1, 2048)):
    w, mask, V = [], [], [[] for _ in range(m)]
    for i in range(d):
        a, b, x, y = i >> 9, (i >> 8) & 1, (i >> 4) & 15, i & 15
        if m == 2:
            D = (-1)**a * chi(x, y)
            w.append((-1)**b * chi(x, F(y)))
            mask.append(D)
            V[0].append(2+D)
            V[1].append((-1)**a * (2-D))
        else:
            w.append((-1)**(b + (a == 3)) * chi(x, y))
            mask.append(int(a == 0))
            V[0].append(1 if a == 0 else 2)
    if m == 2:
        assert sum(u*v for u, v in zip(*V)) == 0
    size = sum(t*t for t in mask)
    hot = set()
    for j in range(256):
        phi = [u*chi(i, j) for i, u in enumerate(mask)]
        v = [2*u+t for u, t in zip(w, phi)]
        assert sum(u*t for u, t in zip(w, v)) == 2*d
        assert sum(u*t for u, t in zip(phi, v)) == size
        expect = ({(0,j):size, (1,j+512):-size} if m == 2 else
                  {(0,j+512*h):size for h in range(4)})
        assert hot.isdisjoint(expect)
        hot.update(expect)
        for r, row in enumerate(V):
            z = walsh([u*t for u,t in zip(row,v)])
            for k, val in enumerate(z):
                if ((k-512*r) >> 8 == 0 if m == 2 else (k & 256) == 0):
                    assert val == expect.get((r,k), 0)
                else:
                    assert abs(val) < size
    print(m, d, len(hot), size)
PY
~~~

Expected lines are `2 1024 512 1024` and `1 2048 1024 512`.
