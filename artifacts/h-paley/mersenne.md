# The powers of two have no extra symmetries

Let $q=2^p-1$ be prime, $p\ge7$, and use the marked dephased Paley core
$A_{rj}=\chi(j-r)-[j=r]$. Write $H=\{2^i:i\in\mathbb F_p\}$.
Here $p$ is prime, $2$ has order $p$ modulo $q$, and $H$ consists of squares.

**Claim.** Suppose two ordered panels are each an affine copy of $H$, with arbitrary nonzero scale allowed when specifying the copies. If the full column pattern histograms agree, the matching is square-affine. The same holds for two affine copies of $\{0\}\cup H$, even without marking the center of either copy. In particular, a reflection of the powers of two fails for every Mersenne exponent $p\ge7$.

This concerns matchings *within* these families. The other panel is assumed to have the stated form. The result gives no uniform upper bound for arbitrary panels.

Translate and square-scale the panels to $sH,tH$ with $s,t\in\{1,-1\}$, retaining zero in the second version. Index $sH$ by $i\in\mathbb F_p$. Rotations $i\mapsto i+b$ preserve the histogram by multiplying the columns by $2^b$.

## The signs of Mersenne differences

Put $m=(p-1)/2$ and $L=\{1,\ldots,m\}\subset\mathbb F_p$. For $0<i<p$,
$$
 \chi(2^i-1)=+1\quad\Longleftrightarrow\quad i^{-1}\in L.
$$

In fact for $1\le a<b$ coprime, put $M_i=2^i-1$. The Jacobi symbol $(M_a/M_b)$ is positive exactly when the least positive inverse of $a$ modulo $b$ is at most $b/2$. This holds for $a=1$. Otherwise quadratic reciprocity and $M_b\equiv M_{b\bmod a}\pmod{M_a}$ negate the symbol on replacing $(a,b)$ by $(b\bmod a,a)$. The inverse test also flips. If $u,v$ are the least positive inverses of $a$ modulo $b$ and $b$ modulo $a$, respectively, then $au+bv=ab+1$. Exactly one of $u\le b/2$ and $v\le a/2$ holds. Both weak inequalities contradict the sum, while both strict reverse inequalities give $au+bv\ge ab+(a+b)/2>ab+1$.

## A diagonal pattern that detects reversal

Assume $p\ge13$ through the proof for the panels without the center. We handle $p=7$ separately below. There is no intervening Mersenne exponent since $2^{11}-1=23\cdot89$.

Write $D_s$ for the support of the positive signs in column $s$ on rows $sH$.
Then $D=D_1=-L^{-1}$ and $D_{-1}=-D$, using pointwise reciprocals and negations. In particular $D\sqcup(-D)=\mathbb F_p\setminus\{0\}$.

The set $-D$ is **not** a translate of $D$. Indeed if $-D=D+a$, the recurrence
$$
 1_D(i)+1_D(i-a)=1-[i=0]
$$
forces $D=\{a,3a,\ldots,(p-2)a\}=-2aL$. Hence some $u\ne0$ has $u/L=L$, where $u/L=\{u/x:x\in L\}$. This is impossible. If $x,2x,\ldots,2^b x\in L$, the least positive representative of $u/x$ is divisible by $2^b$, since halving an odd residue gives a representative outside $L$. Taking $x=1$ forces $u$ to be exactly the largest power of two $A\le m$. Taking $x=3$ makes the representative $y$ of $u/3$ divisible by the largest power of two $B\le m/3$. Since $m\ge6$, $B\ge2$. Now $3(y/B)\equiv A/B\pmod p$ with both sides positive and below $p$ since $3m/2<p$. This would make a power of two divisible by three.

The only affine map $i\mapsto ci+b$ of $\mathbb F_p$ preserving $D$ is the identity. If $cD=D+b'$ with $b'\ne0$, both $D$ and $D+b'$ are skew, meaning each contains exactly one of $i,-i$ for every nonzero pair and misses zero. Comparing their complements gives $D+2b'=(D\cup\{0\})\setminus\{b'\}$. Thus in the cyclic order of step $2b'$ the set $D$ is one interval, whose reversal is a translate. This contradicts the preceding paragraph. So $cD=D$, giving $cL=L$ on taking reciprocals, and $c=1$ since $\sum_{x\in L}x=m(m+1)/2\equiv-1/8\not\equiv0\pmod p$.

## Why the full histogram remembers the diagonal

For a word with plus support $W\subseteq\mathbb F_p$, let $h_s(W)$ be its multiplicity on $sH$. Form
$$
 F_s(W)=h_s(W)+h_s(W^c)-h_s(-W)-h_s((-W)^c).
$$
Inversion $j\mapsto 1/j$ takes every nonzero column outside $sH$ to its reflection up to a common sign on that column, since
$\chi(1/j-s2^{-i})=-\chi(j)\chi(s)\chi(j-s2^i)$.
Column zero is constant. Hence off-diagonal columns cancel. The remaining columns are exactly the rotations of $D_s$, all distinct. At weight $m$, $F_s(W)=1$ precisely for translates of $D_s$ and $-1$ precisely for translates of $-D_s$. The two orbits are disjoint by the preceding proof.

Let $G_s$ be the group of permutations of exponent positions preserving $h_s$ and let $P$ denote its subgroup of $p$ rotations. An element normalizing $P$ has the form $i\mapsto ci+b$ since it conjugates translation by one into translation by $c$. Remove $b$ by a rotation. Multiplication by $c$ commutes with reversal, so preserves $F_s$ and takes $D_s$ to a translate of itself. Thus $c=1$ by the diagonal argument. The normalizer is just $P$.

It follows elementarily that $G_s=P$. There are $|G_s|/p$ conjugates of $P$, disjoint outside the identity. Their nonidentity elements are $p$-cycles, fixing no point. The remaining $|G_s|/p$ elements contain each point stabilizer, and each stabilizer has that very size by transitivity. All stabilizers coincide, so fix every point and are trivial.

An isomorphism between $h_1$ and $h_{-1}$ would conjugate $P$ to $P$, hence would be affine in the exponent. After removing the shift, its slope must be $-1$ since it maps the translates of $D$ to the translates of $-D$ by $F_s$. But the triple $(1,2,4)$ would then go to $(-1,-1/2,-1/4)$, a square-scaled copy of the negated triple up to reordering. The original triple is cyclic in the tournament of square differences since $1,2,-3$ are squares, the last by the Mersenne difference formula with $i=2$.

For any three rows $U$, let $T(U)$ be their common plus count. Expanding $8T$ into signs, the single and pair sums contribute $-6$ and the triple sign sum differs from the ordinary cubic character sum by its three diagonal terms. These total $3$ for a cyclic triangle and $-1$ for a transitive triangle. Negation of all labels negates the ordinary character sum and leaves the diagonal total unchanged, hence
$$
 T(U)+T(-U)=
 \begin{cases}
 (q-3)/4 &\text{for a cyclic triangle},\\
 (q-7)/4 &\text{for a transitive triangle}.
 \end{cases}
$$
For $(1,2,4)$ this sum is odd. This rules out the proposed isomorphism and proves the claim on $sH$.

## The order-128 case

At $p=7$ the diagonal is reversible. We can test the normalizer directly by three-way plus counts. For $s=\pm1$ define $t_s(c,j)=T(s,s2^c,s2^{cj})$. Count the common plus columns for $c=1,\ldots,6$ by testing the 127 possible columns. This gives
$$
\begin{aligned}
  (t_1(c,2))_c&=(13,14,14,14,14,13),\\
  (t_{-1}(c,2))_c&=(18,17,16,16,17,18).
\end{aligned}
$$
A symmetry normalizing rotations must have slope $1$ or $-1$. But $t_1(1,3)=14$ and $t_1(-1,3)=16$. On the negative orbit these two counts are interchanged. This excludes slope $-1$ on both signs. The normalizer and group count above therefore give just the rotations. Any isomorphism between the signs would again have to normalize rotations, impossible since the displayed lists are disjoint.

## Adding an unmarked center

On $\{0\}\cup sH$ the stabilizer of zero consists exactly of the $p$ rotations by the result on $sH$. If some symmetry moves zero, the group is transitive and acts sharply doubly transitively on $n=p+1$ points. This forces $n$ to be a power of two. Indeed each distinct pair has a unique swapping element, which is an involution since its square fixes both points. Every involution is fixed-point-free by parity and the two-point stabilizer property. Counting swapped pairs gives $n-1$ involutions. There are exactly $n-1$ fixed-point-free elements since the $n$ point stabilizers of size $n-1$ intersect only in the identity. Two distinct involutions have fixed-point-free product as otherwise they swap the same pair. Thus the involutions and the identity form a group of exponent two, hence a vector space over $\mathbb F_2$. Since $p=n-1$ is prime and $p\ge7$, this would force $p\equiv7\pmod{12}$.

A parity test on triple counts rules this out. For $a=2^i$ with $0<i<p$, let $\alpha$ be its square root in the square subgroup. Then
$$
 T(0,1,a)\text{ is odd}\quad\Longleftrightarrow\quad\chi(1+\alpha)=+1.
$$
To see this, replacing $a$ by $1/a$ preserves both sides, so take $1-a$ square with square root $\beta$ itself square. The involution $x\mapsto(x-a)/(x-1)$ permutes common plus columns. The two fixed points are $1\pm\beta$, and only $1+\beta$ can work since $x-1$ must be square. It works exactly if $1+\beta$ is square, as $x-a=\beta(1+\beta)$. The identity
$(1+\alpha+\beta)^2=2(1+\alpha)(1+\beta)$ proves the test.

Now $\alpha=2^{i/2}$ with the exponent computed modulo $p$. Since $1+\alpha=(a-1)/(\alpha-1)$, the Mersenne difference formula makes the test equivalent to the least residues of $i^{-1}$ and $2i^{-1}$ lying in the same half of $\mathbb F_p^\times$. Exactly $2\lfloor p/4\rfloor$ positions work. The counts at $s=-1$ have the same parity by the transitive triangle formula, since zero is at one end of each triangle.

If the group were doubly transitive, each pair would lie in $2\lfloor p/4\rfloor$ triples having an odd common plus count. Thus
$\binom{p+1}{2}2\lfloor p/4\rfloor$ would be divisible by three. It is $2\pmod3$ for $p\equiv7\pmod{12}$. Therefore zero is fixed. The full group has zero as its unique fixed point, so every isomorphism between two such augmented panels maps center to center. Restriction to the remaining rows finishes the proof.

## Small example and scope

At $p=13$, $q=8191$, one has $D=\{2,3,4,5,6,12\}$. The obstruction $u/L=L$ already fails because $u=4$ but $4/3\equiv10\notin L$. The counts on $(1,2,4)$ and its negation are $1028$ and $1019$. At $p=5$, the power orbit has order five and its reflection really does preserve the histogram even with zero added. At $p=7$ the diagonal test alone does not rule out reflection, although the triple counts do. This is a statement about a particular logarithmic family, not a worst-case bound.

### Replay and a boundary outside the family

Run `python3 -B artifacts/h-paley/mersenne.py`. The [replay](mersenne.py) checks the Jacobi identity for all coprime $1\le a<b\le80$, then direct square indicators at $p=3,5,7,13,17,19$. The full word comparison runs through $p=13$.

The Mersenne restriction matters for extrapolating a universal eight-row rule. Take $q=463$ and $h=34$ of order seven. The row labels
$$
 (0,1,34,230,412,118,308,286)
 \quad\text{and}\quad
 (0,1,286,308,118,412,230,34)
$$
give the same histogram by direct enumeration in the replay. The reflection fixes 0 and 1, so is not affine. This is an exact counterexample to an eight-row bound over all primes $q\equiv3\bmod4$. It places no lower bound on the Mersenne case.
