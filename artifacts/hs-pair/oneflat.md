# What breaks if the second flat input is removed?

The [placement test](degree.md) can request a different parity at each private input site **before** seeing the mask. Could one projected response of a single flat signing do this, possibly after lifting into a much larger sign Hadamard? Could the mask even choose which half is used?

## The projection being tested

Let $F$ vary over all raw sign Hadamards of dyadic order $n\ge4$. Let $M(F)$ be an arbitrary raw order-$D$ sign Hadamard for each $F$, with $D$ sufficiently large. Call $s\in\{\pm1\}^D$ good for $F$ when
$$
          \|M(F)s\|_\infty\le\sqrt{2D\ln(4D)} .
$$
Suppose a **fixed** real $2\times D$ matrix $L$ and two functions of the word alone satisfy
$$
     L M(F) s=b(s)+ F_{[2],:}\,z(s) \qquad\text{whenever $s$ is good for $F$}.   \tag{1}
$$
Here $[2]$ means any two fixed distinct rows of $F$. There is no linearity requirement on $b$ or $z$. One may fix all other tables in a sum of private products with only one term from this factor. The hypothesis must hold for **every** good word, as in a proof using the peak guarantee alone.

1. If $z(s)$ has integer entries of fixed prescribed parity at each site, those parities must all agree. Even a nonlinear Hadamard construction cannot force a proper nonempty prescribed odd set in (1).
2. Suppose instead $z(s)$ is a signed indicator of exactly $h$ sites, $0<h<n$, with the sites allowed to depend on $s$. Then **$h=n/2$**. On almost all words, the choice has to take precisely one signed member of each pair of some fixed perfect matching. Moreover if the entries of $M(F)$ are affine in $F$, **no such $h$ is possible**. This includes any one-private-entry-per-lifted-cell construction.

The conditions on the private word are required only on good responses. These restrictions leave open nonlinear combinations of responses, additional information from reads, different terms from the same factor and dependence of the measurement on the returned signs.

## Good words already force a matrix identity

Uniform random signs are good with probability $1-o(1)$ for every fixed $F$. Here we need a vanishing failure probability, so we record the elementary extra factor. For one row let $q$ be the first integer above $\sqrt{2D\ln(4D)}$ with parity $D$. By the factorial bounds in Stirling's formula its point probability is at most
$$
      O(D^{-1/2})\exp(-q^2/(2D)).
$$
Indeed $q=o(D)$, and the binary divergence from a fair coin at bias $q/D$ is at least $(q/D)^2/2$ in natural units by two differentiations. Subsequent point ratios are at most $(D-q)/(D+q+2)$. Sum the geometric bound on both tails and union over $D$ rows to get $O(1/\sqrt{\ln D})$. Also a nonzero multilinear polynomial of degree at most $p$ is nonzero on at least $2^{-p}$ of the cube. Fix all variables outside a largest monomial and vary those in it.

For any $F$ flip just column $j$. Subtraction of the first equation of (1) gives $z_j(s)$ as a linear form on the intersection of their good sets. It is the same form for every such pair since any four tables have more than half the cube in common, and nonidentical linear forms cannot agree there. Call its row vector $R_j$.

One must not union-bound over all $n$ coordinates. Instead average over the uniform distribution on all $F$. For $1-o(1)$ of words $s$, more than half the tables accept $s$. For each such $s$ the accepting tables contain an edge of **each** column-flip involution. Thus $z(s)=Rs$ on this one large set. Compare (1) at any two tables on their good intersection with this set to get an equality of linear maps. Consequently there is a fixed $C$ with
$$
                         L M(F)=C+F_{[2],:}R                         \tag{2}
$$
for every $F$. This identity now holds on **all** words.

The row Gram of the left side is fixed. Average the Grams for $F$ and $-F$ to see that $F_{[2],:}RR^\top F_{[2],:}^\top$ is fixed. Any sign word occurs at the first private row, so $RR^\top$ is diagonal, by averaging the quadratic form against pairs of distinct signs. The off-diagonal entry of the two-row Gram vanishes by a row flip. The pointwise product of the two private rows can be any balanced sign word by permuting columns, so the diagonal of $RR^\top$ is constant. Thus
$$
                             RR^\top=c I_n .                         \tag{3}
$$

For the fixed-parity claim, each input coordinate has an edge inside the large set where $z(s)=Rs$. The two integer outputs agree modulo two, so $R$ has integer entries. Each output parity is the sum modulo two of its row of $R$, hence of the squares in that row, namely $c\bmod 2$.

## What happens if the word chooses its own sites?

For ternary outputs of constant weight $h$, the equations $(R_j s)^3=R_j s$ and $\|Rs\|^2=h$ extend from the large set to the entire cube by the polynomial observation. Thus $c=h/n$ by averaging. Every row of $R$ has half-integer entries by comparing flips, and has absolute sum at most one by maximizing over signs. Since $0<c<1$, a row can only have two entries $\pm1/2$. A single such entry would give a noninteger output. Hence $c=1/2$ and $h=n/2$.

Two of these rows cannot overlap in exactly one place since they are orthogonal. Also $R^\top R$ is diagonal by the fixed-norm equation, so every two-position support must be used by a second row to cancel the off-diagonal product. By orthogonality there can be no third. This proves that $R$ is made of disjoint two-by-two Walsh matrices divided by two, up to signed permutations and zero columns. For instance $(s_1+s_2,s_1-s_2)/2$ has exactly one signed nonzero. The pairs of private coordinates are fixed even though the active sites can change. We will call this a signed transversal.

## The affine obstruction

Suppose $M(F)$ is affine in the entries of $F$ on the sign Hadamard family. For each fixed physical row $r$ define $x(F)=R M(F)^\top e_r$. This is an affine vector and **always** a signed transversal, since the classification is valid on the whole cube. By multiplying (2) on the right,
$$
          F_{[2],:}x(F) = D L e_r - C M(F)^\top e_r
$$
is also affine.

Write $x_j(F)=a_j+\sum_{k,l}T_{j,k,l}F_{kl}$. In each of the two outputs the quadratic part is even under $F\mapsto-F$, so it must be constant. For any $k$ choose one measured row $i\ne k$. Apply independent row flips to $F$, multiply by the two sign variables at $i,k$ and average. This kills the constant and yields
$$
                 \sum_{j,l}F_{ij}T_{j,k,l} F_{kl}=0.
$$
Now average against any two distinct **column** signs at $j,l$. This leaves
$$
             F_{ij}T_{j,k,l} F_{kl}+ F_{il}T_{l,k,j} F_{kj}=0.
$$
The balanced word of row products can agree or disagree at these sites since $n\ge4$. Both coefficients vanish. The remaining diagonal $T_{j,k,j}$ is orthogonal as a function of $j$ to every balanced word, hence constant, say $w_k$. Therefore $x(F)=a+F^\top w$.

If $w\ne0$, the fixed norm of $x$ and independent column flips force $a=0$, since any sign vector can be placed in any column. But the permutations of $F^\top w$ would then all have to be signed transversals. Place two active sites in the same pair for a contradiction. Thus $x$ is constant. Doing this for every $r$ shows $M(F)R^\top$ is constant. This contradicts (2) multiplied on the right by $R^\top$, whose variable part is $F_{[2],:}/2$.

**Boundaries.** Full support is possible with $M(F)=F$ and $L$ selecting two rows. A single measured output can encode a prescribed subset. Sign columns of a raw Walsh with first row all ones by the entries of private row one at just those sites, using public signs elsewhere, and read its first output. Take $b$ to be the public part. In contrast, given the same mask on two inputs $\mathbf1$ and a relative sign vector $u$, the half-difference of their responses under $F$ is $F(\mathbf1_{\{u=-1\}}\odot s)$ for **all** rows. This is the extra freedom in the two-input test. Good words having high probability does not itself give a deterministic way to find one.

## Even choosing one per pair has a cost if the product must be known

Here the problem is different. Supply the raw $n\times n$ table $F$ by scalar reads and require the algorithm to return **both** a signed transversal $z$ of a fixed matching and $Fz$ exactly. This costs $\Omega(n\log^2 n/\log\log n)$ worst-case deterministic adaptive reads along $n=2^{8p}$, with unrestricted computation. In fact allow any fixed nonempty family of at most $2^{(1-c)n}$ half-supports, for any constant $0<c\le1$, and let the algorithm choose both support and signs. A matching has $2^{n/2}$ choices.

Here is the modification of [the two-value proof](../hs-transcripts/two-values.md). Use its $p$ binary layers, line length $h=2^{7p}$ and final line Walsh, with a public column permutation. First fix the entire wiring in internal coordinates. Choose $\epsilon>0$ so small that $H_2(\epsilon)+\epsilon\log_2 3<c$, with $H_2$ binary entropy. For $k=\lfloor\epsilon n\rfloor$, among all ternary words at most
$$
                         (p+1)\binom nk 3^k
$$
have at most $k$ nonzeros at some prefix. Specify containing sites, invert that prefix and project the resulting $k$-space to $k$ independent coordinates. For each such word of weight $n/2$, an independent uniform column permutation puts it on an allowed support with probability at most $2^{(1-c)n}/\binom n{n/2}$. A union bound followed by averaging fixes **one** public permutation for which, except with probability $2^{-\Omega_c(n)}$ over the wiring, every allowed signed word is spread at every prefix.

For clarity, the remaining steps cost the same as there. In its real entropy gain use $\delta=\epsilon/4$ in place of $1/128$, choosing the small mutual information cutoff as a function of $\delta$. At least a $\delta$ fraction of pairs have a line with nonzero mass at least $\delta$. The alphabet up to the last binary layer lies in $[-2^p,2^p]\cap\mathbb Z$. Thus the [type bound](../hs-transcripts/path-spread.md#entropy-in-the-moving-labels) for each fixed word, with $M=2^{p+1}+1$, gives
$$
         \mathbb E 2^{(n/2)\sum_i J_i}\le 2^{O(pnM^2\log(h+1)/h)}=2^{o(n)}
$$
for the average pair divergences $J_i$ in the cited proof. Union over at most $3^n$ words, so their sums are all at most $\delta\kappa p/16$ except with probability $2^{-\Omega_c(np)}$, where $\kappa>0$ is the gain there. On the joint good event, of probability at least $1/2$, the recurrence $H_{i+1}\ge H_i+\delta\kappa-2J_i$ gives average empirical entropy $\Omega_c(p)$ at all prefixes in the second half, after losing at most one bit to symmetrization. Condition on that event. The signed word is fixed at each successful leaf even when the support is chosen adaptively. The [two-draw bound](../hs-transcripts/path-spread.md#reading-the-two-draw-bound-with-empirical-entropy) therefore forces the stated probe cost for an always correct algorithm, with $m=7p$ and at most one bit of conditioning loss.

Allow **all** half-supports and the product problem collapses. Read two distinct full rows $f,g$ and take $z=(f+g)/2$. They agree in exactly half the sites, and $Fz$ is supported on the two known rows with value $n/2$ at each. These large peaks are allowed in the product problem. Neither the lower bound for reporting nor this shortcut settles mask-only HS.

[Exact checks](oneflat.py) cover the two-row linear constraints at order four, classification on small cubes and the difference between a matching and a free half.
