# One read outside the support can decide how to sign every pair

The [learned-policy example](learning.md#the-only-optimal-read-has-zero-input-weight) uses a promise on 128 tables. Here the only information is a transcript of scalar entries of a raw sign Hadamard. The upper bound holds for **every** completion. The lower bound uses explicit completions that keep the same answers even when the next reads are adaptive.

Let $n=4^r$ with $r\ge1$ and $d=64n$. Take one input equal to one on $2n$ active columns and zero elsewhere. There is a transcript after which

* one further read on a zero-weight column suffices for the [sharp HS bound](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md),
* every deterministic selector restricted to further reads on active columns needs at least
  $$
                  n-\sqrt{4n\ln(4d)}
  $$
  reads in the worst case, with arbitrary computation allowed.

This gives one versus $\Omega(d)$ in remaining work. The initial transcript costs $\Theta(d^2)$ reads. A selector starting from scratch can choose different observations.

## The transcript

Write $V=\mathbb F_2^{2r}$ and $\chi_j(t)=(-1)^{j\cdot t}$. Split rows into four slices indexed by $k=0,1,2,3$, each with $N=16n$ positions $a=(t,b,c,h)$ for $t\in V$, bits $b,c$ and $h\in\mathbb F_2^2$ indexed by $0,1,2,3$. Use four permutations of $V$. Take $L_0=L_3$ to be the identity, $L_1$ a cyclic rotation of the bits and $L_2$ translation by the first basis vector.

On one slice take the Walsh basis on $a$, making the following modification. In the functions with $(b,c)$ factor $(-1)^c$ only, replace $t$ by $L_h t$. This is still an orthogonal sign basis. Different $(b,c)$ characters ensure orthogonality across the four groups, and the modified group just permutes its positions $(t,h)$.

Reserve the following set $R$ of $2n+2$ basis functions, with $j\in V$.
$$
 g=1,\quad u=(-1)^{h_1},\quad
 p_j=(-1)^c\chi_j(L_h t),\quad q_j=(-1)^b\chi_j(t).
$$
Let
$$
 F(t)=(-1)^{t_1t_2+\cdots+t_{2r-1}t_{2r}},\qquad f(a)=(-1)^b F(t).
$$
Every Walsh coefficient of $F$ in the unnormalized transform has magnitude $\sqrt n$, by multiplication of the two-bit transforms of $(1,1,1,-1)$. Thus $f$ lies in the span of the $q_j$ and has nonzero inner product with each.

Use the following disjoint physical columns. A tuple lists the entries of one column on the four slices.

1. For every basis function outside $R$, read all four tensor columns obtained by multiplying it by each column of the order-four Walsh matrix across slices. Read the all-ones column $(g,g,g,g)$ too.
2. For each $j$ use two active columns indexed by $v=0,1$. Their base values are
   $$
            (p_j,(-1)^v p_j,p_j,(-1)^v p_j).
   $$
   Read these values everywhere **except** on slices 0 and 1 at positions where $p_j=q_j$.
3. On one more column, called the marker, read the common entries of
   $$
           M_0=(f,g,-g,u),\qquad M_1=(g,f,-g,u).
   $$
   This reads slices 2 and 3 and the positions with $f=1$ in slices 0 and 1.

Leave all remaining columns unread.

## What orthogonality forces

For any completion the active and marker columns belong to the span of $R$ on **each slice**. Indeed for every excluded basis function all four Walsh combinations of its slice inner products vanish by step 1.

On slice 0 or 1 the difference between an active column and its base is supported where $p_j=q_j$. Multiplication by $p_jq_j$ therefore fixes the difference. We show that the only such vectors in the span of $R$ are multiples of $p_j+q_j$.

Multiplication by $p_jq_j$ carries the $(b,c)$-constant part to the absent character $(-1)^{b+c}$, so this part vanishes. It exchanges the $(-1)^c$ and $(-1)^b$ parts. If the former part is $\sum_\ell\alpha_\ell p_\ell$, the latter is therefore
$$
         (-1)^b\chi_j(t)\,G(L_h t),\qquad
         G(t)=\sum_\ell\alpha_\ell\chi_{\ell+j}(t).
$$
The latter belongs to the span of the $q_\ell$, so $G(L_h t)$ is independent of $h$. Invariance under cyclic rotation and translation by the first basis vector implies invariance under translation by every basis vector. Thus $G$ is constant and only $\alpha_j$ can survive. This proves the assertion. Since the new entries are signs, the only possible change replaces $p_j$ by $-q_j$, retaining the slice factor $(-1)^v$ when present.

On either of the marker's first two slices the value is one for every $t$ at the $b$ giving $f=1$, for all $h,c$. Varying $c$ forces the $p_j$ part to vanish, and varying $h$ kills the coefficient of $u$. The slice is $\alpha+(-1)^b B(t)$, hence $\alpha+(1-\alpha)f$ by the observed ones. Where $f=-1$ the value $2\alpha-1$ must be a sign, leaving just $f$ or $g$. Orthogonality to $(g,g,g,g)$ requires exactly one of each. Read the marker on slice 0 at $t=h=0,b=1,c=0$ to distinguish $M_0$ from $M_1$.

If the marker is $M_i$, no active column can change on slice $i$. Such a change would give a nonzero inner product with $f$ there, while every other slice contributes zero to the inner product with the marker. On slice $1-i$ both columns of a pair make the same choice. Otherwise their inner product on that slice changes from $\pm N$ to zero while the other slices are fixed, contradicting orthogonality.

Return signs $F(j)$ and $(-1)^i F(j)$ on pair $j$. The slice with unknown choices cancels pair by pair. Every nonvanishing slice has raw peak $2\sqrt n$ by the Walsh calculation for $F$ evaluated at $L_h t$. This gives peak $\sqrt2$ after dividing by the input norm $\sqrt{2n}$.

## Realizing all independent choices

For either $M_i$ we can independently replace $p_j$ by $-q_j$ for any subset of pairs on slice $1-i$. Here is a completion argument that also proves the transcript exists.

On each slice start with the orthogonal sign basis $R$ for its span. On slice $i$ replace the $q_j$ basis by $q_j F(t)$, an orthogonal basis of the same span containing $f$. On slice $1-i$ negate $q_j$ for every replacement. Thus each slice has a basis containing the required active characters up to their $v$ factors, together with $g$ and the needed marker entries up to sign.

To join two equal-length lists of orthogonal sign vectors of equal dimension, match them bijectively and take both concatenations $(X,Y),(X,-Y)$ for each matched pair. Orthogonality follows by summing over the two halves. Vectors can be oriented either way.

First join slices $(1-i,2)$ and separately $(i,3)$. In each join match the active vectors for the same $j$, and match $g$ with $g$. In the second join also match $f$ with $u$. Complete the bijections arbitrarily. In the first joined list the marker and the all-ones column use the distinct vectors $(g,-g)$ and $(g,g)$. In the second they use $(f,u)$ and $(g,g)$. Match their respective vectors when joining the two lists.

For each $j$ match the active vectors across the lists as required by the base factors. When $i=0$, the two values of $v$ use distinct vectors up to sign in each list, since the slices in each join have opposite parity. When $i=1$ the two values use the same vector up to sign in each list, with opposite relative signs between lists. Both desired concatenations are available. These matches are disjoint from the marker and all-ones matches. Finish the bijection and restore slice order. Together with the fixed tensor columns outside $R$ this gives $4|R|+4(N-|R|)=d$ orthogonal sign columns.

## The cost of staying on the support

Answer every active read by the base values. This path is legal for both markers. After $q$ reads at least $n-q$ pairs are untouched. In any proposed mask at least half those pairs have equal signs or at least half have opposite signs. Choose the marker making the slice with the corresponding parity free, so that these pairs contribute rather than cancel. At $a=0$ on this slice, each such pair can independently contribute $+2$ or $-2$ by choosing its replacement. The range has width at least $2(n-q)$, so some compatible table has raw peak at least $n-q$. The HS budget in these units is $\sqrt{4n\ln(4d)}$, proving the lower bound.

For a local illustration, at $n=4$ a pair with equal signs cancels on slice 1. On slice 0 at $a=0$ changing $p_j$ to $-q_j$ flips its contribution from $2$ to $-2$ for two positive signs. Here the HS budget already exceeds the sum of all eight input magnitudes, so no read is necessary. At $n=64$ the lower bound instead forces at least fifteen active reads. The mechanism is the same as in [independent swaps](../hs-transcripts/pairs.md), with one extra constraint supplied by the marker. Can one obtain a linear separation in the width after a near-linear prefix?
