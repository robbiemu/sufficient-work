# Scattered scalar reads suffice on the actual reflection examples

The [adaptive lower bound](free.md) allowed a sign selector to see whole lines of a raw Hadamard and even to evaluate the relative action on bounded integers. Here we keep the **same physical tables** used to force the large peaks. Changing the read pattern suffices to recover the hidden column permutations and to construct a fast circuit. Thus the difference between the two access rules is real for final signing. We use no oracle products in the recovery.

## Precise family

Use the parameters and public layout of [the obstruction](free.md), including the physical $(b,x)$ of each column but **no** latent $j$. For clarity, $|K|=m=2s$, $|Z|=s$, $n=Ns$, $t=2mn$. Here $m$ counts field elements. Call the **bank** size $M$. For each outer block, up to a separate arbitrary permutation of $j$ at each $(b,x)$, the entry is
$$
 A[(a,i,u,z),(j,b,x)]
    =\chi(a,j)(-1)^{ib} P_{j,i}[(u,z+\phi(aj+i j^3)),x] .
                                                               \tag{1}
$$
Use the public binary field operations, the linear surjection $\phi:K\to Z$ with kernel $\{0,k_0\}$ and $\chi(a,j)=(-1)^{\tau(aj)}$, with $\tau(k_0)=1$. They can be evaluated with binary structure constants in polylogarithmic work per field operation. We use $n\ge m^2$ up to a constant, satisfied at the stated widths. No list of internal factors, reflections, permutations or committed row frequencies is given.

A base table at $j$ is an arbitrary signed **row** permutation of $W_n$, with frequencies $e_w$ and signs $\sigma_w$, one per inner row $w=(u,z)$. Allow the following two cases independently.

* **Common table.** Both types use the same base table, optionally multiplied on the frequencies in an affine flat $F=w_0+V$ of codimension at most a fixed $c$ by any sign function $g(x)$ invariant under translations in $V^\perp$. Equivalently its Walsh spectrum is in $V$.
* **Reflected table.** One type uses the base, and the other multiplies all its rows on a single affine frequency flat $F=w_0+V$ by the same $g$, again invariant under $V^\perp$, now with $g(0)=-1$. Here the codimension can be arbitrary. We do not know which type changed.

These modifications preserve orthogonality since multiplication by $g$ preserves the chosen row span and all norms. They include every completion actually needed in the lower adversary, taking $c=3$. The common-table switch there uses either a padding-bit failure or a failed quadratic gate with both inputs specified, hence at most three affine equations. Its multiplier is constant on the required cosets. For a reserved reflection the signed base rows on the support have their signs equal to the reflecting signs up to a common sign. Applying the reflection negates exactly the entries in those rows at $x\in V^\perp$ by the flat sum, and $0$ is among them. Exposed tables can always be completed with these same rules, including when completing a heavily queried block.

**Claim.** Deterministic $\widetilde O(t)$ work and scalar reads per block give all hidden labels and a linear circuit of size $\widetilde O(t)$ for (1). With the public outer Walsh, this gives a size $\widetilde O(d)$ circuit at $d=Bt$ with all setup charged. Hence [circuit signing](../kh-sprint-2026-12-19/h1/circuit.md) meets the sharp HS criterion for **any** real bank in $\widetilde O(Md)$ operations including acquisition. The circuit theorem uses large exact registers. The label discovery below only uses short words.

## Interrogate one position or one hidden label

On a physical slot of true label $j$ use rows $i=u=0$. At trial label $l$ set $z=\phi(al)$ and multiply by $\chi(a,l)$. The result at $a$ is
$$
            \chi(a,j+l) P_{j,0}[(0,\phi(a(j+l))),x].
$$
It is constant for $l=j$. Otherwise it reverses under $a\mapsto a+k_0/(j+l)$. Trying all $a,l$ thus classifies any one slot in $O(m^2)$ sign reads. Conversely given $j,b,x$, trying all $m$ physical slots at this $b,x$ against this one label locates it in $O(m^2)$ reads. Once located, $n$ reads at $a=0$, with the public offset and sign in (1) undone, recover an entire column of either type. We can afford $\widetilde O(1)$ such columns per $j$ in all.

There is also a useful fact for **arbitrary** inner sign Hadamards. One specified $j$ can be located at **all** $(b,x)$ within $\widetilde O(t)$ work. Start at $a=0$, double the prefix of $a$ at each step, retaining just slots still constant after normalization. For a wrong true label $l$, after $h$ tests there are at least $h/2$ distinct inner row labels involved. If the same inner label occurred with opposite signs there are no survivors. Otherwise fix one of the tests per distinct label. Their oriented rows in $P_{l,0}$ are orthogonal, and agree pointwise on the surviving $x$ for fixed $b$. Bessel or the squared norm of their sum gives at most $2n/h$ such $x$. Thus the next doubling costs $O(mn+nh)$ sign reads for all labels, including the $n$ true copies at each $b$. The full list forces the true label. Doing this separately for every label would lose a factor $m$.

## Learn an envelope for each label

Write $L=\log_2 n$, identifying the frequencies and the $x$ with $L$ bits. Work in bits, one for a minus sign. For each $j$ read both types at $x=0$ and all $L$ basis inputs by the individual procedure. If the two zero columns differ, their disagreement set is precisely the reflected support $T$ in inner row indices. Otherwise we are in the common case.

Suppress $j$ and type. The measured columns determine the binary affine interpolant
$$
              p_w(x)=b_w+\widehat e_w\cdot x .
$$
The exact bits have form
$$
              p_w(x)+1_T(w)h(x),                                    \tag{2}
$$
where $h$ vanishes on the measured inputs. Indeed the common multiplier's bit has an affine interpolant $b+\alpha\cdot x$. On switched rows the measured frequencies translate by $\alpha$, so $\widehat e_w=e_w+1_T(w)\alpha$. The residual $h$ is the sum in bits of the multiplier bit and its interpolant. For the unchanged type take $h=0$.

In the common case $T$ might still be unknown. If the $\widehat e_w$ are distinct, either there is no switch or $\alpha\in V$. Otherwise $F+\alpha$ would be disjoint from $F$, merging with the unchanged frequencies there. Thus $T$ in the distinct case is empty or is specified by $\widehat e_w\in F$. Its indicator is a multilinear binary polynomial of degree at most $c$ in the measured frequency bits, by multiplying at most $c$ affine tests.

If there are collisions, the missing labels are exactly $F$ and the doubled ones $F+\alpha$. Find a binary input $x$ whose linear form on frequencies is constant on the missing flat and the opposite constant on the doubled flat. This takes $\widetilde O(n)$ by linear elimination, and is possible since $\alpha\notin V$. Then $x\in V^\perp$ so the true multiplier is its value at zero. The interpolated multiplier is opposite since $\alpha\cdot x=1$. Read this one column to find $T$ exactly by the discrepancies in (2).

Consequently for type zero at $u=0$ and **every** $x$, the bit function of the remaining inner coordinate in $Z$ belongs to a learned affine space of polylogarithmic dimension. Its offset is the restricted vector $b_w$. Its generators are the $L$ measured frequency-bit vectors and either the known indicator $1_T$ or all degree-at-most-$c$ monomials on the measured frequency bits, likewise restricted. The resulting larger affine space only serves to rule out collisions between labels. We will never enumerate it.

## One short list of rows for all the hidden labels

For each $j$, any sign function $f$ on $Z$ gives the possible pattern
$$
              \chi(a,j)f(z+\phi(aj))                                 \tag{3}
$$
on the type-zero rows with $u=0$. For $j\ne l$ and **any** two such functions $f,g$, agreement on all rows is impossible. We want a much smaller list working simultaneously for the learned spaces.

First use all $z\in Z$ and a [binary small-bias list](grid.md#a-one-sided-schedule) for $a$ of bias at most $1/4$, costing $\widetilde O(s)$ positions. The absolute average product for different labels on this list is at most $1/4$. Indeed averaging first in $z$ and taking normalized Walsh coefficients on $Z$ gives
$$
 \sum_{\lambda\in Z^*}\widehat f(\lambda)\widehat g(\lambda)
       \mathbb E_a (-1)^{(\tau+\lambda\phi)(a(j+l))}.
$$
Each displayed character of $a$ is nonconstant since $\tau(k_0)=1$ and $\phi(k_0)=0$. The sum of absolute coefficient products is at most one by Parseval. The smaller list therefore distinguishes every pair on at least $3/8$ of its positions.

Next restrict to the learned spaces. For every pair of distinct labels count the pairs of binary generator assignments still agreeing on all selected positions, initially without constraints. A trial position imposes one linear equation on those variables with a known right side by (3). Count by elimination, giving zero or a power of two. Dependencies among generators cause no problem since we are counting assignments. Greedily choose a position minimizing the sum of remaining counts. It multiplies that sum by at most $5/8$ by the preceding calculation. After polylogarithmically many choices no pair remains, since the log of the initial count is polylogarithmic. Evaluating all trial positions at all steps takes $\widetilde O(sm^2)=\widetilde O(t)$ operations. The count registers have polylogarithmically many bits.

Read those selected physical rows across the table. At each $(b,x)$ build a sorted dictionary from (2) and (3). For each $j$ include the short signature predicted by the interpolant. If $T$ is known, also include the signature for the other value of $h(x)$, merging duplicates. Different labels cannot collide by construction. Thus even a match to the **default** signature identifies the true $j$. On any miss identify that one slot individually. Its type-zero $T$ was unknown, and $h(x)$ must be one. Read the full type-zero column at that slot, hence learn $T$ by the discrepancies. Insert the additional signature and keep the learned support for all later dictionaries. Across the entire table there are at most $m$ such misses. The dictionaries and misses together cost $\widetilde O(t)$ including every individual read. This assigns **every** latent label.

## Finish the circuit, without expanding the dense table

For a known $T$ use one row in it, if any, across all $x$ to read $h$ from (2) for that type. With all slots assigned this takes $n$ reads by choosing the desired row with $a=0$. If $T$ is unknown we are in the common case with distinct measured frequencies. Read instead one whole row for each measured frequency of weight at most $c$. These include a switched one if there is a switch. In fact a system of at most $c$ consistent affine equations on the frequency bits has a solution supported on at most $c$ independent pivot columns. If no tested row ever differs from its interpolant, equation (2) is exact with $h=0$. Otherwise use any differing row to give $h$ and read one differing column in full within that factor to learn $T$.

For each type two Walsh transforms and sign changes suffice to apply (2). Use the signed original input on the rows outside $T$, and the input multiplied by $(-1)^{h(x)}$ for the rows in $T$, taking the requested frequencies and restoring the intercepts. Even repeated measured frequencies are allowed here.

Undo the learned slot permutation. Use the order-two Walsh across $b$ to produce the two type inputs, and apply the internal tables. For each $i,u$ the remaining action on an array $G$ indexed by $j,z$ is
$$
          \sum_{j\in K}\chi(a,j)G(j,z+\phi(aj+i j^3)).
$$
Transform the $z$ axis first. At each frequency $\lambda$ multiply by the input phase $(-1)^{\lambda\phi(i j^3)}$ and apply the binary Walsh transform on $K$ with output indices $j\mapsto(\tau+\lambda\phi)(aj)$ for $a\in K$. This indexing is bijective by the same nonzero functional argument. Invert the $z$ transform. All circuits, tables of labels and construction costs are of the stated near-linear size. There is no inference about the cost of an arbitrary supplied transform.

## Small example and boundary

On four frequencies take the base $W_4$. Negate the frequency pair with high bit zero at every input with low bit one. This is a legal common switch with $V$ the low-bit space. The measured low frequency bits on this pair reverse, giving a new permutation. Alternatively at order eight take $V$ the even-parity subspace and $F=V$. Let the switch bit be one at $000$ and $111$, zero elsewhere. The interpolated bit has intercept one and slope $111$, which is outside $V$. All four odd frequencies double. The missing even frequencies are separated by input $111$, on which the switch bit is one and its interpolant zero. This exposes the switched rows directly.

The result uses the promise about the internal rows. With arbitrary unknown bases (3) still applies and one label at a time is still accessible. The learnt binary spaces in the simultaneous step could have dimension $s$. The proof neither supplies a short panel in that case nor shows that a signer must first obtain all the labels. The issue persists for general exact products, since [one transpose product](escape.md) recovers the labels without a condition on the internal switches.
