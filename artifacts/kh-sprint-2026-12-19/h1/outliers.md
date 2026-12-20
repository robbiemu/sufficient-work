# Recovering a hidden Walsh matrix with exceptional rows and columns

Let $d=2^k$, $G=\mathbb F_2^k$, and let $A$ be a supplied sign Hadamard. A probe gives one sign. Suppose that away from the union of at most $s$ rows and at most $s$ columns, $A$ agrees with a row- and column-permuted Walsh table with arbitrary row and column signs. Only the upper bound $0\le s\le d$ is given. We need neither anchors, labels, signs nor exceptional positions. This is a promise, with no claim of testing membership.

**Result.** Deterministic setup uses $O(d(s+1)^2(k+1)^2)$ probes and $O(d(s+1)^2(k+1)^3)$ short-word operations. It recovers the table exactly as a signed Walsh with $O(s)$ explicit exceptional lines, or directly as a dense table for $d\le16(s+1)(k+1)$. Subsequently, for every bank of $m\ge1$ real inputs, one can select a shared mask, return the transforms and check their peaks in $O(md(s+1)(k+1))$ further operations under the [weighted Walsh convention](compact.md). The peak factor for $A/\sqrt d$ is $\sqrt{2\ln(2md)/d}$ times each row norm. Thus polylogarithmic $s$ suffices for [H1](../../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md), including all setup.

For selection alone the [circuit construction](circuit.md) below gives the requested $\sqrt{2\ln(4md)/d}$ at total cost $\widetilde O(d(s+1)^2+md)$ in the unit-cost exact-real model. This allows $s$ up to $\sqrt m$ times a polylogarithm. Neither bound assumes that an arbitrary supplied Hadamard has such a description.

## From partial coordinates to orthogonal factors

If $d\le16(s+1)(k+1)$, scan in full. Otherwise [align the panels](alignment.md). That proof gives permutations $u,L$ and signs $(-1)^{b_i},(-1)^{t_j}$ such that
$$
 P_{ij}=(-1)^{b_i+t_j+u_i\cdot L_j}
$$
agrees with $A$ off at most $2s$ rows and $3s$ columns. Call such unknown sets $I,J$, and put $r=3s$. Relabel both axes and remove the signs, using the same operations on both tables. In these coordinates $P=W$, the ordinary Walsh table. Continue to call the transformed input $A$. The case $r=0$ needs no further probes.

When $r^2<d$, put $X=W_{I^c,J}$ and $Y=W_{I,J^c}$. The norm of the deleted corner is at most its Frobenius norm $\sqrt{|I||J|}<\sqrt d$. Thus $X$ has full column rank and $Y$ full row rank by Walsh orthogonality. The good rows have the same full Gram in both matrices, and coincide on $J^c$, so
$$
 A_{I^c,J} A_{I^c,J}^{\mathsf T}=XX^{\mathsf T}.
$$
The column spaces coincide. Write $A_{I^c,J}=XQ$ and use a left inverse of $X$ on this Gram identity to get $QQ^{\mathsf T}=1$. Likewise $A_{I,J^c}=UY$ for an orthogonal $U$. Extend both factors by identities elsewhere. Then
$$
 A=\bar U W\bar Q.                                                    \tag{1}
$$
Indeed the proposed product is orthogonal up to scale and already agrees off the corner. The difference of the corner blocks times $(XQ)^{\mathsf T}$ is zero by the cross inner products with all good rows. Full rank forces the difference to vanish. The same reasoning allows empty blocks. No factor or exceptional set has to be computed.

## Detecting moved lines despite errors on the other axis

Choose a set $D\subset G$ of **distinct** labels. Write $n=|D|$ and $B=\max_{u\ne0}|\sum_{y\in D}(-1)^{u\cdot y}|$. Use any such set satisfying
$$
 n-r B>2r(r+1).                                                       \tag{2}
$$
A nonzero linear combination $g$ of at most $r+1$ distinct Walsh characters with coefficient vector $a$ satisfies
$$
 \sum_{y\in D}g(y)^2\ge(n-r B)\|a\|_2^2,\qquad
 \max_y g(y)^2\le(r+1)\|a\|_2^2.
$$
For the first inequality, the off-diagonal terms of the Gram contribute in absolute value at most $B(\|a\|_1^2-\|a\|_2^2)$. The second is Cauchy–Schwarz. Thus more than $2r$ points of $D$ have a nonzero value.

Probe each row on the columns labelled by $D$, and each column on the rows labelled by $D$. Flag a line when it disagrees with $W$ on more than $r$ sampled positions. A row moved by $\bar U$, meaning its row in that factor is different from the corresponding identity row, belongs to $I$. Its difference from $W$ before applying $\bar Q$ is such a nonzero combination. Even after contamination on the at most $r$ positions in $J$ it is flagged. A fixed row can disagree only on $J$, so it is never flagged. The transpose argument detects precisely the columns moved by $\bar Q$. By (1) every intersection of two unflagged lines is correct, **including in the unknown corner**. Read all flagged lines in full and undo the coordinate changes. Simply detecting differences outside the corner without establishing (1) would leave this last step unjustified.

## Constructing the sample and accounting for fallback

Take $q=2^h$ the least power of two at least $4(k+1)(r+1)$. If $k\ge2h$, then $r^2<d$. Choose a nonzero binary linear functional $\tau$ on $\mathbb F_q$. Use all ordered pairs $a,b\in\mathbb F_q$ to form
$$
 D=\{(\mathrm{bits}(a),\mathrm{bits}(b),\tau(ba),\tau(ba^2),\ldots,\tau(ba^{k-2h}))\}.
$$
Here the tail is empty for $k=2h$. The prefix makes all $q^2$ labels distinct. A linear form on the $b$ bits is $\tau(b\beta)$ for a unique $\beta$ by nondegeneracy of this pairing. For a nonzero character, summing first on $b$ cancels unless
$$
 \beta + \sum_{j=1}^{k-2h} w_j a^j=0.
$$
If this polynomial is identically zero, only the $a$ bits occur and the sum on $a$ vanishes. Otherwise there are at most $k-2h$ roots, so $B\le q(k-2h)$. Consequently $n-rB\ge3q^2/4>2r(r+1)$. This adapts the [small-bias idea](parallel.md) to opposite-axis corruption, where repeated labels could concentrate on bad positions.

A field is available by testing all monic binary polynomials of degree $h$ for factors through degree $\lfloor h/2\rfloor$. Existence follows, for example, from the usual finite-field construction. In the splitting field the $q$ distinct roots of $Z^q-Z$ form a field. Elements of proper subfields lie among the roots of $Z^{2^j}-Z$ for $1\le j\le\lfloor h/2\rfloor$, fewer than $q$ in total. A remaining element has degree $h$. Trial division and generating the sample by successive multiplications together take $O(q^2(k+1)^3)$ elementary operations. This fits since $q^2\le d$ here. The sample probes cost $O(dq^2)$, with $O(k+1)$ work per prediction. Reading flagged lines, reversing the permutations and the [alignment costs](alignment.md#work) fit the claimed bounds.

If $k<2h$, then $d<q^2=O((k+1)^2(s+1)^2)$. It suffices to scan every cell. After alignment form the bipartite graph of disagreements with $P$. Greedily take a maximal matching. Its endpoints cover every disagreement and the matching size is at most $|I|+|J|\le5s$, since every edge meets this cover. Keep all lines at the endpoints. Scanning and matching fit the setup cost. This works even for $r^2\ge d$. Whenever $r^2<d$, one can instead try a smaller explicit sample, checking (2) by a length-$d$ Walsh transform of its indicator in $O(d(k+1))$ word operations. Only use it when its construction fits the budget and $|D|\le q^2$.

## Signing with both corrections

Use the recovered labels and absorb the signs into inputs and outputs, undoing them for the returned transforms. Normalize each bank row $v_i$ by its Euclidean norm, leaving zero rows zero. Let $E$ be the flagged rows, $F$ the flagged columns and $\lambda=\sqrt{2\ln(2md)}$. Temporarily set all input columns in $F$ to zero. For each bank row keep a reserve factor
$$
 T_i=\prod_{j\in F}\cosh(\lambda v_{ij}).
$$
Use one call of the [weighted Walsh selector](compact.md) on all of the following rows together.

* Use the suppressed input itself, with weight $T_i$ on outputs outside $E$ and zero elsewhere.
* For each $p\in E$, use one additional copy multiplied coordinatewise by the actual sign row $A_{p,*}$ in the stripped coordinates. Give weight $T_i$ only to output zero of this copy. That Walsh output equals the desired partial sum for row $p$.

The mask is shared. Exactly $d$ outputs per bank row have positive weight across the copies. Denote the resulting actual partial sums by $z_{ip}$. The selector gives
$$
 \sum_{i,p}T_i\cosh(\lambda z_{ip})
 \le d\sum_i\prod_j\cosh(\lambda v_{ij})\le md\exp(\lambda^2/2).
$$
Insert each $j\in F$ in sequence. Divide each $T_i$ by its corresponding factor and use the cheaper common sign in all sums $z_{ip}\pm A_{pj}v_{ij}$. The average of the two costs is exactly the old cost. Thus the bound persists until all reserves are one. A single output of magnitude greater than $\lambda$ would exceed the whole budget since $\exp(\lambda^2)/2=md\exp(\lambda^2/2)$. Restore original norms and divide by $\sqrt d$. The copies cost $O(md(1+|E|)(k+1))$, the insertions $O(md|F|)$, and direct peak checking $O(md)$. In the initial small dense case start with all columns in $F$, zero sums and no Walsh call, for $O(md^2)$ within the stated bound.

Alternatively compile a linear circuit of size $O(d(k+1+s))$ for $A$. Zero the exceptional inputs, run Walsh, overwrite each exceptional output by its actual partial dot product and add the exceptional columns with their original signs. Charge the signs, permutations, all wires and all dense corrections. In the initial dense case a circuit of size $O(d^2)$ also fits $O(d(s+1)(k+1))$. Apply the [transpose selector](circuit.md) with the [integer size refinement](crt.md). This gives the selection-only bound, with unit-cost exact arithmetic on unbounded registers. Exact output generation by that route has a separate cost.

## Why two axes add cases

Index basis vectors from one. Choose $t\ge0$ with $6+2t\le k$ and two disjoint blocks $U,V$ of $t$ coordinates beyond the first six. In $W$ negate the rectangles $X\times D$ and $R\times F$ where
$$
 X=e_3+e_5+\langle e_1,e_2\rangle,\quad D=\{y:y_1=y_2=1\},\qquad
 R=\{x:x_3=x_4=1\},\quad F=e_5+e_6+\langle e_3,e_4\rangle .
$$
For each nonzero $t$-bit word $z$ also negate $X_z\times D_z$ with
$$
 X_z=e_4+z_V+\langle e_1,e_2,e_i\ (i\in U)\rangle,\qquad
 D_z=\{y:y_1=0,\ y_2=1,\ y_U=z\}.
$$
The row sets are disjoint and the column sets are disjoint. Each side's direction is the orthogonal complement of the opposite direction. For each switch, the product character of any two rows straddling its row set sums to zero on its columns. Hence the result is a sign Hadamard. All zero and unit lines are untouched. Cover the changes by $4+4\cdot2^t(2^t-1)$ rows and four columns.

In bits the two label matrices have rows $(x,1_X,1_R,(1_{X_z})_z)$ and $(y,1_D,1_F,(1_{D_z})_z)$ with indicators evaluated at the displayed point. Their product with the second transposed gives the dephased bit table. Each has full column rank by the unit labels followed by disjoint nonempty indicators. Thus the rank is $k+2+(2^t-1)$, and both sets of actual bit lines are injective linear images of their labels.

If only rows were exceptional for some hidden signed Walsh representation, all remaining bit rows after dephasing would lie in an affine $k$-flat. Row signs disappear and even an exceptional anchor translates the whole set by just one vector. Pulling back through the injective label map gives an affine space of dimension at most $k$ if nonempty. Projection to $x$ of dimension less than $k$ covers at most $d/2$ labels. Otherwise $1_R$ must agree on all those points with an affine form on $x$. Its weight $d/4$ differs by at least $d/4$ from every affine binary weight. Thus at least $d/4$ exceptional rows are necessary. The same proof for columns uses $1_D$.

A stabilizing translation on the row set induces a fixed shift $v$ in $x$ with $1_X(x+v)+1_X(x)$ constant modulo two. This constant must vanish since $X$ is unbalanced. Thus $v$ preserves $X$ and has at most four possibilities, each determining the translation by the image of zero. The column argument uses $F$. The [parallel coset](parallel.md) indices are therefore at least $d/4$. Taking $t=\lceil\log_2(k^2+1)\rceil$ for sufficiently large $k$ gives rank $\Theta(k^2)$ with only $O(k^4)$ exceptional rows and four exceptional columns. A [fixed number of affine pieces](structured.md) on either side spans only $O(k)$ dimensions.

## Checks and limit

Run the following in this directory with Python 3.11 or later and assertions enabled.

* [alignment_check.py](alignment_check.py) plants both physical anchors among the exceptions. On the order-1,024 fixture, $s=4$. The 99 rows and 275 columns used for alignment cost 355,751 distinct probes. A separate dense check finds 3,328 disagreements covered by five rows and four columns. The detector does not receive that cover.
* [outliers_check.py](outliers_check.py) uses the smaller sample of all pairs of five-bit words with dot product zero. Here $r=12$, $n=528$, $B=16$ and $n-rB=336>312$. Testing both axes raises the count to 890,425, then reading the five flagged rows and four flagged columns raises it to 891,580 of 1,048,576. All entries agree in a separate exhaustive check. Some unflagged lines have two discrepancies on the opposite flagged lines. The same script checks the field sample on all characters for $h=2,\ldots,6$ at $k=2h,2h+2$.
* [separation.py](separation.py) tests the disjoint switches above at orders 64, 256 and 1,024. It checks orthogonality, anchors, unit lines, binary ranks 8, 11, 15 and both stabilizers of size four.
* [line_signs.py](line_signs.py) takes the order-64 example and a variant changing all 16 exceptional intersections. It supplies the signed labels and line sets and checks every partial and final transform against dense sums for five inputs including two supported entirely on the suppressed columns and one zero input. To keep all coshes rational the test uses normalized entries in fifths at temperature $5\ln 2$. The initial budget lies below $\cosh(18\ln 2)$, so peaks are at most $17/5$ before the Walsh scaling, already below $\sqrt{2\ln(640)}$. Actual maxima are $11/5$ in both cases. The general proof uses the stated temperature $\lambda$.

The [small-radius adversaries](cube.md) use only a polylogarithmic number of exceptional rows, even if one then hides both axes and signs. Their lack of a common mask is consistent with efficient adaptive selection. General sign Hadamards need not be near Walsh in this sense. A natural next test is whether a similar detector can handle dispersed changes of small total area without a small line cover.
