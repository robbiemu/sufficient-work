# The private row space decides the independent endpoint

Take the [simple-diagonal family](../independent-width/README.md#choice-of-problem) with **both source factors supplied**. At the shared optimum, mutual independence of every triple of scalar fields and full independence have exactly the same attainment test. The conversion can change the inner gauge. A finite list of rank-one matrices decides the test at each width. With arbitrary zero padding it reduces to an integer lattice condition.

Two sources below have identical products, shapes and exterior ranks. One succeeds at 19 channels. The other fails even with arbitrarily many zero channels. In the latter case every individual edge admits the required private row. The obstruction is in combining their integer corrections.

[Earlier width review](../../reviews/independent-width/review.md#the-fixed-source-qualification) · [Endpoint review](../../reviews/independence/review.md) · [Exact controls](check.py)

## Setting

Let $n\ge5$, $s=\binom n2$, $m=s+n$, $r=m-1$ and $D$ be an oriented incidence matrix of the complete graph on $n$ vertices. With $a=1/2$, $0<b<1/(2n)$ and distinct $0<c_j<1$, put
$$
 C_1=\binom{aI_s}{bD},\qquad C_2=\binom{\operatorname{diag}(c)}0,\qquad
 C=[C_1\ C_2]=AB,\qquad S=\operatorname{row} B .
$$
Use the [conditional ternary model](../dependence/README.md#family-and-theorem) with supplied inner width $k$. Fix a common orthogonal output turn, separate orthogonal private turns and one invertible inner gauge. Each scalar center lies in $[-1,1]$ and rounds adjacently with the prescribed mean. The rounded weight is reused. Each product has the correct mean. Charge $2k(m+2s)$ bits including constants, with free real axes. Independence is conditional on the fixed design. We ask for expected squared Frobenius losses
$$
                  P=sa(1-a)+2sb(1-b),\qquad N_2=\sum_j c_j(1-c_j).
$$
The [endpoint proof](../dependence/README.md#geometry-at-the-endpoint) uses simplicity and $a>nb$ to give $D_2\ge N_2$ and $D_1\ge P$ at $N_2$. At simultaneous equality signed permutations restore the displayed targets and every output entry rounds adjacently, including the zeros. These permutations preserve the hypotheses on the scalar letters.

**The supplied space survives restoration.** Write the net turns as $L,R_1,R_2$ with $LC_iR_i^\top=C_i$. The simple positive singular values of $C_2$ force $L$ on the top block and $R_2$ to be identical diagonal signs. The top of $C_1$ forces the same signs on $R_1$. The bottom turn must carry $D_j$ to $\epsilon_j D_j$ for those signs. Incident columns have nonzero inner product and every two edges are connected by incidences. Hence all signs agree and the transformed private row space is exactly $S$.

If $\operatorname{rank}A=m$, use an identity weight and the target as private rows. Append the missing directions of $S$ with zero weight and pad with zeros. This fits since $\operatorname{rank}B-r\le k-m$. Full independence works. Henceforth $\operatorname{rank}A=r$, so the weight image is precisely the vectors whose bottom coordinates sum to zero. Throughout we use the [rectangular orbit proof](../network-width/README.md#contract-and-orbit). Matching the product, weight image and private row space at width $k$ suffices for an invertible inner change.

## Removing collisions

Write $X,Y$ for the restored centers with $XY=C$, and $U,V$ for the rounded factors. In an output entry $Z=\sum_\ell U_{i\ell} V_{\ell j}$ call a term active if $X_{i\ell}Y_{\ell j}$ is nonintegral. Every other term is constant. Under three-wise independence,
$$
 \operatorname{Cov}(Z,U_{i\ell})=Y_{\ell j}\operatorname{Var}(U_{i\ell}),\qquad
 \operatorname{Cov}(Z,V_{\ell j})=X_{i\ell}\operatorname{Var}(V_{\ell j}).
$$
Thus at a target zero any fractional center forces its partner to vanish.

At an output with at least two active terms, **both centers of every active term are fractional**. Indeed if a fractional letter meets a constant unit, the conditional means of $Z$ given the two values of the letter differ by one. All other products have unchanged conditional means by triple independence. Since $Z$ lies in two consecutive integers, each conditional mean must be an endpoint. Then $Z$ is a function of the letter and has zero covariance with any other letter by pair independence. A second active term contradicts the displayed identities.

Call an entry with multiple active terms a collision. We convert the centers in two steps, preserving $XY=C$, the bottom column sums and $\operatorname{row}Y$.

1. Suppose a collision on top diagonal $j$ in either task uses an active channel whose bottom weight is zero. Its fractional private letter forces the weight column to vanish at every other top coordinate. Replace the private row by the entire target row $C_{j,:}$, put $e_j$ in that weight column and zero row $j$ of the weight in all other channels. The replaced private row had a nonzero coefficient in the identity $C_{j,:}=X_{j,:}Y$, so this exchange preserves the span. Every other output keeps the same terms. Do this wherever possible. In particular it clears every second-task collision since a fractional second private letter forces zero bottom weight.
2. At a bottom collision in column $j$ of task one, each active private letter is fractional. Each corresponding weight column can use only top $j$ and the two endpoints. The bottom entries are opposite by their zero sum, so both endpoints have exactly the same active group. Both weights are fractional there. They force the private row to vanish outside **the first coordinate of label $j$**, since no other edge contains both endpoints. Also every remaining top collision is in one such group. Indeed every participating channel has a nonzero bottom and a fractional first private letter, so it contributes actively at both endpoints.

For a group of $h$ channels in step 2, the aggregate matrix has just one column, of the form $(t e_j,zD_j)$ in the two output blocks, with $|t|,|z|\le h$. Use $h$ copies of the first-task coordinate row at $j$. Write $t$ as signed units and at most one fractional remainder, filling unused slots with zeros. Do the same independently for $z$. In each slot use the two coefficients on $e_j,D_j$. This preserves the private span and leaves at most one active contribution per affected entry. At top $j$ either the group has no contribution, its one active term was alone, or it contains the entire collision. This follows because its original nonzero top contributions all met fractional private letters. The groups for different edges are disjoint.

The new weight image contains $\operatorname{im}C$ and has the required bottom sums, hence is unchanged. Now draw every letter independently. Each output is an integer plus at most one signed indicator, with mean its target, so all entries round adjacently. This proves the conversion. The converse follows immediately from full independence.

## A finite test at the supplied width

Enumerate nonzero rank-one matrices $Q$ of the shape of $C$ with bottom column sums zero and $\operatorname{row}Q\subseteq S$. At target $t=C_{ij}$ allow
$$
 Q_{ij}\in\{-1,0,1\}\ \cup\
 \begin{cases}
 \{t,\ t-\operatorname{sign}t\}&t\ne0,\\
 \varnothing&t=0 .
 \end{cases}
$$
Seek a list $Q_1,\ldots,Q_h$ with repetitions allowed, $h\le k$, satisfying

* $\sum_\ell Q_\ell=C$, with exactly one noninteger contribution at each nonzero entry,
* for $H=\sum_\ell\operatorname{row}Q_\ell$,
$$
                        h+\dim S-\dim H\le k .                         \tag{1}
$$

**This is necessary and sufficient.** After conversion take the nonzero channel outer products. At a fractional target the single active product differs from it by an integer and has magnitude below one, giving the two choices shown. The other channels can add at most one private dimension each. Conversely take an entry of largest magnitude in each $Q$. Use its column as the weight and its row divided by the entry as the private row. Rank one gives precisely $Q$, and both factors are in range. Append a bounded basis of a complement of $H$ in $S$ with zero weight, then zero padding. The product and bottom sums force the correct weight image. Apply the orbit proof and draw independently. The search is finite with exact real comparisons and can be very large.

**Limits.** If even the test with (1) omitted fails, some $\epsilon>0$ forces $D_1\ge P+\epsilon$ whenever $D_2\le N_2+\epsilon$. Otherwise pass to a convergent subsequence of the orthogonal turns, bounded centers and finite probability tables as in the [compactness argument](../dependence/README.md#why-three-wise-independence-is-enough-for-the-obstruction). Adjacent masses vary continuously and three-wise independence is closed. Undoing the limiting turns gives centers with weight image $\operatorname{im}C$ by rank and private row space contained in $S$ by continuity and the stabilizer argument. Conversion still works on that smaller space, yielding a list of length at most $k$. The rank completion in (1) concerns exact attainment. This limit argument alone leaves open the case in which only completion fails.

## An integer test with arbitrary padding

Keep $S$ and the weight image fixed and allow any finite number of additional zero channels. Let $\Lambda$ be the integer span of all ternary rows in $S$. Seek ternary $s\times s$ matrices $L,M$ with $L_{jj}\in\{0,-1\}$ such that
$$
        \operatorname{row}[\,bI+L\ \ M\,]\subseteq S,\qquad
        \text{each row of }D[\,L\ \ M\,]\text{ belongs to }\Lambda.     \tag{2}
$$
This is again an equivalence. The first condition chooses one private row per edge. The second is an integer linear system with finitely many generators.

For necessity use the converted factors. Each edge has a single active term at its positive endpoint.

* If its first private coefficient is fractional, the bottom weights are opposite on the two endpoints and zero elsewhere. If integral they give $\pm D_j$. Absorb the sign into the private row. Its coefficient at $j$ is then $b$ or $b-1$ and every other private coefficient is integral by the zero rule. Take this row in (2).
* If a contributing bottom weight is fractional, there must be at least two fractional bottom weights by the zero sum. They are both endpoints and force the private row to be supported solely at the first coordinate of $j$. Thus this coordinate row belongs to $S$. Take $b$ times it in (2). The actual bottom contribution differs from $bD_j$ in this column by integers, including any deterministic entries away from the endpoints. All those residual rows belong to $\Lambda$.

Each selected channel supplies both active endpoints and is used for just one edge. Every remaining channel has integral bottom products, so each of its bottom rows is a ternary row in $S$. Subtracting the selected incidence contributions from the target yields the second condition in (2).

Conversely use identity copies for the top rows and the columns of $D$ for the bottom with private rows $[\,bI+L\ \ M\,]$. To realize $-D[\,L\ \ M\,]$, write each of its first $n-1$ rows as an integer combination of ternary rows in $S$. For row $i$ repeat each summand with the appropriate sign on bottom weight $e_i-e_n$. The last row follows from zero column sums. These corrections are deterministic. Every endpoint has a single fractional private term and the correct total mean. Complete the row space as before. This construction allows arbitrary finite width. At the supplied charge use (1).

## Two hyperplanes at five vertices

Use lexicographic edges $ij$ with $D_{ij}=e_i-e_j$, $b=1/128$, $d_j=a/c_j=j+1$ in one-based edge order except
$$
                    d_{23}=1-b,\qquad d_{24}=1-3b.
$$
Here subscripts $23,24$ name edges. For a nonzero circulation $\lambda$ take
$$
                 S_\lambda=\{(u,v):(u-v\operatorname{diag}(d))\lambda=0\}.
$$
It contains every target row because $D\lambda=0$. Use a basis of this hyperplane as private source rows and express $C$ in that basis. Both examples have ranks $(14,19)$ and start at width 19.

**Success.** With $\lambda=e_{12}+e_{23}-e_{13}$ choose $L=M=-\lambda e_{23}^\top$. Both correction matrices vanish under $D$. The top and bottom private rows at edge $23$ are proportional. As in the [width construction](../independent-width/README.md#saving-precisely-one-channel), merge them into weight $(c_{23}e_{23},-D_{23})$ and private row $((1-b)e_{23}^\top,e_{23}^\top)$. The other 18 rows have independent pivots outside label $23$ in their respective pairs, giving private rank 19. This attains the endpoint for 1,330 bits.

**Failure.** With $\lambda=2e_{12}+e_{23}+e_{24}-e_{13}-e_{14}$ every edge passes the first condition of (2). Use $L_j=M_j=-\lambda_j e_{23}^\top$ for $|\lambda_j|\le1$ and $L_{12}=M_{12}=e_{23}^\top-e_{24}^\top$. Yet a ternary row $(u,v)$ in this hyperplane must have $v_{23}+3v_{24}=0\bmod 128$, hence both entries zero. So both vanish throughout $\Lambda$. For **any** first-condition witnesses, reduction modulo integers gives
$$
                        M_{j,23}+3M_{j,24}=-\lambda_j
$$
since the two sides differ by a multiple of 128 and have magnitudes at most four. Ternary digits give a unique solution, forcing $M_{:,24}=-e_{12}$. The corresponding column of $DM$ is nonzero, contradicting (2). This obstruction excludes even the relaxed list without (1), since its rows still lie in $S$. The strict gap therefore holds at every fixed padded width. No uniform gap over unbounded widths follows.

**Why the gauge can matter.** In the success example replace the two channels at edge $45$ by three. Keep a separate copy of the second top entry. In the other two channels use weight $(a e_{45},bD_{45})$ and private row $(a e_{45}^\top,0)$. The private span is unchanged. Each affected first output is a signed sum of two products sharing the same pair of fair private indicators across the three output rows.

For one row, its two weight indicators have common mean $p=a$ or $b$. Start with the product distribution on the four letters and add $p^2/4$ to every odd-parity atom, subtracting it from every even one. The masses stay nonnegative since $p\le1/2$. All proper marginals are unchanged and the four-way hit is impossible. Draw the weight pairs independently conditional on the two private letters. Each individual weight keeps its mean conditional on both, so every triple is independent, including triples split across rows. Use independent remaining letters. This achieves the endpoint. With full independence at these same centers the first loss increases by $1/8+b^2$ from double hits. Step 2 above repairs all three entries at once.

## Scope and replay

The comparison concerns exact endpoint attainment under the stated conditional law. It gives no general equality of prices at other budgets, no efficient search bound and no cost for transmitting real transforms in [OP4](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md). Can one bound the number of deterministic correction slots needed in (2) sharply enough to avoid enumerating rank-one lists?

The [check](check.py) uses Python 3.11 and exact fractions. It verifies both supplied spaces, the successful list and its factor recovery, the integer obstruction, and the eight-letter collision law. [Output](check.txt)

~~~sh
set -eo pipefail
d=artifacts/tc-followup/axes/threewise-source
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$d/check.py" | cmp - "$d/check.txt"
~~~
