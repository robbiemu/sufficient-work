# What happens when the disputed rows go to infinity and zero?

Work over a prime field of size $q\equiv3\bmod4$. In the [four-anchor tie census](ties.md) the disputed pair is $\{0,1\}$. There is a useful change of frame. It treats the old border as an additional anchor. The resulting reciprocity is a symmetry of one disputed **pair**. It plays a different role from the [Klein group](residual.md) acting on a list of possible labels for one extension.

## A restricted moment test

For any set $A$ of fixed finite labels outside $\{0,1\}$ put
$$
 S=\{1\}\cup\{(a-1)/a:a\in A\},\qquad
 D=\{0\}\cup\{j:\chi(j)=-1\},\qquad
 H_U=\sum_{j\in D}\prod_{u\in U}g(j-u),
$$
where $g(x)=\chi(x)-[x=0]$.

* Tying the pair through order four is equivalent to $H_U=0$ for every three-subset of $S$.
* Tying it for full histograms is equivalent to vanishing on every odd subset of $S$.
* The product in the [sign test](sign.md) is $\prod_{s\in S}\chi(s)$, since $\chi((a-1)/a)=\chi(a(a-1))$.

To prove the first two assertions, restore the all-positive border at infinity in the Hadamard matrix $H$. With $v_x=(x,1)^t$ for finite labels and $v_\infty=(1,0)^t$, the matrix with its infinity row negated has entries
$$
 C_{rj}=\chi(\det(v_j,v_r))-[r=j].
$$
Write $\eta_\infty=-1$ and $\eta_r=1$ otherwise. The determinant-one matrix with rows $(1,-1),(1,0)$ acts by $f(x)=(x-1)/x$. If $M v_r=\lambda_r v_{f(r)}$, then
$$
 H_{rj}=\eta_r\eta_{f(r)}\chi(\lambda_r)\chi(\lambda_j)H_{f(r),f(j)} .
$$
The diagonal works because the two scalar signs then cancel. The row multipliers of 0 and 1 are both positive, and $f(0)=\infty$, $f(1)=0$, $f(\infty)=1$.

Compare every row product having even size on the old labels augmented by infinity. This includes each original odd test by adjoining the constant row, and the extra column adds one to both sides. A swap only matters on subsets containing exactly one disputed position. Column multipliers cancel on even products and row multipliers agree on both sides. In the new frame one compares the constant row and row 0 against an odd set $U\subset S$. Their difference is twice $H_U$. The singletons vanish by orthogonality, and order four needs just the triples in addition. For full histograms use Walsh inversion. This proves the test.

Multiplication of $S$ by a square preserves it in the sense of preserving vanishing, since it permutes $D$ and preserves $g$ on differences. To return to an original panel one must send a square in $S$ to 1. Each resulting set containing 1 gives one candidate $A$ by the inverse change of frame.

## A sufficient condition for a fifth-order tie

Suppose $|S|=5$ and all its triple sums vanish. If $S$ contains a nonsquare $c$ and is invariant under $x\mapsto c^2/x$, **the remaining fifth moment vanishes and the signs are opposite**.

Here are the diagonal corrections that make this implication work. For odd $U\subset S$ let $p=\prod_{u\in U}\chi(u)$, $N_U=\{a\in U:\chi(a)=-1\}$, and $U'=c^2/U$. Then
$$
 H_{U'}=pH_U+1-p+2p\sum_{a\in N_U}\prod_{u\in U\setminus\{a\}}\chi(a-u). \tag{1}
$$
Permute $D$ by fixing zero and inverting around $c$ on the other elements. Away from the diagonals the extra multiplier in each factor is $\chi(-c^2/(ju))=\chi(u)$. At zero the product equals $-p$ on either side, giving the correction $1-p$. At a diagonal $j=a\in N_U$ the actual factor stays $-1$ where the multiplier would predict $+1$. This gives the displayed sum.

For triples both sides vanish. Thus the sum in (1) is 0 for an even number of nonsquares and 1 for an odd number. Three consequences follow.

1. For one nonsquare $a$ and two squares $u,v$, one has $\chi(a-u)=\chi(a-v)$.
2. For two nonsquares $a,b$ and one square $u$, one has $\chi(a-u)=\chi(b-u)$ because $\chi(a-b)=-\chi(b-a)$.
3. Among three nonsquares a directed cycle in the tournament $a\to b$ when $\chi(a-b)=1$ would give $-3$ instead of 1. Thus the tournament on nonsquares is transitive. Indeed any two consecutive arrows force the third by the absence of a cycle.

So the cross signs from nonsquares to squares are constant whenever present. In any odd $U$, ordering its nonsquares by the tournament gives alternating products $1,-1,1,\ldots$ from their mutual factors. The square factors contribute one common multiplier, necessarily 1 if there are an odd number of nonsquares since then the number of squares is even. The correction in (1) therefore cancels for **all** odd $U$. In particular $H_{S}=pH_{S}$. The involution pairs equal characters. Of its two possible fixed points $c,-c$ only $c$ occurs, by odd cardinality. Hence $p=-1$ and $H_S=0$. For larger odd invariant sets with the same hypotheses this argument also forces vanishing on invariant odd subsets. Non-invariant intermediate subsets still need checking.

## Which examples does this explain?

| Core | Tied four-sets through four | Classes under square scaling of $S$ | Classes with a nonsquare center |
|---:|---:|---:|---:|
| 31 | 6 | 2 | 0 |
| 127 | 6 | 3 | 0 |
| 8191 | 6 | 2 | 2 |
| 131071 | 14 | 4 | 4 |
| 524287 | 12 | 4 | 4 |

At 8191 one representative is $S=\{1,333,4406,4826,5904\}$. The center 333 is nonsquare. Its square modulo 8191 is 4406, which pairs 1 with 4406 and 4826 with 5904. The theorem accounts for the full tie once the ten triple sums have been checked. It also explains why these examples satisfy the sign test. At 127, $A=\{2,8,68,89\}$ ties through four yet the fifth all-plus counts differ by one. The sign test alone cannot imply a full tie. At 31 all six ties are full even without this reciprocal structure.

The [direct replay](verify_ties.py) checks the restricted moments and (1) on every recorded set, including the controls. The observed structure does not characterize all ties. In particular, a proof that all large Mersenne examples have such a center would need to exclude every other solution of the ten equations. This remains open.
