# Checking the cost in fixed output axes

**Supported.** This internal Codex review checks the [diagonal-cost note](../../axes/diagonal-cost/README.md) at bundle SHA-256 `401b09dd3d36c4ebe6a87f2b09fd5fcf8da9f420afe4b885d190bfa6b899a52e`. The [inputs](inputs.sha256) pin the evidence and the [OP4 criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md). The bound and its equality criterion hold for all finite real rectangular matrices.

## Column check

Use the note's notation. Since $zh(z)=\sqrt{1-z}-(1-z)$, the first gap in (2) is $\sum g(z_i)$. Its summand is strictly concave on $[0,1/2]$ with zero endpoints. If one mass exceeds half, strict subadditivity on the remaining masses and antisymmetry give equality only for at most one positive remainder. Otherwise every positive mass must equal half at equality. The submitted derivative estimate uses $\sum z_i^2\le1$ and extends to $p_i=1$ by continuity when $z_i<1$. A unit mass gives $\Delta=0$ directly.

Here is an independent check of the second inequality. Put $d=1/2-h$, $\delta_i=d(p_i)-d(z_i)$ and $R=P-tt^\top$. For a unit $v$ in the image of $R$, $v_i^2\le p_i-z_i$, so terms with $\delta_i=0$ vanish. Since $v\perp t$, Cauchy gives
$$
 |v^\top Tt|^2\le\Delta\sum_{\delta_i>0}v_i^2
 \left(d(p_i)+\frac{d(p_i)d(z_i)}{\delta_i}\right).
$$
The first part of the sum is at most $1/2$. In the second part set $r=\sqrt{1-z}$ and $s=\sqrt{1-p}$ in each coordinate. Its summand is at most
$$
 (p-z)\frac{d(p)d(z)}{d(p)-d(z)}
 =\frac{(1-r)(1-s)(r+s)}4
 \le \frac{z(1+r)}{16}\le\frac z8 ,
$$
since $(1-s)+(r+s)=1+r$. Thus $\|RTt\|^2\le5\Delta/8$, also true for $R=0$. The parallel component of $P(I+T)t$ is at least one. Rationalizing the norm costs at most $5\Delta/16$, which even gives $11/16$ in place of $7/16$.

## Equality and the two products

For $M=BW$ with polar partial isometry $W$, $MW^\top=B$ and $PW=W$. Hence $\operatorname{tr}((I+T)B)$ sums $\langle w_j,P(I+T)m_j\rangle$ over corresponding columns. Each is at most $\|w_j\|_2\|m_j\|_1\le\|m_j\|_1$ by (2) and contractivity. At equality every nonzero $m_j$ requires $\|w_j\|_2=1$, so their count is at most $\|W\|_F^2=\operatorname{rank}M$. They are independent. Each direction $t$ has at most two coordinates and $\Delta=0$, forcing $Pe_i=t_i t$ wherever $t_i\ne0$. A shared coordinate would give collinear directions. Conversely disjoint supports of size at most two give $B=\sum_j\|m_j\|_2 t_jt_j^\top$ over nonzero columns and scalar equality on each support. This includes the empty sum. The stated Gram blocks follow, and their rank counts the columns required. Equal-width factors of that Gram are related by extending the isometry on their rows.

For nonzero $M$, $B\succeq aP$ and $T\succeq0$ give the complementary charge $a\sum p_i h(p_i)=aD(I-P)$ for any positive singular list. Cauchy gives the row contribution $B_{ii}(1/\sqrt{p_i}-1)\ge a(\sqrt{p_i}-p_i)$ when $p_i>0$. Zero rows cost zero. Averaging gives $aH(P)$. The [one-threshold comparison](../../axes/complement/README.md) uses $2F=\|P-Q\|_*+\|P+Q-I\|_*-n$. Unmatched lines contribute zero after subtraction. The column lengths use half the angle between the two reflected coordinate vectors. Folding to acute lines and applying the angle triangle inequality through the coordinate axis gives $F\le H(P)+H(Q)$ by concavity and monotonicity of $\cos x+\sin x-1$ up to $\pi/4$.

## Boundaries and scope

On the example plane $T=I/(\sqrt3+1)$, $\operatorname{tr}B=3/2$ and the row excess is $(\sqrt{13}+1)/\sqrt6-3/2$. The Gram has three connected coordinates and rank two, so the charge above $0.549$ is strict in every private basis. The line $(4,3)/5$ gives equality at $2/5$. Repeating that column preserves the individual column equalities and breaks matrix equality. Full row rank gives $T=0$ even with overlapping columns.

In the [shared model](../../papers/shared.md#1-what-is-shared) with product operator norms at most one, integer outputs with correct means give $D-N\ge e(M)$ within each mode by $Z^2\ge|Z|$. The in-range ternary fields cost $2k(m+n_1+n_2)$ bits with supplied real transforms. Two supplied modes add one bit. The bound adds no fields.

At the other floor a nuclear dual contraction must have unit entries on the support of the other product. This forces a partial matching and a diagonal output Gram. Simplicity of the full output Gram, including zero, then fixes the axes up to signs and permutations. For $A=I_3$, $C_2=e_1$, $C_1=(0,4,3)^\top/5$ the original axes charge $2/5$. Rotating the repeated kernel aligns both lines and attains zero with the identity weight.

This gives a fixed-basis converse and the least-scale paired bound. Charging multiple spectral levels, the [general weighted frontier](../../plans/weighted-planes.md), paid transforms, clipping, unrestricted couplings, vector codes and nested lattices remain outside this conclusion.

## Replay

Both transcripts matched with Python 3.11.15. The [independent check](check.py) uses $N B=MM^\top+\sqrt{\det(M^\top M)}P$ for two columns with $N=\|M\|_*$. This follows on each singular line, including rank one. The 70 classes under row signs and permutations cover all 6,561 ternary $4\times2$ matrices. Rational enclosures certify 6,160 strict gaps and enclose zero in the 401 predicted equalities. The proof supplies exact equality. Further tests cover near-parallel columns and private rotations tending to identity.

~~~sh
set -e -o pipefail
for d in artifacts/tc-followup/axes/diagonal-cost artifacts/tc-followup/reviews/second-cost
do
  shasum -a 256 -c "$d/inputs.sha256"
  (cd "$d" && shasum -a 256 -c SHA256SUMS)
  python3.11 -B "$d/check.py" | diff -u "$d/check.txt" -
done
~~~
