# Separated switch prices and deterministic contact

**Supported under the stated assumptions.** This internal Codex AI review checks the [price proof](../../axes/ratio-support/README.md) at `61ac5470bb59` and its manifest at `4e867dae0121`. The [input hashes](inputs.sha256) give the full revisions. The submitted replay matched. The all-price bound, the conditional polygon and the exact list of deterministic contacts hold. The [additional local test](local-test.md) and the smaller constants below are new deductions for independent checking. The verdict on the submission uses neither.

The active singular lines come in finitely many orthogonal reducing planes. There are no other active directions. Each switch group has a common **ordinary** angle and common scales on both tasks. Its two priced scales coincide at its switch. Tied ratios alone would leave the normalization in the proof unjustified. There is no relative magnitude condition across different switches.

## The cap and the two branches

Write $U,V$ for the tied frames of rank $h$. The rows of $U,V$ have lengths $\sqrt p\,\xi,\sqrt p\,\eta$ and their outer products sum to $cI_h$. If $k$ terms have $pt>c$, project on the left off the span of their first factors. At least $(h-k)_+$ dimensions survive. Subadditivity of the nuclear norm bounds the sum of the remaining $pt$ below by $c(h-k)_+$, even for dependent factors. The capped sum is at least $ch$. The traces in $Q$ then give $hA$ or more.

On a unit projected direction, the frame $(U,(V-cU)/s)$ gives
$$
 z^2-2(1+c)t\le s^2\le z^2-2(1-c)t.
$$
Also $z$ is at most the norm of a sum of two unit vectors from the two frames, at most $L$. This uses normalization before computing $\xi,\eta$. For $z>1+c$, $t\ge z-1>c$. At the kink $p=c/t$ the normalized overcharge is bounded by
$$
 \frac{(z-s)(z-1-c)}{A(t-c)}
 \le\frac{2(1+c)(z-s)}{A(z+1+c)}\le\rho.
$$
At $p=1$ the charge is strictly smaller than $z$ since $z-s<2$. At zero both sides vanish. Affinity on each piece and concavity of the allowance give (3).

For the other plane use $|Y|-XY\ge(1-\chi)|Y|$ and $|Y|\ge s'-\chi$. The slack is at least $(1-\chi)(a-b(1+s'))\chi$, giving (4) with the stated sign for either signed projection. Its sum uses the **signed** cross term, so $W$ charges $a+b(c'+s')$ on summation.

* Below or at $\chi=1/(R-2)$ the lower bound in (4) covers $(1-3/R)x$. With $k=1-3/R$ the difference $1+q(2k-k^2)+q^2k^2-[1+q(2k-k^2)/2]^2$ reduces to $q^2 k^3(1-k/4)$. It is positive for $q>0$. The resulting increment covers $pq\rho\,\xi\eta$ by $\eta\le1$.
* Above the cut, $(R-2)(1-\chi)\ge 1/\chi-1$ and $y\le x/(R\chi)$ give $x+y-W\ge(y-x/R)_+$. Thus the second pair of coefficients pays $W$. In (6) the heavy coefficient uses $1-2q/R-pq/R^2\ge1-q(2/R+1/R^2)>0$. The square root lies above the chord to the endpoint $1-\epsilon$. For the lighter coefficient $1+q+q^2-(1+q/2)^2=3q^2/4$. Now $\eta>c$ and $\xi\le1$ give $\eta/2-\epsilon\xi\ge\xi\eta(1/2-\epsilon/c)$.

These are strict for $0<p<1$ and $z>1+c$, including unused mass in the first case. For $z\le1+c$ use $Q\le pz$ and the quadratic means. In the combination step, each task's squared row length equals the weighted average of the corresponding radicands in (5), after restoring task order and including unused mass. The concavity direction therefore preserves the lower bound. Private frames preserve each row length.

## Interval signs

The submitted square-root enclosures use positive divisors. In particular the lower bound on $L$ exceeds the upper bound on $s$ in the tested boxes. The two enclosures of $\sqrt{1-2/R-1/R^2}$ stay strictly between zero and one there. Hence using the left endpoint in the lower bound for $1/2-\epsilon/c$ has the correct direction.

There is also an endpoint proof. Put $H=\sqrt{(1+c)/2}$. Then
$$
 \rho=\frac c{1+s}+\frac{1-H}{1+H}.
$$
The first term has derivative $1/[s(1+s)]$, increasing in $c$. The second is $2/(1+H)-1$, convex by concavity of $H$. Thus both $\rho$ and $\rho+\epsilon/c$ attain maxima at interval ends. The [independent checks](check.py) give minimum margins in (2) of at least $8786$ and $3997$ millionths respectively. The wider interval also passes at $R=35$ and fails at $34$. At $c=1/5$ the original test fails at $19$. At $c=4/5$ the first term alone equals $1/2$ and the second is positive. This last check covers every finite $R$ and the limit.

## Prices, policies and equality

At fixed axes, each row excess is nonnegative by subadditivity of the nuclear norm over rows. The two sides of (1) are affine between consecutive switches. Include zero, then use monotonicity of the left side beyond the last switch. This gives all prices even when the heavier task changes from one plane to another.

In the [ternary model](../../../tc-overnight/shared/theory/weighted-planes.md#assumptions-and-formula), integer outputs and the conditional product means give $E_t\ge\|T_t\|_{1,e}-\|T_t\|_*\ge r(T_t)$. The bound survives averaging. The joint active space is contained in $\operatorname{im}A$. Choose the aligned plane axes first and complete through this image. Lift these image axes to independent preimages, then append a scaled kernel basis. This invertible gauge makes the shared weight a deterministic partial identity. The unpriced operator norms bound the active inputs by one and one finite kernel scaling puts the remaining rows of both inputs in range. Private axes isolate the singular columns. Adjacent rounding now attains the absolute means as entrywise second moments. The vertices and all tied subset assignments follow. Mixing neighbors needs one supplied mode bit beyond $2k(m+n_1+n_2)$ scalar bits with free real transforms and an expected ceiling.

At positive supporting price $\lambda$ put $H_\lambda=\sum\min(a_i,\lambda b_i)w_i$ and $R_t=r(T_t)$. At ceiling $B\ge E_2$ all four terms below are nonnegative.
$$
 E_1-(H_\lambda-\lambda B)=\lambda(B-E_2)+(E_1-R_1)+
 \lambda(E_2-R_2)+(R_1+\lambda R_2-H_\lambda).
$$
Thus contact forces $E_2=B$ and row equality. For a deterministic limiting sequence the same conclusions hold on the limiting row costs by compactness of the outer axes. No compactness of the inner gauges is needed.

Strictness excludes positive tied projections above $1+c$. Equality in both means then makes the lengths add separately by task. The other planes have $\chi=0$ or $1$, charging zero excess to the heavy task and the whole plane cost to the light one. In the tied group $z=s$ forces $t=0$. At $z=1+c$ the lengths are both at least $c$. No outside projection can match both. At $\chi=0$ or on unused mass one length vanishes, and at $\chi=1$ the ratio is at most $1/R<c$ by (2) and $\epsilon>1/R$. Hence $p=1$ and $t=c$.

If $d_1,d_2$ count $(1,c),(c,1)$, then
$$
 2h=2hs^2+2c^2(d_1+d_2).
$$
Thus $d_1+d_2=h$. The separate traces force total masses $d_2,d_1$ on $(s,0),(0,s)$, allowing fractional projections there. The tied priced excesses are $w(d_2,d_1)$ in normalized units. This proves the claimed subset costs and the strict deterministic gap at every missing ceiling on the declining polygon. On its flat continuation budget saturation is unnecessary.

## Two checks of the interpretation

* In the submitted three-plane example the [replay](check.txt) integrates signed adjacent draws for all eight assignments. It recovers the four vertices and the midpoint $(1039/13000,63/325)$ in $(E_2,E_1)$ order. At price two only the two neighboring assignments give contact costs. The preceding equality proof excludes any limiting deterministic policy at the midpoint. The scalar charge is $144$ bits before the mode bit.
* For a mixed equality row take four planes of cosine $3/5$, sine $4/5$, with $20a=(1,1,20,1)$ and $20b=(1,1,1,20)$. At price one the contact pairs in fiftieths are $(1,3),(2,2),(3,1)$. Align planes one and three to task one and the rest to task two. Rotate just the complementary axes of planes one and three together by the same cosine and sine. On each, task one still vanishes and task two retains length $s/20$. The two task-two rows on the first aligned axis and one mixed complement have a nonzero inner product and are linearly independent. No private isometry makes them both one-sparse. Thus a row equality orientation can fail to attain entrywise equality, although its costs are attainable on the original axes.

The result settles the conditional polygon for this part of the [weighted target](../../plans/weighted-planes.md). Unrestricted scales and angles, the exact deterministic values between contacts and the [full OP4 criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) remain open here. In particular, the model leaves real transforms free, excludes clipping and does not price general vector or nested-lattice codebooks.

## Smaller ratios when both angles are bounded

This additional deduction uses the [local test](local-test.md) and awaits independent checking. If **all** cosines lie in one of the stated intervals, the following integer separation factors suffice. These are the least integers for uniform validity of (5) on the corresponding interval.

| Cosines | $R$ | $\chi_0$ | $r_0$ |
| --- | --- | --- | --- |
| $[1/5,3/5]$ | $7$ | $2/5$ | $1/10$ |
| $[1/10,71/100]$ | $13$ | $1/4$ | $1/17$ |

Put $r=1/R$. The tied angle passes (L) with $r_0$ in place of $r$. Below or at $\chi_0$ take $d=1-(1-2r)(1-\chi_0)$ and $e=1$ in (6). As in the first branch of the local test, the normalized increment is at least $(1-d^2)/(2-3q/2)$. In both rows of the table $1-d^2>\max(2/3,2u)$ with $u=c/(1+s)$, so this covers $u+g(q)$ strictly.

Above $\chi_0$ put $D=1-r(1+1/\chi_0)>0$. Using $|Y|\le c'+s'\sqrt{2(1-\chi)}$ gives
$$
 \frac{W-x}{x}\le-D(1-\chi)+r c'+r s'\sqrt{2(1-\chi)}
 \le r c'+\frac{r^2(1-c'^2)}{2D}.
$$
The last bound increases with $c'$ on the interval since $D>r c'$. Its maxima are $121/1225$ and $118559/2080000$, respectively less than $r_0$. Thus $x+y-W\ge(y-r_0x)_+$ by (4), precisely the hypothesis of the second branch of the local test with $r_0$. Equality still uses $c>r_0$, since $W=x+y$ at $\chi=1$ forces $y\le r_0x$.

For the sharp integer boundary use $(C(t),S(t))=((1-t^2)/(1+t^2),2t/(1+t^2))$. On the tied plane put $t_0=1/10000$, $\xi=C(t_0)$, $\eta=c\xi+sS(t_0)$ and $p=c/(\xi\eta)$. On the other plane take $c'=c$, $X=C(1/n)$, $Y=cX+sS(1/n)$ and $a=21/20$, $b=a/(R-1)$ in normalized units. The [exact comparison](check.py) gives strict failure of (5) with $(c,s,n)=(3/5,4/5,16)$ at ratio six and $(40664/57305,40377/57305,36)$ at ratio twelve. These are failures of the local charge. Can a different summed argument retain the polygon at these ratios?

## Replay

Run from the repository root with Python 3.11.15. The checks use fractions, integer square roots and sign-safe squaring. They include 2,160 mixed rows on both sides of the cap, repeated ties, an unused dimension, both task orders and explicit local failures. The general bounds are analytic.

~~~sh
set -e -o pipefail
p=artifacts/tc-followup/axes/ratio-support
d=artifacts/tc-followup/reviews/ratio-support
for bundle in "$p" "$d"
do
    shasum -a 256 -c "$bundle/inputs.sha256"
    (cd "$bundle" && shasum -a 256 -c SHA256SUMS)
    python3.11 -B "$bundle/check.py" | diff -u "$bundle/check.txt" -
done
~~~
