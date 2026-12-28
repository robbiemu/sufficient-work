# Charging both observation tables for supplied selections

26 December 2026 UTC. Internal Codex check of the [plan](../../plans/uncertain.md) and [pinned inputs](inputs.sha256). This carries no human or outside-author review status. I used exact algebra and small synthetic examples. I did no archived panel replay, model run, timing or external paper verification.

**Finding.** Both error prices in [the joint screen](../../probes/uncertain.py) are sufficient under their own precision assumptions. Each can pass on an example where the other abstains. The [strict API](../../probes/certify.py) for an exact visible triple gave the correct rational decisions. The measured joint screen has a comparison assertion that can stop on valid rational centers. Its floating diagnostics and string conversion also limit the input range.

## What each price buys

Use the [affine support](../../probes/support.md) with two fixed 16-of-64 sets, centered weights $c,d$, $z=c-d$, $s=ac+bd$, $J=ss^\top-Kzz^\top$ on candidate rows and zero query entries. Here $\rho=4/5$, $K=1-\rho^2$, $a=1-\rho\lambda$, $b=1-\rho/\lambda$ and $A=a+b>0$. For $r_i=(e_i,-w_i)$, $v=(s,-u)$ and $q=\sum z_i r_i$, form

$$
D=vv^\top+K\left(\sum_{\text{switches}}\mu_i r_i r_i^\top-qq^\top\right),
\qquad L=J-D.
$$

As in the [earlier audit](../support/review.md), weighted Cauchy makes $D$ positive semidefinite. The weights satisfy $\sum 1/\mu_i\le1$, including an empty sum. For a feasible true visible block $P$ and full Gram $F$, $P$ and $F-P$ are positive semidefinite. Then $\langle J,F\rangle$ exceeds or equals $\langle L,F\rangle+\langle D,P\rangle$ by $\langle D,F-P\rangle$. A positive lower bound implies nonzero updates and strict cosine above $4/5$ by AM–GM.

Below, use reported centers in the costs, with $p_i=P_{ii}$ and $U(x)$ the outward root. Count both orders of each off-diagonal pair. The output field `common` charges all 330 observed slots of $F$ against $L$, plus the 266 slots of $P$ involving queries against $-L$. The candidate off-diagonals of $L$ vanish. Each coefficient pays its absolute value times $e$ times the diagonal or outward geometric mean. This charges errors on the two tables separately even for zero reported cross terms.

* The **entrywise** extra charge is $e\sum_i |D_{ii}|p_i+e\sum_{i\ne j}|J_{ij}|U(p_i)U(p_j)$ on candidate rows, plus $e\sum_i|J_{ii}|(U(p_i)^2-p_i)\ge0$. This last term comes from subtracting the original diagonal inside the grouped products. The center needs contractions of the same reported visible Gram. A separate rounding error in the contractions needs its own allowance.
* The **aggregate** extra charge is $e\sum_i|L_{ii}|p_i+e A(\rho\lambda X+\rho Y/\lambda+2U(XY))$. The visible triple is $X=c^\top Pc$, $Y=d^\top Pd$, $Z=c^\top Pd$ on the centered sum scale. This follows from $\langle J,P\rangle=A(2Z-\rho\lambda X-\rho Y/\lambda)$. The three observations need their own error bounds. The aggregate contract uses 330 observations per side plus these three moments. Entrywise pricing covers 330 full and 2,346 visible slots.

[Independent check](check.py) · [Transcript](check.txt). I constructed a 15-group numerical panel, ran [the paid caller](../../selection/paid.py) and [the joint panel routine](../../selection/check_observations.py), and rebuilt $D$ by rank-one additions. For both proxies and both queries the exact sum of component centers differed from the whole numerical sum. The eight trial centers and fees matched the independent upper-triangle sums, including strictly positive padding. Both pass and abstention occurred. The routine checks full and visible orderings, supplied lists and signs at the angular cutoff. It does not compare the continuous cosine to the prior `actual.cos` field. Its joint timer includes proposals and the old support comparison. New acquisition and independent per-method elapsed costs remain unmeasured here.

## Two directions of separation

Take winners $0,\ldots,15$ and $1,\ldots,16$. Only switches 0 and 16 have hidden squared norm $n$, orthogonal to four orthonormal hidden queries. Only common winner 1 has a visible component, of length 4. Thus $X=Y=Z=9$. The trial is 1 and both switch weights are 2. In units of $36/25$ the center is $1-n$, common cost is $en$, entrywise extra cost is $e$ and aggregate extra cost is $9e$. At $e=1/1024$ the respective strict thresholds are

$$n<1023/1025,\qquad n<1015/1025.$$

Each equality and its two bracketing binary64 values gave the expected decisions. For the reverse case set $n=0$ and add visible values $64,-64$ to common winners 2 and 3 on the same line. The triple stays fixed and the entrywise cost becomes $33^2e$ in those units. Only the aggregate test passes.

## Guard and failure boundaries

With hidden candidates zero, visible moments $(1,r^2,Z)$ and trial $r$, the strict rational lower bound is $2[2-\rho(r+1/r)](Z-\rho r)$. All 25 tests agreed, covering scalars just inside either endpoint, exact equality, adjacent binary64 values and perturbations of $2^{-16000}$. Four endpoint and exterior trials were rejected. This API requires a checked hidden bank with positive tolerance and exact visible moments.

[Reproductions](limits.py) · [Transcript](limits.txt). Let $x=2/3$, $\delta=1/(3\cdot2^{44})$ and $y=x+\delta$. The root routine gives $U(x)-U(y)=2^{-41}>9\delta>U(\delta)^2$. Use the same first 16 winners twice, one unit hidden query and three zero queries. Only row 0 is nonzero, with hidden squared norm $x$, dot $1/2$ against the unit query and visible squared norm $\delta$. Its visible moments are all $9\delta/16$. At trial 1 the old support equals

$$\frac9{400}[1+4\delta-e(1+4U(x))].$$

Both joint supports replace $U(x)$ by a smaller number, respectively $U(y)+U(\delta)^2$ and $U(y)+9\delta$. The assertion on line 90 stops at the study tolerance and at $e=(1+4\delta)/(1+4U(x))$ where old support is exactly zero. The issue is ordering two conservative prices. On positive dyadic inputs the extra bit count is $\max(0,\lfloor(1-\lfloor\log_2 x\rfloor)/2\rfloor)$. The nested grids coarsen as $x$ increases, so upper roots are monotone there. Exact sums and products of the archived finite binary numbers stay dyadic.

For the two distinct sets above, zero hidden candidates and opposite visible rows 0 and 16 of squared norm $t$, the visible triple is $(t,t,-t)$. At $t=2^{1023}$ the joint screen hits [diagnostic overflow](../float-objection/review.md). At $t=2^{-16000}$ decimal conversion exceeds the default 4,300-digit limit. The strict API abstains in both cases. The joint caller also must establish consistency. Zero visible diagonals with moments $(1,1,1)$ produce two passes on an empty feasible set. The panel routine constructs a witness by checking positive definiteness of both components and forming the moments exactly.

## Scope

The [held design](../../plans/heldout.md) already pays for the lists and keys. This is a retrospective direction test. The [local LESSER account](../../../tc-overnight/reviews/rank/review.md) discusses prospective prediction. The [T criterion](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md) requires individual cutoff decisions, exact fallback and a savings count. These screens establish none of those. A follow-up is whether already paid partial rankings leave few enough possible sets to check the direction for every completion while saving any full evaluations.

## Reproduce

From the repository root with Python 3.11.15 and NumPy 2.3.5, using this host's cached NumPy path if needed, run

~~~sh
set -e -o pipefail
x=artifacts/tc-followup
d="$x/reviews/uncertain-block"
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$x/probes/test_checked.py" | cmp - "$x/probes/test_checked.txt"
python3.11 -B "$x/probes/certify.py" | cmp - "$x/probes/certify.txt"
python3.11 -B -X int_max_str_digits=4300 "$d/limits.py" | cmp - "$d/limits.txt"
env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    PYTHONPATH="$HOME/.cache/uv/archive-v0/DfeU47SZjeN3ibpV" \
    python3.11 -B "$d/check.py" | cmp - "$d/check.txt"
~~~
