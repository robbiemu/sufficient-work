# Binary64 inputs to the fixed-selection screen

**The direct-call objection holds.** I reproduced the [witness](../support/objection.py) against [the archived screen](../../probes/screen.py). The [checked entry point](../../probes/checked_screen.py) corrected all three false positives below and matched 52 additional exact boundary calculations. Its inherited numerical reporting can still round upward, underflow or abort. [Pinned inputs](inputs.sha256) · [Independent checks](check.py) · [Expected output](check.txt)

This is an internal Codex check on 26 December 2026 UTC. It carries no human or outside-author review status. I used small synthetic matrices and code inspection. I did not rerun the archived data or measure runtime.

## Three direct failures

Take the two sets $0,\ldots,15$ and $1,\ldots,16$, zero hidden candidates, four orthonormal queries and tolerance $1/1024$. Each hidden squared norm stays zero throughout its box. For any visible Gram $(x,y,z)$ of updates $X,Y$, use visible rows $(3X+Y)/2$ and $(X+3Y)/2$ at indices 0 and 16, with all others zero. The centered coefficients recover $X,Y$ on the 16-fold scale. All triples below have positive determinant. The lists are fixed inputs.

* At $(141.,141.,112.8)$ the represented cosine falls short of $4/5$ by $1/49609964645253120$. The archived box check passes. Its rational support at scalar 1 is $-1/439804651110400$.
* At $(43.,43.,34.4)$ the shortfall is $1/30258559996395520$. The archived exact check accepts a rounded zero margin.
* Set $r=9/16$ and supply the rational triple $(1,r^2,4r/5-2^{-60})$. Even here the archived direct support call returns a positive value with a binary64 trial $r$. The correct result is $-[2-(4/5)(r+1/r)]2^{-59}$.

The wrapper converts represented values to fractions before arithmetic on moments, coefficients and trials. Its inherited decision comparisons then use rational signs. An approximate proposal can affect whether the screen abstains. Callers must still justify any uncertainty in obtaining the moments. The correction covers the checked class methods. The archived functions remain callable.

## Boundary checks

For zero hidden rows take $y=r^2x$, with $r$ in $\{9/16,1,7/4\}$ and $x$ in $\{5,43,141\}$. Write $\rho=4/5$. The exact threshold is $z=\rho rx$. At trial $r$ the support equals $2[2-\rho(r+1/r)](z-\rho rx)$. Each threshold was tested as a rational, its nearest binary64 value and both neighboring binary64 values.

For a rank-one query Gram with first diagonal 1, give both switching rows unit residual lengths and zero measured dots. Give common winner 1 a projection $p$ of 0 or 4 along the first query and zero residual. Other hidden rows vanish. Write $C=9p^2/16$. For a visible triple $(16,16,z)$ the antipodal switches attain squared norms $17+C$ and cross term $z+C-1$. Both norms remain equal at any switch angle. Increasing the switch inner product increases the cross term and decreases the squared norms, proving the worst case here. The threshold is $z_0=\rho(17+C)-C+1$. At scalar 1 the box support equals

$$
\rho(z-z_0)-\frac{e}{25}(36+12C+3p),\qquad e=1/1024.
$$

The penalty terms charge both switch lengths, the common dot and query Gram, and both zero switch dots respectively. Each zero dot still has radius $e$. I tested both the exact and support thresholds with the four inputs above. Exact equality passes the cosine test. A zero support gives no strict certificate.

## Diagnostic limits

With the zero hidden fixture and $(1,1,1)$, the displayed margin and support round above $2/5$ and $4/25$ respectively. At $(5,5,4+2^{-1100})$ both display zero on a strict pass. Treat the displayed fields as approximations. The checked support method returns an exact fraction. For finite binary64 $t=2^{1023}$ the valid triple $(t,t,-t)$ has exact support $-36t/25$. The checked decision raises an overflow while converting the exact margin to a float. The scalar proposal also uses floating arithmetic. A total rational interface would need to handle proposal failures and serialize the actual rational bounds.

## Impact on saved callers

[Paid selection](../../selection/paid.py) uses the rational zero default for the full screen. Its split call uses a Gram lifted to integers by a common power-of-two denominator. The two integer weight rows are $4c,4d$. Dividing their contraction by 16 times the denominator gives exact fractions for the stored table. The internal scalar trials are rational. [Ray measurement](../../span/measure_rays.py) invokes the screen with the same zero default. Its measured centered moments divide the integer-based fractions by 256, and its pass flag uses the signed squared comparison. Neither caller passes a floating visible triple or a floating trial to the archived screen.

For a diagonal candidate Gram with entries 1 except $h$ at indices 0 and 16, $x=y=12+5(h-1)/8$ and $z=11-3(h-1)/8$. The threshold is $h=13/5$. At that nearest binary64 value and its two neighbors the reported ray cosines all equal the float 0.8 on this host. The exact flags pass only the smaller neighbor. The [synthetic batch](check.py) forces both rankings with strict cutoff gaps. At binary64 2.6 the measured float comparison passes and the exact comparison fails. The paid consistency assertion stops the batch before the screen. This separate guard depends on enabled assertions. Floating displays can vary across systems.

The direct failure gives no basis for changing archived counts. No new timing, coverage estimate or ranking guarantee follows. The [T criterion](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md) concerns cutoff decisions and exact evaluations saved. These tests start from supplied lists. A follow-up is to check a rational reporting path on the same extreme and near-threshold inputs.

## Reproduction

Run from the repository root with Python 3.11 and NumPy available. I used Python 3.11.15 and NumPy 2.3.5 from the local cache. The two upstream transcripts matched byte for byte.

~~~sh
set -e -o pipefail
x=artifacts/tc-followup
d="$x/reviews/float-objection"
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$x/reviews/support/objection.py" | cmp - "$x/reviews/support/objection.txt"
python3.11 -B "$x/probes/test_checked.py" | cmp - "$x/probes/test_checked.txt"
env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    PYTHONPATH="$HOME/.cache/uv/archive-v0/DfeU47SZjeN3ibpV" \
    python3.11 -B "$d/check.py" | cmp - "$d/check.txt"
~~~
