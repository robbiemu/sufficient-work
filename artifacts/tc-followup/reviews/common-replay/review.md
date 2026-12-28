# What the returned gradients determine

**Reproduced with a fixed integer scale.** This internal Codex review checks the
[common-row claim](../../information/common.md) at the [pinned revisions](inputs.sha256).
The [access contract](../../plans/common-probes.md) fixes the lists and 330 exact
observations. It allows arbitrary joint completions, including changes in the
orientation of unobserved rows that happen to coincide on the reference.

## Information available at each probe

The original [loader](../../reviews/qwen-angles/moments.py) selects a denominator
using the full Gram. On 17 of 22 affected panels this gives one to four more
bits than the paid entries require. Integer root enclosures can depend on those bits.

[A regression](boundaries.py) uses four orthonormal queries. Candidates 0 and 1
are $e_1,e_2$, rows 20 and 21 are $-e_1+r,-e_2+s$, and all others are $e_4$.
The masks share IDs 2 through 16 and add 0 or 1. Hidden $r,s$ both have
squared length 15. The scaled updates are $4e_1-r-s$ and $4e_2-r-s$, so the
cosine is at most $60/76<4/5$. Changing only $r^\top s$ from zero to $1/4$
changes the original scale from 1 to 4. At scale 1 the verifier abstains
and buys row 20. At scale 4 it immediately proves failure.

The [fixed reader](../../information/fixed_access.py) proves failure immediately
in both cases. Its public multiplier $2^{64}$ represents every accessed dyadic
on this replay. It rejects off-grid input. The [reader replay](../../information/fixed-access.txt)
counts 664,989 pairwise contractions among returned candidates. A [second replay](gated.py)
using integer ratios matched every probe order and decision with the same multiplier.

## Strict signs

The feasible Gram of $a,b,u$ has fixed leading block and last diagonal in
$[L^2,U^2]$. The PSD slice is compact and convex. Three hidden dimensions
suffice to realize it with fixed $a,b$, then [polygon addition](../../probes/completion.md)
realizes $u$. Both visible updates are nonzero. At a minimum of
$2Z-8\sqrt{XY}/5$ in the **completed** moments, the tangent
$2Z-4(\lambda X+Y/\lambda)/5$ uses $\lambda=\sqrt{Y/X}$. Its directional
derivative toward every feasible point is nonnegative. Thus the tangent
attains the same minimum, which proves the minimax step. For possible
success one can choose the ratio separately at each completion.

For a radius $s$, the sign of $h-2s\sqrt W$ requires checking $h=C+As^2$
before squaring. A stationary point at an endpoint is already covered by that
endpoint. [Subdivision checks](boundaries.txt) evaluated all eight polynomials
at 4,500 sample points including both homogeneous limits and 42 zero minima.
The strict verifier can abstain even away from equality. With orthogonal unit
projections, $a=b=0$ and $L^2=U^2=3$, the cosine is $3/4$. The stationary
exclusion with $W=0$ remains unresolved on cells crossing $t=1/3,2/3$.
The node budget limits expansion. A cap of two can still visit a third node
that closes immediately. The [fixed-scale run](gated.txt) used at most 31
visits per query, maximum depth 10, with no abstentions.

## Independent geometry and accounting

[The independent check](check.py) sums each of the 26 numerical tables in
recorded order. Fraction-free elimination verifies positive pivots on
distinct rows and yields the residual Gram after eliminating the queries.
It uses $v=x+y$, $w=x-y$, hidden difference $d=a-b$, $H=\|d\|^2>0$,
$R=H\|v\|^2$, $D=H\|w\|^2$, $T=Hv^\top w$. Strict success is equivalent to
$$
R>D,\qquad (9R-41D)^2+576T^2>1600D^2.
$$
At fixed $t=\langle 2u,d\rangle$, $T$ is fixed. The perpendicular part
of $2u$ has squared length $\|2u\|^2-t^2/H$. Triangle inequalities against
the perpendicular part of $a+b$ give the full interval of $R$. Integer
interval subdivision over $t$ proves universal signs. Feasible point checks
in the inner annulus prove both strict alternatives at every earlier prefix.

| [Replay](check.txt) | Pairs | Initially ambiguous | Switched | Length bound | Measured bound | Common used |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Fail | 305 | 305 | 4,050 | 2,263 | 3,335 | 8,734 |
| Pass | 343 | 340 | 2,996 | 4,038 | 6,440 | 13,190 |
| Total | 648 | 645 | 7,046 | 6,301 | 9,775 | 21,924 |

Each positive lower bound $h+1$ was checked directly at $h$, using the
initial annulus at zero. For $h>0$ the measured
version bounds every revealed sum using signed row sums on the reference.
The remaining lengths fill a ball large enough to admit both alternatives
after that shift. Every shorter transcript extends to one of these
$h$-subsets, so the argument needs no monotonicity of the numerical bounds.
With the fixed reader, unobserved dots enter only the audit. On marketing
even 51 common probes
after 12 switches leave both signs. The last probe forces failure.

Using the [prior classifications and cutoffs](../single-switch/review.md),
the 594 earlier approvals cost 4,070 rows and 798 requests cost zero.
With these stages fixed the total lies between 20,891 and 33,040 rows.
Full fallback costs 45,542. Direct checks cost 130,560 or 79,488 after
the original prechecks. These per-request counts exclude reusable storage,
score acquisition, setup, verification and update execution. The [T criterion](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md)
also requires cutoff decisions and saved scoring work. Whether another
order materially lowers the measured count remains open.

## Replay

Run from the repository root with Python 3.11.15 and its standard library.

~~~sh
set -e -o pipefail
x=artifacts/tc-followup
r="$x/reviews/common-replay"
shasum -a 256 -c "$r/inputs.sha256"
(cd "$r" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$x/information/common.py" | cmp - "$x/information/common.txt"
python3.11 -B "$x/information/fixed_access.py" | cmp - "$x/information/fixed-access.txt"
python3.11 -B "$r/check.py" | cmp - "$r/check.txt"
python3.11 -B "$r/gated.py" | cmp - "$r/gated.txt"
python3.11 -B "$r/boundaries.py" | cmp - "$r/boundaries.txt"
~~~
