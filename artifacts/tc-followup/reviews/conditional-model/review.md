# Direction risk before the full winners are known

**The conditional bounds hold, and the saved decisions reproduce.** This internal
Codex review covers the [prospective model](../../probes/structure/README.md)
and [companion moments](../../probes/structure/moments.md) at
[manifest](../../probes/structure/SHA256SUMS) SHA-256
eeebf4402eea5d643d552948b2422ebb964faca3adc48b9286b5511ddea3d490,
and the [retrospective comparison](../../query-orientations/README.md) at
[manifest](../../query-orientations/SHA256SUMS) SHA-256
28525dfcbb7fcbdfc70ffdcf9c15828b07289265433cf09edd71b2503eb0e24f.
All 31 first-query suffix directions released at precision 1,024 passed.
All came from the six-block model. The moment check challenges the population
assumption supporting those releases.

## Crossings and sharpness

I treated the projection, proposal, features, query, distance bounds and
positive lower bound on the proposed update norm as fixed by the observations.
Conditional on those and the latent state in (1), the gap has mean
$\beta+t\gamma$ and standard deviation at most
$(s_i+s_j)\sqrt{(1-t^2)/d}$ by the triangle inequality in mean square.
With both endpoint means positive, differentiating $(1-t^2)/(\beta+t\gamma)^2$
gives $-2(\beta t+\gamma)/(\beta+t\gamma)^3$.
This gives (2) by Cantelli and averaging. Each pair may use its own worst
strength. The opposite-score example gives $500/7061$ actual risk against
$5/133$ from incorrectly dropping covariance.

For $h>0$ exchanges the full order puts every entrant above every displaced
insider, with priority resolving ties. The average of those $h^2$ vector
differences is the update difference divided by $h$. Jensen therefore bounds
its unscaled squared length by the sum of the $h^2$ squared distances.
A failed angle costs at least $(1-\rho^2)L^2$ of this sum, including a zero
second update. Capping any term at the entire required cost preserves the
implication. Taking expectations proves (3) without revealing the full list.
Five misses similarly force at least 25 crossings. The Kendall target fails
at 505 inversions among 2,016 pairs.

The scalar upper mass is attained by the two-point law when the lower point
is feasible. Moving the top point above the threshold gives strict crossings
approaching the bound. In the 64-row example the conditional transverse
energy of $R$ is $63\sigma^2$ on average. With its query variance and the
64 equally weighted axes of $O$, the stated covariance caps hold.
The full list exchanges $I$ for $O$ on the low draw and for $R$ on the high
draw. Four times the proposed and adverse hidden sums have dot at most
$-3A^2+2Ah^2+h^4$ for residual length $A$ of $R$. Adding the visible dot
still gives a negative result. The cheap exchange stays below the distance
budget. The [exact replay](check.txt) gives respective limits $25/649$ and
$25/409$. These examples supply $k_O=k_R=1/2$. The empirical feature would
give $0,-1$, so these examples leave sharpness for that feature untested.

At radius 43 the positive rows have keys at least $7/\sqrt{65}$, and
$I$ has numerator at least $h^3-h^4>0$. A failure requires $R$ to have
positive key, hence $U_R>32/43$. Conditioning on the true lengths gives
$1849/37801<1/20$ using the largest allowed bias. The inactive case is safe.
At 44, $A=44$ and $a=8/11$ keep $v_R=-32e_1$ and give actual failure
$255234375/4835275351>1/20$. Larger envelopes retain this law.

## How stale moments can approve only failures

Inspecting $R$ first and releasing only for a nonpositive key is safe
pointwise in the two fixed-length families. A general pilot needs (1) for
the remaining rows **given the stopped transcript**. With independent pilot
coins and probes confined to the selected classes, independence across
classes at a fixed latent state preserves the law on untouched classes at
that state. In a touched class, each remaining score needs to be known or
have its conditional guarantee established again. A shared label alone
gives no such guarantee.

For a stress case put $O,R$ in one dependent class at $a=4/5,h=1/1000$.
Keep their original one-row laws. Write $p=609375/15881839$ for the high
mass of $R$. If the transverse innovation of $O$ is a particular signed
axis, force $R$ high. Otherwise draw high with probability $(128p-1)/127$.
The original initial moments hold because the specified axis has mass
$1/128$. Probing $O$ reveals the event. Releasing only on it with the stale
bound below 5% gives **failure on every approval**. The conditional mean of
$U_R$ there is $.801$, exceeding every allowed $t/2$. This violates the
stopped-transcript hypothesis precisely where it matters.

## Moments with both lists supplied

For (5), each centered linear or pair term is uncorrelated with every other
term by integrating a centered endpoint appearing once. Diagonal terms are
constant. The covariance caps give the stated variance, with equality for
common scaled plane projectors containing the means. For the fixed-test
equality criterion I retained integer $d$ and ambient dimension at least $d$.
On a tight edge of positive variances, the second covariance has rank at
least $d$ inside the first one's top eigenspace of dimension at most $d$.
This propagates the same plane along each component. An isolated index
needs only its own linear vector in the plane.

For (6), writing $x=\theta/(1-\theta)$ gives derivative sign
$L\mu_0-2D\mu_1-L\mu_1x$. Both positive endpoint means and one fixed
linearization scale are essential. I recovered the first passing dimensions
52 and 2,230 and the interior law with failure $1/4$.

For (7), two incident squared errors have covariance equal to that of their
conditional means given the shared direction. Summing the variances of the
incident conditional sums thus covers all cross terms. The bounded quadratic
part and the mean-shift part contribute at most
$3(1-\theta)^2/(nd^2)$ and $6\Lambda\theta^2(1-\theta^2)/(md)$ respectively
after division by $m^2$. At the true strength the standardized centered
error dominates the infimum and has second moment at most one. At strength
one use zero. Convexity and Cantelli then work for fixed averages with
arbitrary dependence across panels. The [independent check](check.py)
also enumerates 256 four-row axis draws with common mean length $2/3$.
It attains (5), including nonzero linear terms, and checks the discrepancy
variance cap with both incident and disjoint edges.

## What the saved panels show

The [plan](../../plans/query-orientations.md) describes a retrospective check.
The original scripts reproduced the CSV and report byte for byte.
The [independent reader](panels.py) rebuilt the projections from the packed
dyadic arrays by group name. It used the full query energy alone to choose
the shortest qualifying suffix. All choices had proper depth. The decision
function received visible data, full candidate squared lengths and full
query squared length. Full order and hidden query dots entered verification.

Integer square roots enclose each normalized score, amplitude and signed
loading to $10^{-20}$. The positive part of the gap factor in (2) is
nondecreasing in both $\beta$ and $\gamma$ when set to zero on a failed
endpoint test. I bounded the probabilities and capped weights outward,
then compared both ends of each sum with its strict release threshold.
All 7,200 decisions agreed after recomputing 967,680 pairs in 480 comparisons.
Each probabilistic decision total was over $10^{-9}$ from its threshold.
The [ledger](panels.txt) also checks every target, cost and printed group
mean. No archived release was wrong.

For the scalar diagnostic, $Z\ge z$ for $z\ge0$ exactly when
$z\le A$ and $(A-z)(C+z)\ge\max(0,B)^2$, by the quadratic root formula
and $B^2\le AC$. This checked both sides of every printed 12-place result.
At the true common $t<1$, the expected normalized squared error is at most
$1/d$, so $\mathbb E Z\le 1/d$. At $t=1$ the scores equal the features
almost surely and the infimum is zero. Averaging over latent
effects and fixed panels, then applying Markov, needs no independence.
The first-query suffix mean $.04542467$ gives single-test upper tails
$.34397611$ at 64 and $.02149851$ at 1,024. These are exploratory checks
on previously seen panels. The weaker precision surviving one check and the
observed success of releases supply no deployment calibration.

| First-query suffix direction | Approved | Fallback rows | Resumed visits | Restarted visits |
|---|---:|---:|---:|---:|
| Deterministic | 17 | 5,568 | 43,712 | 61,696 |
| Signal at 64 | 18 | 5,504 | 43,584 | 61,312 |
| Signal at 1,024 | 31 | 4,672 | 40,512 | 56,320 |
| Either deterministic or signal at 64, post hoc | 20 | 5,376 | 43,072 | 60,544 |

The first-query centered and signal decisions agree throughout. At 64 the
two direction rules in the last row overlap on 15 panels. Adding pointwise
safe approvals preserves a conditional risk bound for that endpoint. At
1,024 the 31 approvals already include all 17 deterministic ones. They
comprise 30 primary and one paired panel, with 26 perfect sets, four at 15
hits and one at 14. All 20 twelve-block panels were refused.

The comparison uses 47,616 direct candidate visits, 20,608 partial visits,
744 validation blocks, all readouts and 6,656 supplied lengths. Resumption
charges the missing blocks on refusals. Restarting adds their entire direct
cost to the partial visits. Key lines require a full reverse traversal.
Acquiring lengths from fresh full gradients consumes first-use savings.
The diagnostic also needs hidden dots. Pair operations, storage and update
construction cost extra. I checked the stored summaries only. I ran no
model, training or timing and established no checkpoint arithmetic guarantee.

This addresses the prospective diagnostic in the repository's
[LESSER framing](../../../../investigation/b5b93d2d-6e5b-4679-92be-417d295592cf.md).
[T](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md) still asks for
deterministic individual decisions at a fixed cutoff with savings.
A useful next check would fix the feature and precision in advance and
charge for lengths on fresh twelve-block panels.

## Replay

From the repository root run the [commands](commands.sh) with Python 3.11
and assertions. I used 3.11.15. The [inputs](inputs.sha256) pin the two
packets and the underlying bank manifest.

~~~sh
bash artifacts/tc-followup/reviews/conditional-model/commands.sh
~~~
