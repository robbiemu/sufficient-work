# The optimal query-independent angle record for a strict cosine cutoff

**What should be kept when a candidate gradient is too large to store?** Suppose we can regenerate its output block or a specified suffix, and can retain three bits from an earlier evaluation. The following optimum concerns how far a robust cutoff decision can be from the boundary and still be lost to those three bits. It makes no assumption about how often such margins occur.

[T's question](../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md) · [Decision plan](../plans/angle-cutoff.md) · [Finite code plan](../plans/angle-bits.md)

## The decision and the cost

Fix $g=(h,u)$ with $h\ne0$ in a known orthogonal block and a nonempty real hidden space. A future validation query $q=(p,v)$ is normalized to unit length. The score is $\langle q,g\rangle/\|g\|$ and acceptance means **strictly above** a fixed $\tau\in(-1,1)$. Normalize the query once. The encoder knows the candidate, projection and cutoff but has no information about the future query. It gives the decoder one symbol from an alphabet of size $m$. The decoder also knows $h$ and the entire query. Only this information can be used before choosing a full probe of the row. Hidden vectors can vary independently across rows.

Write
$$
 e=h/\|h\|,\quad \theta=\arctan(\|u\|/\|h\|),\quad
 a=p^\top e,\quad b=\|v\|,\qquad 0\le\theta<\pi/2.
$$
Given $\theta$ but no hidden orientation, the minimum and maximum scores are
$$
 L(\theta)=a\cos\theta-b\sin\theta,\qquad
 U(\theta)=a\cos\theta+b\sin\theta.
$$
Both extrema are attainable, also with a one-dimensional hidden space. If $v=0$ they coincide. Define the margin available to a length-only decision by
$$
 d_\tau(\theta,q)=\max\{0,\ L(\theta)-\tau,\ \tau-U(\theta)\}.
$$
It is zero on an interval straddling the cutoff and at contact. A large **realized** score margin alone need not give a positive $d_\tau$.

The loss of a summary is the supremum of $d_\tau$ over inputs requiring a full probe for a correct decision, using zero for an empty supremum. In particular a decoder cannot certify when two inputs with the same visible data, message and query lie on opposite sides. The coding objective minimizes the worst margin lost across all queries and candidates. This is distinct from optimizing a mean count for a known query distribution.

## A sharp finite-rate guarantee

**Theorem.** Let $\Delta=\pi/(2m)$, $t=|\tau|$, $\beta=\arccos t$. The smallest possible loss over all deterministic encoders and sound decoders is
$$
 \boxed{\displaystyle R_m(\tau)=t-\cos(\beta+\Delta)
          =t(1-\cos\Delta)+\sqrt{1-t^2}\sin\Delta .}                  \tag{1}
$$
Use equal angular cells $[j\Delta,(j+1)\Delta)$ and retain $j$. The code works for all cutoffs simultaneously, even though the lower bound grants a fixed cutoff to the encoder. At zero cutoff the price is $\sin\Delta$. For $\tau=1/4$ and three bits it is about .194. Exact orientation remains unknown even with unlimited angle precision.

**Upper bound.** Consider a row that still admits opposite decisions in its cell even with exact arithmetic. Take a completion giving the opposite decision and transport its hidden unit direction to the true $\theta$, using any direction if necessary at zero. The two normalized gradients are at angular distance at most $\Delta$. Their angles to $q$ therefore differ by at most $\Delta$ by the spherical triangle inequality. At the true $\theta$ every orientation lies on the decided side when $d_\tau>0$. Reflect both scores and the threshold if $\tau<0$, keeping the original equality convention under reflection. On the lower side of $t$ the robust margin cannot exceed $t-\cos(\beta+\Delta)$. On the upper side it is bounded by $\cos((\beta-\Delta)_+)-t$. This too is at most (1). For $\Delta\le\beta$ use $\cos(\beta+\Delta)+\cos(\beta-\Delta)=2t\cos\Delta\le2t$. For $\Delta>\beta$ use monotonicity of the lower-side expression and the comparison at $\Delta=\beta$. The proof permits either treatment of equality for this bound.

**Lower bound.** Fix the visible row $h$ and a single hidden unit ray $w$. Even an encoder seeing the whole gradient has to label the family $u=\|h\|\tan\theta\,w$. For arbitrarily small $\varepsilon>0$ there are two angles $\theta_1<\theta_2$ with the same symbol and $\theta_2-\theta_1\ge\Delta-\varepsilon$. Use $m+1$ equally spaced points from zero to just below $\pi/2$. For a nonnegative cutoff take
$$
 q=(\cos\omega\, e,\sin\omega\, w),\qquad
 \omega=\theta_2+\beta-\eta ,
$$
with $\eta>0$ smaller than $\beta$ and the separation. Here $0<\omega<\pi$. On this ray both actual scores are upper extrema. The second exceeds $t$ while the first is strictly below it with robust margin
$$
 t-\cos(\beta+\theta_2-\theta_1-\eta).
$$
The common message cannot resolve the first row without a probe. For a negative cutoff negate this query. The first row is then above the cutoff even at its minimum and the second strictly below it. Let $\eta,\varepsilon$ decrease to zero. This gives (1) for arbitrary code cells and even if a zero visible query is disallowed, since one can avoid that single angle.

**Two useful variants.** For the maximum inflation of the upper endpoint or deflation of the lower endpoint relative to the exact angle, the optimum is $2\sin(\Delta/2)$ for summaries of the length. It is bounded by the chord distance at fixed orientation. For the same two angles, the unit query parallel to the difference of the two unit candidate directions has a positive hidden component along $w$, and attains the corresponding chord difference in upper endpoints. A single angular code attains both guarantees.

Even arbitrary joint encoding of $n$ rows in $M$ messages cannot improve (1) for the worst individual margin **before any probes**, with $m=\lfloor M^{1/n}\rfloor$. Apply the preceding grid independently in $n$ coordinates. Two of its $(m+1)^n>M$ panels collide, and some coordinate has the separation used above. Choose the query for that coordinate. The product code fits. After revealing another row a joint code can convey information about its neighbors, so this lower bound is a pre-probe statement. With individual codes and independent completions, other probes reveal nothing about this row.

## How to use the record

For the encoded cell compute the infimum $\ell$ of $L$ and supremum $u_*$ of $U$, retaining whether the lower endpoint is attained. Evaluate $a\cos\theta+b\sin\theta$ at both ends by limits and at its maximum in the interior, if present. Use the same method with $-a$ and negate the result for the infimum. For $a>0$ the candidate interior point is $\arctan(b/a)$, with value $\sqrt{a^2+b^2}$. For $a\le0$ the maximum is at the right end. Endpoint attainment needs care when the function is constant. Include an extremum attained anywhere in the cell. This works for $m=1$ with no prior information and unbounded hidden length.

* Accept when $\ell>\tau$, or $\ell=\tau$ is unattained.
* Reject when $u_*\le\tau$.
* Otherwise buy the exact row and decide by the strict full score.

Exactly $n$ minus the number of ambiguous rows are saved relative to direct full scoring. For each ambiguous row there are two admissible completions with opposite answers, so changing just this row can invalidate any unprobed decision whatever the other replies. The count is pointwise optimal for this information, including adaptive probes. In particular every row with $d_\tau>R_m(\tau)$ saves a probe. If a numerical implementation uses closed outward enclosures it may also send near contacts to fallback. It must charge these separately. Use full scoring or the caller's defined invalid-input response on malformed inputs. A zero full denominator has no cosine.

**A boundary at zero.** With one bit and $q=(1,1)/\sqrt 2$, $h=1$, the lower endpoint on $[0,\pi/4)$ is zero and is unattained. Every row in this cell is above zero. A closed interval test would purchase it. At $\theta=\pi/4$ the hidden value $-1$ gives equality and must be rejected, while $+1$ gives a positive score. They have the same angle code. Even knowing the exact length does not settle that row.

The score computation requires the visible block, one query, the record, and a constant number of scalar extremum checks per row after building a boundary table. The record takes $\lceil\log_2 m\rceil$ bits per row under a fixed-width representation. It must describe the same checkpoint, per-example loss, normalization and projection. Collecting it from scratch by a full backward pass over all candidates consumes the initial saving. A naturally compatible service already scores these candidates once and expects further validation queries on the same frozen checkpoint. If model parameters change, recompute the record or establish new bounds. The theorem supplies no runtime or generalization claim.
