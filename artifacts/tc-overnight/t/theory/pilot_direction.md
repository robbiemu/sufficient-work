# A pre-selection bound for centered full-gradient updates

Consider the question in [LESSER §6](https://arxiv.org/html/2610.03702v1#S6) at one checkpoint. We compare the means of full gradients after two selections, centered by the exact full-pool mean. This equals a full-set version of the population comparison in [Appendix F.2](https://arxiv.org/html/2610.03702v1#A6.SS2) with equal example weights. It does not predict later training, optimizer steps, or finite-minibatch second moments.

## Observations and cost

Fix N rows, 0 < k < N and a candidate gradient gᵢ = (hᵢ,bᵢ) in an orthogonal direct sum. We observe all hᵢ, with Hᵢ = ‖hᵢ‖ > 0, and the nonzero full validation direction m = (mₕ,mᵦ). The full order uses the key

    ((aᵢ + vᵢ·bᵢ) / √(Hᵢ² + ‖bᵢ‖²), −i),

where aᵢ = mₕ·hᵢ, vᵢ is mᵦ projected onto the known support subspace Bᵢ of bᵢ, and βᵢ = ‖vᵢ‖. Omitting the common factor 1/‖m‖ preserves the order. The simplest support is the entire body. Affine layers with known inputs admit tighter subspaces as in [the T1c draft](https://github.com/robbiemu/sufficient-work/blob/40977a929f31b931c4372f2c9e1d462c6d3c5b1b/drafts/certifying-gradient-selection.tex), §3. The uncertainty model allows every unread body to vary independently within its support. Real networks may restrict the completions. S is a tentative k-set produced by any head procedure. F is the unknown first k under the full key.

**Shared parameters.** The hᵢ must be true orthogonal projections of full gradients onto the same coordinates. With a weight shared by embedding lookup and readout, the readout contribution alone generally fails this hypothesis for the entire matrix. When the only other use is standard embedding lookup, a valid common projection keeps rows never looked up by any candidate in the panel. Input-path derivatives vanish there. The other rows stay in the unread body. The heuristic determining S may use the entire readout contribution independently of this projection. The separate rank test needs only two fixed orders.

Obtain full gradients on a pilot set P containing S and any extras. Include any rows with Bᵢ = {0} as known, since hᵢ already determines them. The procedure pays for obtaining m and the head scores, probing P, computing the projections and testing the inequalities below. It has no oracle for the pool's body mean. With |P| = k it may save N−k full candidate evaluations on success if all probes require full rows. On failure it abstains and completes the full order, paying for every remaining row. A count of avoided gradients does not imply a speedup over direct scoring. In particular, only the direct scorer's own contractions and storage costs belong on its baseline. If P includes rows known at no extra gradient cost, count only actual evaluations in either path.

## The cutoff restricts the body of a winning outsider

Require the kth pilot score t to be strictly positive. Abstain otherwise, including if the pilot already contains all rows. The claim about attainable alternatives below uses this positivity and the nonzero supports of every unread row. A winner among unread rows must reach at least t. For a positive candidate threshold T ≥ t, define Δ = T² − βᵢ². Drop row subscripts in the following formulas.

* If β > T, a body b = L v/β reaches scores strictly above T as L grows. If β = T and a > 0, the same is true because T(√(H²+L²)−L) tends to zero. Such a threshold imposes no finite upper bound on the winner's body norm.
* If β ≤ T and a ≤ 0, no finite body reaches T, since H > 0.
* If β < T and a > 0, all bodies attaining score at least T form the ellipsoid

      (b−w)ᵀ(T²I−vvᵀ)(b−w) ≤ T²(a²−ΔH²)/Δ,   w = av/Δ.

  A negative right-hand side excludes the row. Otherwise the ellipsoid is inside the ball of center w and radius R = T√(a²−ΔH²)/Δ. To see this, square the threshold and complete the square. A negative numerator cannot pass the squared test because a > 0 and β < T. The least eigenvalue is Δ. The radius is the true longest semiaxis, also when v=0.

For weak score bounds one can allow ties in favor of an outsider. For the exact key, an equality alone counts only if the outsider has the better ID. Equivalently the supremum score is √(β² + (max(a,0)/H)²), attained at b = H²v/a when a > 0. For a ≤ 0 a positive supremum is unattained. This last envelope also follows from the existing T1c draft.

**Necessity for a positive centered assurance.** If any unread row i has βᵢ > t, or βᵢ = t and aᵢ > 0, the infimum centered cosine is −1. Hold every other unread row fixed with score strictly below t. Such a choice exists independently in each nonzero support by taking a sufficiently long vector with mᵦ·b ≤ 0. For sufficiently large L the exceptional row outranks the kth pilot. Thus F consists of that row and the highest k−1 pilots, whereas S excludes it because S ⊆ P. In the sums centered by k times the population mean the exceptional row enters with coefficient −k/N for S and 1−k/N for F. Its body dominates both and their directions approach opposite unit vectors. This proof does not require controlling any other row as L grows. Keeping H > 0, t > 0 and including zero-support rows among known pilots removes the problematic equality and compulsory-winner cases.

## The gate

Write μ = (1/N)∑gᵢ. Take x = ∑ᵢ∈S gᵢ − kμ and y = ∑ᵢ∈F gᵢ − kμ. Common division by k has no effect on cosine. The visible contrast p = xₕ is known. Abstain if p=0. For a target 0 < c < 1 and a positive scalar z with c(z+1/z) < 2, define

    M(p,q,D,z) = 2p·q − c(z‖p‖² + ‖q‖²/z)
                 − (1−c²) D² / (2−c(z+1/z)).

The default z=1 gives the simple sufficient check

    ‖p+q‖² ≥ [(1+c)/(1−c)] (‖p−q‖² + D²).

Here q = yₕ and D bounds ‖xᵦ−yᵦ‖. The following test does not need F.

1. Sort P by full key. For r = 0 through min(k,N−|P|), let J be its first k−r rows and (dₕ,dᵦ) = ∑ᵢ∈S gᵢ − ∑ᵢ∈J gᵢ. If exactly r unread rows win, the remaining winners have to be J.
2. For r=0 require M(p,p−dₕ,‖dᵦ‖,z) ≥ 0.
3. For r>0 use the score of pilot rank k−r+1 as T. Find the unread rows capable of beating that pilot. With fewer than r, skip this case. If an unbounded entrant is possible at t, abstain by the necessity result. Every remaining potential entrant i at T has a ball wᵢ,Rᵢ as above. Form

       qᵢ = p − dₕ + r hᵢ,
       Dᵢ = ‖dᵦ − r wᵢ‖ + r Rᵢ.

   For each possible entrant i choose any admissible zᵢ. For example, maximize the margin for that row over a finite list of admissible scales. Require the sum of the r smallest values M(p,qᵢ,Dᵢ,zᵢ) to be nonnegative. Different entrants may use different scales even when r>1.
4. Assure centered cosine at least c if all required tests pass. Otherwise abstain. Dropping the common center in the definition of p gives a separate valid test for uncentered means. Recompute the test for that target.

These computations can be done with one pilot sort, O(kN) ball evaluations, O(kNL) margin evaluations for L scales, and selection of the r smallest values per case. Each vector operation, including a projected validation direction, has its own dimension-dependent cost. There is no acquisition of unseen full gradients. Exact inequalities require exact arithmetic or genuine outward numerical bounds.

**Proof.** For any full updates with visible parts p,q, write their bodies as u+d/2 and u−d/2. Put D = ‖d‖. Completing the square in u gives

    minᵤ [2x·y − c(z‖x‖² + ‖y‖²/z)] = M(p,q,D,z).

The quadratic coefficient is 2−c(z+1/z) > 0. A nonnegative right side implies 2x·y ≥ 2c‖x‖‖y‖ by the arithmetic-geometric mean inequality. Since p ≠ 0, the stronger quadratic inequality also rules out y=0. Replacing D by an upper bound only decreases M.

When r>0 and E is the set of actual unread winners, q is the average of qᵢ for i in E, and d the average of dᵦ−r bᵢ. For fixed p,c the function M(p,q,‖d‖,z) is jointly concave in q,d,z. Indeed, g(z)=2−c(z+1/z) is positive and concave on the admissible interval. For a mean over E, weighted Cauchy–Schwarz gives

    ‖mean(qᵢ)‖² / mean(zᵢ) ≤ mean(‖qᵢ‖²/zᵢ),
    ‖mean(dᵢ)‖² / g(mean(zᵢ)) ≤ ‖mean(dᵢ)‖² / mean(g(zᵢ))
                               ≤ mean(‖dᵢ‖²/g(zᵢ)),

where dᵢ = dᵦ−r bᵢ. All other terms are affine in the averaged variables. Thus taking z = mean(zᵢ) over the actual E gives a margin at least the average of the individual margins, each bounded below by the one using Dᵢ. The algorithm need not know E or this particular mean. Taking the r smallest such margins bounds every E. This is a sufficient simultaneous test. The Jensen step and the enclosing balls can lose information.

**Ranking consequence.** The same prefix check gives an exact possible-miss calculation in the independent-support model even when the update gate abstains. Retain r=0 and each r>0 with at least r rows capable of beating that next pilot by key. The largest possible number of misses is the largest k−|S∩J| among retained cases. Indeed, choose any r capable rows above the next pilot, and all other unread rows below t as in the necessity proof. This realizes precisely the chosen rows and J. This claim needs the exact tie rule.

## Sharpness of the scalar center test

For fixed nonzero p,q and a fixed body difference d, assume the common body center u can vary freely in a nonzero Euclidean space. Then the cosine is at least c for every u if and only if the supremum of M over admissible z is nonnegative.

For D > 0 the function tends to −∞ at both endpoints and has an interior maximizer. At any such maximizer z, choose the minimizing u = c(z−1/z)d/[2(2−c(z+1/z))]. Differentiating the minimized expression gives −c(‖x‖²−‖y‖²/z²), since the u derivative vanishes there. Hence z = ‖y‖/‖x‖. This gives equality in the arithmetic-geometric mean step, so a negative maximum violates the target.

For D = 0 take the closed interval whose endpoints solve c(z+1/z)=2 and extend M continuously there. Its maximizer is ‖q‖/‖p‖ clipped to that interval. For an interior maximizer take u=0. For an endpoint choose ‖u‖² ≥ 0 so that √[(‖q‖²+‖u‖²)/(‖p‖²+‖u‖²)] equals the endpoint, possible by continuity toward one. The quadratic coefficient at the endpoint vanishes and equality again holds. Sufficiency for a zero supremum follows by continuity for each fixed u. The default z=1 can be conservative. For p=2, q=1, D=1/10, c=9/10 it fails, while z=3/4 gives M=53/625.

Free common centers are an observation model. They are attainable, for example, when at least two unread nonwinners have unrestricted bodies of dimension at least two and may stay below a positive threshold. Assign the required sum to these two bodies by adding opposite large vectors perpendicular to mᵦ to their equal halves. Both scores tend to zero. The scalar sharpness does not imply global sharpness of the simultaneous test.

## A direction that survives different selections

Use k=1, m=(1,0,1/20), and the first two coordinates as the visible part. Let

    A = (1,0,−1/4),   B = (1,3/20,b),   C = (−1,0,c₁),   D = (−1,0,c₂).

The head picks A, the only full probe. The squared pilot threshold is 6241/6800. C and D cannot enter, even with arbitrarily large bodies. B may enter, and does when b=0. Its ball has center 85/1556 and squared radius 68020659/968454400, so every winning body has |b| < 1/3. Thus for the only possible exchange p=(1,−3/80), q=(1,9/80) and the body difference is at most 1/4+1/3. With c=4/5 and z=1 the right-hand side of the simple check is at most 653/200 and the left side is 6409/1600. The gate certifies centered cosine at least 4/5 even when recall is zero. No bound on the complete pool mean was used.

## Why the scale can matter for two entrants

Let k=2, m=(1,0) and the visible coordinates in ID order be 1, 1, 1/2, 2, −9/2. Their sum is zero. The first two rows are the head choice by cosine and ID. Their probed bodies are both −1/100, giving p=2. Take c=9/10. For two unread winners, the only eligible rows have qᵢ=1 and 4. Since mᵦ=0, a winning body has magnitude at most Hᵢ/100. Thus Dᵢ=3/100 and 6/100 suffice. With any single common z the average of the two individual margins is at most

    10 − (9/10)(4z + 17/(2z)) ≤ 10 − (9/5)√34 < 0.

With respective scales 3/4 and 4/3 both individual margins are positive. For one unread winner the default scale 1 already works, as it does for no unread winners. The gate therefore assures alignment using the three scales. With both entrant bodies zero and any fifth body the two selections are disjoint. The common-scale failure applies to the rowwise sufficient bound, so it says nothing about the true minimum alignment failing.

## A limit for randomized row probes

The next construction requires no support restriction beyond an unread body coordinate. Each input ID i has fixed feature aᵢ = rᵢe₂+e₃ with distinct −1/2 < rᵢ < 1/2. The shared binary classifier on that ID has logit u·(aᵢ+bUᵢ), with trainable readout u=e₁, trainable scalar b=0, and trainable per-ID vectors Uᵢ. All labels are zero. A separate validation ID has aᵥ=e₂ and Uᵥ=e₁. With logistic cross-entropy, twice each gradient consists of (aᵢ,Uᵢ·u,0) in the blocks for u,b, and all U. Every logit is zero. Use an observation model revealing head features, logits, validation gradients and queried full rows. Reading the hidden parameters directly would provide extra information outside this model.

The base panel takes every candidate Uᵢ=0. The head and full cosine orders are both decreasing in rᵢ. The exact centered and raw cosines are one for every 0<k<N. For any j, modify only Uⱼ, to −Le₁ if j∈S or +Le₁ otherwise, where L=2N². The modified row drops out of F or enters F respectively. Indeed, omitting the common validation norm, its absolute full score is at least (L−1/2)/√(L²+5/4)>1/2, with the chosen sign, whereas all unchanged scores have magnitude below 1/2. Thus the two sets miss just one row.

The visible centered sums have norms at most k, since the e₃ terms cancel and all rᵢ lie in a unit interval. Their body dot is −(k/N)(1−k/N)L², whose magnitude exceeds k². The centered cosine is negative and tends to −1 as L increases. For raw sums, the uncontaminated side lies entirely in the visible space and the contaminated side has visible norm at most k√(5/4) but total norm at least L. The absolute raw cosine is below 4/5 and tends to zero. All other gradients and head observables are unchanged.

Consider any randomized, possibly adaptive probe procedure with probability at most α of a wrong direction assurance on every fixed panel. Let A be assurance on the perfect base panel, and J its queried IDs before the decision. Couple each one-row alternative to the base using identical random bits. Whenever A occurs and j∉J, both decision transcripts agree and the alternative gets a wrong assurance. Consequently

    E[1_A (N−|J|)] = ∑ⱼ P(A and j∉J) ≤ Nα.

With at most m<N probes, coverage on the perfect base is at most min(1,Nα/(N−m)). With full fallback, expected candidate probes saved are at most Nα even under adaptive stopping. At half budget and 5% per-panel risk, coverage is at most 10% on this particular perfect panel. The bound is attained on this restricted family by sampling m uniformly, abstaining on any observed modification, and otherwise assuring with probability min(1,Nα/(N−m)). This separates a worst-case guarantee over row oracles from a population audit that permits some bad tasks. The argument does not bound schemes using other observables or trusted structural restrictions.

## Replay and limits

Run `python3 -B pilot_direction.py` with assertions enabled. Compare stdout with `pilot_direction.txt`. The standard-library script uses exact rational comparisons and an upward integer square root. It tests one- and two-swap gates, the independent scales, nonpositive full-pool cutoffs, the support boundaries, and all 330 one-row alternatives for N=2 through 10 and every k. A finite grid is a check on the argument. The theory is conditional on its stated observations and exact key arithmetic. It supplies no claim of natural frequency on real checkpoints. A useful follow-up is to measure whether projected βᵢ values lie below the pilot cutoff often enough to repay their acquisition and the failed screens.
