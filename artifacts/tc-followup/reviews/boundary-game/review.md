# Coverage when a zero centered direction counts as a miss

**Internal AI review.** The pinned argument gives the sharp coverage at risk \(1/20\). With 64 rows, the best guaranteed probability of assurance on a defined perfect panel is \(1/20\) through cap 62, \(83/1280\) at cap 63 and one at cap 64. This review also supports the pinned all-risk common-norm result. The baseline revision is `8e0069e1566e73d77940a5c363b619a09b0ceaa7`. The reviewed bundle's SHA-256 manifest digest is `c0bdef9c735c38180116f18d56f4759e71cd4d844cd43236504f57373ef0e6e9`. [Reviewed argument](../undefined/review.md) · [Pinned inputs](inputs.sha256)

**Additional proof, pending independent review.** For unrestricted positive known norms, the optimal coverage at cap 63 is

$$
 P_{63}(\alpha)=\alpha+
 \min\left\{\frac{47\alpha}{96},\frac{1-\alpha}{64}\right\}
 \qquad(0\le\alpha\le1).
$$

The branches meet at \(3/97\). At risk \(1/100\) this gives \(143/9600\). The upper bound holds even with strictly ranked head and full scores and only two distinct public norm values. The oracle permits a 64-dimensional hidden residual, in addition to the displayed coordinates. The [T criterion](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md) concerns deterministic classification at an individual cutoff. This review remains an internal result on a randomized aggregate-direction decision.

## Audit of the pinned claims

Write \(I=S\) for the 16 head-selected rows and \(O\) for the other 48. With \(N=64\) and \(k=16\), set \(w_i=\mathbf1_{i\in I}-k/N\), \(y_i=w_i g_i\) and \(d=D_S=\sum_i y_i\). The full top set is \(F\). The oracle gives the query \(m\), all projected heads, full norms and logits. One probe reveals one fixed full row. The risk bound applies to each panel with undefined centered cosine or \(\cos(D_S,D_F)<4/5\). Coverage is the infimum over \(S=F\) and \(d\ne0\). Panels are fixed before the random seed. The ranking cosines have nonzero denominators, and decision probabilities are measurable. [Direction oracle](../../../tc-overnight/t/theory/direction-cap.md) · [Training endpoint](../../../tc-overnight/plans/training.md)

* **Zero and strict scores.** A perfect set may have \(D_S=D_F=0\). In the two paired constructions the group means agree before a one-row reflection. The reflection preserves the public data and ranking, and changes \(D_S\) by \(w_i\) times a nonzero vector. On the zero panel, every seed leaving row \(i\) unread has the same decision as on alternative \(i\). Unit coverage on all 64 alternatives therefore forces unit assurance on the zero panel below cap 64, by a finite union of null sets. The unequal-norm version has strict scores. With a common norm and nonconstant scores, the top score mean strictly exceeds the pool mean, so \(m^\top D_F>0\). On that restricted domain the defined-direction 62-probe threshold applies at \(1/20\). The same positivity on perfect sets holds when mean candidate norms agree across strata, by weighting the two ordered score lists with their positive norms. Requiring unit coverage on undefined perfect panels as well would contradict every risk bound below one.
* **One omitted row.** With \(j\) omitted, a norm certificate is \(c_j=\|d-y_j\|^2-\|y_j\|^2\ne0\). The first term uses probed rows and the second is public. Summing \(c_j=\|d\|^2-2d^\top y_j\) gives \((N-2)\|d\|^2\). Thus every defined perfect panel has a certificate for at least one omission. Every zero panel has none. A nonperfect ranking has a winning outsider and displaced insider, so at most their two omissions can hide all observed inversions. This proves the stated uniform-omission lower rule, with fixed ID priority included in the score key.
* **Singular reference population.** The reference Gram has diagonal one, kernel spanned by \(\mathbf1\) and a uniform positive spectral gap on \(\mathbf1^\perp\). The smooth compactly supported fluctuation \(X\) has zero diagonal and zero row sums. For the marked perturbation \(H_e\), the row sums are \(1/2\) off \(e\) and \((3-N)/2\) at \(e\), with total one. The unit-\(\mathbf1\) diagonal block of the perturbed Gram is \(\varepsilon/N\). Its Schur correction is \(O(\varepsilon^2)\) uniformly, giving an actual positive definite Gram. When \(j\) alone is absent, extending the observed perturbation to zero row sums and zero diagonal is possible exactly when the total visible sum is zero. That sum is \(1-2(H_e\mathbf1)_j\), so omission of \(e\) is the sole exception. With two missing rows split each visible deficit equally between them and use their mutual edge to cancel their identical deficits. This also handles every smaller restriction by enlarging it first.
* **Coordinates and adaptivity.** Translating \(X\)'s density by \(\varepsilon L\) in its own linear space changes the law by \(o(1)\) in total variation. Restriction and the common Haar orientation contract this distance. For a fixed observed Gram, all its vector realizations lie on one orthogonal-group orbit, including singular realizations. Thus the argument covers full coordinate replies. Pad early stops with unused labels after recording their decisions. The event of ending at a prescribed set and assuring depends only on that set's rows and the seed. The finite sum over sets gives the cap-62 upper bound without a finite reply alphabet. At cap 63 the event \(A_j\) of omitting \(j\) and assuring uses the 63-row marginal. The choice of which final row to read already uses only 62 replies, so the omission probability itself transfers even for the exceptional \(e\). Averaging over \(e\) gives \(P_{63}\le\alpha+(1-\alpha)/64\). An independent assurance coin attains \(\alpha\) through cap 62. Full probing attains one.
* **Small risk under common norms.** On omission \(e\), a small change to that one row can move its full score across the tied set while preserving its norm and head. The unscaled \(d\) has length \(3\sqrt{\varepsilon}/4\) and \(d^\top g_i=O(\varepsilon)\). The changed \(d\) has the same leading order, while the exchanged vectors have a fixed separation. The edited panel's cosine is \(O(\sqrt{\varepsilon})\). Thus the exceptional assurance event alone costs at most \(\alpha\). For attainment below \(2/N\), the constant-score branch can spend \(\min(1,N\alpha)\) on a certificate at the default top set. If a nonperfect panel with this top set by head has a constant observed sample, its one outlier must lose to or beat every member of the opposite stratum. With at least two members on each side, only its own omission can hide all these inversions. Every perfect panel with nonconstant scores keeps at least \(N-1\) nonconstant views. These facts verify the combined risk accounting and the pinned value \((63/64)\alpha+\min(\alpha,1/64)\). The balanced-mean-norm extension uses the same argument. The unit-norm hard population is in both domains.
* **Classifier and scope.** Prepend zero to the head and set the readout \(u=e_1\), body parameter \(\theta=0\) and input table \(M_i=2e_1z_i^\top\) for hidden row \(z_i\). The logit \(u^\top(2h'_i+M_i\theta)\) is zero. The label-zero loss derivative \(1/2\) gives the specified readout and body gradients, with zero table gradients. The same construction realizes the query. Exact side access to a table entry would be an additional observation. The results price probe counts, and the finite-star interpolation alone gives a weaker converse. Neither the finite replay nor these populations estimate the frequency of zero in training. [Classifier realization](../../../tc-overnight/t/theory/direction-cap.md#realization-by-a-model) · [Paired examples](../undefined/review.md#two-explicit-panels)

## Additional proof of the small-risk value

### A rule attaining both branches

Let \(n=48\), retaining \(k=16\) and \(N=k+n\). Use the following joint probabilities for omitting a particular ID and assuring on a clean observed ranking. Put

$$
 t=\min\left\{\frac{\alpha(1-1/n)}2,\frac{1-\alpha}{N}\right\},
 \qquad a_i=\begin{cases}0&i\in I,\\ \alpha/n&i\in O,\end{cases}
 \qquad b_i=a_i+t .
$$

Choose the omitted row with probabilities \(q_i=b_i+(1-\sum_j b_j)/N\). If the sample is clean, assure with probability \(b_i/q_i\) on a norm certificate and \(a_i/q_i\) otherwise. Omit zero-probability labels from the sampling distribution. Always abstain on an observed inversion.

On a perfect zero panel the total release probability is \(\sum_i a_i=\alpha\). On a defined perfect panel at least one certificate adds \(t\) to that total. On any nonperfect panel fix one inversion \((i,j)\) with \(i\in I,\ j\in O\). All clean omissions are in this pair and \(b_i+b_j=\alpha/n+2t\le\alpha\). Since \(\sum_i b_i=\alpha+Nt\le1\), every sampling and release probability is feasible. This proves \(P_{63}\ge\alpha+t\).

### Two perfect score tables can share the two clean views of a bad panel

For a small \(\delta>0\), take public norms \(r_i=1\) on \(I\) and \(r_j=1/(1-\delta)\) on \(O\). Write \(s_\ell=m^\top g_\ell/r_\ell\), suppressing the common query norm. Let \(x_i=s_i\) on \(I\), \(y_j=s_j\) on \(O\), and \(c=(n/k)(1-\delta)\). Choose \(s\) uniformly in the intrinsic Lebesgue measure of

$$
 \mathcal D_\delta=
 \left\{c\sum_I x_i=\sum_O y_j,\quad x_i>y_j\text{ for all }i,j,\quad
         0<\bar x<1/8\right\}.
$$

Within-stratum ties have measure zero. The set has positive relative volume, since two constant strata of means \(\bar x\) and \((1-\delta)\bar x\) allow an open neighborhood in the hyperplane. It is bounded. The sum of the \(kn\) positive cross gaps is \(kn\delta\bar x\), which bounds the entire score range. Every score is within \(kn\delta\bar x\) of \(\bar x\). The defining equation sets the centered query projection to zero.

Select an insider \(i\) uniformly and let \(j\) be the highest outsider. Write \(x=x_i,\ y=y_j\). Change only these two scores to

$$
 x'_i=y,\qquad y'_j=(1+c)y-cx.
$$

The new table \(s'\) is perfect, \(i\) is its lowest insider, and \(c x'_i-y'_j=cx-y\). Its insider mean decreases, and stays positive since the two group means differ by \(\delta\bar x'>0\) on an ordered table. On the unrestricted positive-mean cone the inverse takes any marked outsider \(j\), chooses the lowest insider \(i\), and sets \(y_j=x'_i,\ x_i=x'_i+(x'_i-y'_j)/c\). Thus the switch is one-to-one almost everywhere on the bounded slice with its marked label.

The two-coordinate Jacobian is \(c\). The conserved linear functional is fixed on the one-dimensional quotient, so the Jacobian on the hyperplane is also \(c\). The output \((s',j)\) has density \(n/(kc)=1/(1-\delta)\) relative to uniform tables with an independently uniform marked outsider on its image, and zero elsewhere. Its total variation distance from that product law is exactly \(\delta\). This calculation allows procedures that infer the missing score from the other scores on the perfect populations.

Joining the original table with \(i\) omitted to the new table with \(j\) omitted puts both marked scores at \(y\). An outsider-first priority for the pair would produce a single exchange. To have strictly ranked panels under any fixed priority, instead set \(x'_i=y-\tau\) and \(y'_j=(1+c)y-cx-c\tau\), with \(\tau>0\). The joined table now has \(x'_i<y_j\). At fixed \(\delta\), the probability that the second-highest outsider reaches \(y-\tau\) goes to zero as \(\tau\downarrow0\). On the remaining tables both perfect populations and the joined bad ranking have strictly ordered scores almost surely. The translated output law converges in total variation to the switch law, by translation continuity of the finitely many integrable densities for the possible label pairs. Exceptional events can be discarded at their probability cost.

For a small score example take two insiders at \(5,6\) and four outsiders at \(4,3,2.5,1.5\), with \(c=1\). Both sums equal 11. Choose the insider at 6 and the outsider at 4. The strict switch with \(\tau=1/4\) places these two at \(3.75,1.75\) and both sums become \(8.75\). Joining the original outsider at 4 to the new insider at \(3.75\) produces exactly one cross inversion. Uniform scaling puts the numbers in any desired small score interval about zero. The full-size construction below enforces the row norms and makes this exchange fail the cosine target.

### Realization by gradients with known norms

Take \(m=(1,0,1,0_N)\), project onto the first two coordinates and use \(h=1/100\). Give successive pairs within each stratum the two heads \(h_\ell=(h,h(1\pm u))\), with \(u=\ell_{\rm pair}/100\) on \(I\) and \(u=4+\ell_{\rm pair}/100\) on \(O\), counting pairs from one within each stratum. The head ranking is strict, its top set is \(I\), and both head means equal \((h,h)\). Set the third coordinate to \(z_\ell=r_\ell s_\ell-h\). Thus the display \((h_\ell,z_\ell)\) has zero weighted sum on every perfect table in the slice.

Let \(v_\ell=w_\ell\) times the hidden residual of row \(\ell\). Its prescribed squared length is

$$
 d_\ell=w_\ell^2\big(r_\ell^2-\|h_\ell\|^2-z_\ell^2\big).
$$

For sufficiently small \(\delta\), uniformly on the slice \(1/32<d_\ell<1\), by the score range and the displayed heads. Write \(P=\mathrm{Id}-\mathbf1\mathbf1^\top/N\) and put

$$
 a_\ell=\frac{d_\ell-\sum_t d_t/[N(N-1)]}{1-2/N},
 \qquad B(s)=P\,\operatorname{diag}(a_\ell)\,P .
$$

Direct expansion gives \(\operatorname{diag}(B)=d\) and \(B\mathbf1=0\). Since \(1/32>1/63\), \(a_\ell\) has a uniform positive lower bound. Hence \(B(s)\) has a uniform gap on \(\mathbf1^\perp\). The map from \(d\) to \(B\) is linear. Altering only the two switched scores changes \(B\) by \(O(\delta+\tau)\), uniformly for \(N=64\).

As in the pinned proof, add an independent \(X\) with a continuous density on a fixed small compact ball in the space of symmetric zero-diagonal, zero-row-sum matrices. Choose the radius below half the uniform gap. Use a uniform orthogonal orientation for the vectors of each Gram. The reference population \(P_0(s)\) from \(G=B(s)+X\) is a perfect zero population. For every \(e\), the marked good population \(P_e(s)\) uses \(G+\varepsilon H_e\), with off-diagonals \(1/(N-1)\) on regular pairs and \((3-N)/(2(N-1))\) incident to \(e\), and diagonal zero in \(H_e\). Its centered vector has squared norm \(\varepsilon\) and the tables are perfect. The same Schur argument proves existence uniformly. The translation comparison on any 63-row omission other than \(e\) is \(o(1)\) as \(\varepsilon\downarrow0\), uniformly in \(s\), because the translation of \(X\) is independent of \(B(s)\). The classifier in the pinned audit realizes these gradients too.

### Joining the two exceptional omissions

Fix a valid switch \(s,i\mapsto s',j\). Put \(K=[N]\setminus\{i,j\}\) and \(C=B(s')-B(s)\). Its \(K\) block has zero diagonal because these rows' scores are identical. Extend \(-C[K,K]\) to a symmetric zero-diagonal, zero-row-sum \(L\) by the two-missing-row construction from the audit. This fixed linear extension has \(\|L\|=O(\delta+\tau)\). Now \(B(s')+X+L\) and \(B(s)+X\) agree on \(K\).

Let \(H_*\) have zero diagonal and all off-diagonals \(1/(N-1)\). Start the joined Gram at \(G_* = B(s)+X+\varepsilon H_*\). Keep its entire block omitting \(i\). On the block omitting \(j\), add \(C+L\), which vanishes on their overlap \(K\). Keep the original crossing entry \((i,j)\). With the joined displayed rows this gives the following observation laws.

* On omission \(i\), the sub-Gram equals that of \(P_i(s)\), since its remaining edges are regular.
* On omission \(j\), the sub-Gram equals that of \(P_j(s')\) with \(X\) translated by \(L\). The total variation discrepancy is \(o(1)\) as \(\delta+\tau\to0\), uniformly by translation continuity. Both sub-Gram comparisons hold after Haar orientation. The unchanged diagonal in the other rows, and the changed diagonal at \(i\), give exactly the public norms on the joined panel.

The eigenvalue of \(G_*\) along \(\mathbf1\) is \(\varepsilon\), while the orthogonal block retains a uniform gap. Take \(\delta=\varepsilon^3\) and \(0<\tau\le\delta\). The joined correction has norm \(O(\delta+\tau)=o(\varepsilon)\), so every joined Gram is positive definite for small \(\varepsilon\). Its row sums are \(\varepsilon+O(\delta+\tau)\) and its total sum is \(N\varepsilon+O(\delta+\tau)\). The joined displayed centered sum is \(O(\delta+\tau)\). Hence \(\|D_S\|=\Theta(\sqrt{\varepsilon})\) and \(D_S^\top g_\ell=O(\varepsilon)\), since the hidden contribution is the corresponding row sum divided by \(w_\ell\).

There is one exchange, so \(D_F=D_S+g_j-g_i\). The squared hidden separation of its two rows, at the reference, is bounded below by the spectral gap times \(\|P(e_j/w_j-e_i/w_i)\|^2>0\). This lower bound persists under the perturbations. Therefore \(\|D_F\|\) is bounded away from zero, \(D_S^\top D_F=O(\varepsilon)\) and the absolute cosine is \(O(\sqrt{\varepsilon})<4/5\). The joined population consists of bad panels uniformly over the support. For the strictly ranked version, first let \(\tau\downarrow0\) at each fixed \(\varepsilon,\delta\), then \(\varepsilon\downarrow0\).

### Risk accounting

After padding to 63 probes let \(A_\ell\) mean omit \(\ell\) and assure. Write \(R(s)=P_0(s)(\mathrm{assure})\), \(u_\ell(s)=P_0(s)(A_\ell)\) and \(v_\ell(s)=P_\ell(s)(A_\ell)\). Then \(\sum_\ell u_\ell(s)=R(s)\le\alpha\). If \(p\) is the policy's guaranteed coverage, each perfect marked population gives

$$
 p\le R(s)-u_\ell(s)+v_\ell(s)+o(1)
$$

by the 63-row comparisons for all other omissions. On the joined bad population \(A_i\) and \(A_j\) are disjoint, so \(v_i(s)+v_j(s')\le\alpha+o(1)\). Average the coverage inequality for first \((s,i)\) and then \((s',j)\). The first law is uniform over the slice and insider labels. The second is within \(\delta+o_\tau(1)\) of the same slice with a uniform outsider label. All terms are bounded probabilities. With expectations below over the original slice, this gives

$$
 2p\le 2\,\mathbb E R+\alpha
 -\mathbb E\left[\frac1k\sum_I u_i+\frac1n\sum_O u_j\right]+o(1)
 \le (2-1/n)\mathbb E R+\alpha+o(1).
$$

Here \(n\ge k\), and the error vanishes in the stated limits. Using \(\mathbb E R\le\alpha\) gives \(p\le\alpha+\alpha(1-1/n)/2\). Together with the earlier \(p\le\alpha+(1-\alpha)/N\) and the explicit omission rule, this gives the announced formula.

## Reproduction and remaining boundary

From the repository root run the following commands.

```sh
set -e
set -o pipefail
bundle=artifacts/tc-followup/reviews/boundary-game
shasum -a 256 -c "$bundle/inputs.sha256"
python3.11 -B "$bundle/check.py" | cmp - "$bundle/check.txt"
(cd "$bundle" && shasum -a 256 -c SHA256SUMS)
```

The [checker](check.py) verifies the pinned upstream manifest and its inputs and repeats the upstream checker with exact stdout comparison. It independently enumerates 4,320 rank/risk cases, checks forward and reverse score switches, and constructs a 64-row strict-score splice with exact rational Gram entries. It verifies both observed sub-Grams, positive definiteness, the prescribed public norms and an absolute cosine below \(1/10\). The density, adaptive-measurability and worst-case limiting claims use the proofs above. [Transcript](check.txt)

The new upper bound uses near-equal norms with strictly different stratum means. Exact equality of these means restores the earlier common-norm curve with ties. The construction uses two norm values and permits exact real replies. Requiring a prescribed list of all distinct norms, a particular finite score alphabet or a lower hidden dimension would change its hypotheses. A separate reviewer should check the score-switch measure and the joined Gram before this new result is used as a premise. The minimum residual dimension needed for the same frontier remains open.
