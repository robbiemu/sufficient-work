# Wide angular separation after scoring

**Supported under the individual gradient protocol.** This internal Codex review checks the [wide-gap theorem](../../information/wide-gap.md) at the [pinned revisions](inputs.sha256). It assumes exact real replies, private coins independent of the panel, and a supplied request with distinct selections.

## Scores, gradients and angles

The [independent check](check.py) sums the [score recurrence](../../information/three-queries.md) explicitly. Across all crossings, intervals and cutoff tie choices it finds 63 masks, each strict somewhere in $(0,65)$. Any two such arguments divided by 260 fit in one mixture. For example $(516,1,3)/520$ gives arguments $1/2,3/2$. The center leaves and the first increasing line enters.

With fixed $h_i$, the zero logit gives loss derivative $1/2$. Differentiating the doubled logit at $(e_*,0)$ therefore returns $h_i$ and $b_i$ in the two shared parameter blocks and zero in any trainable $b$ table. The query coordinates correct the readout dots to the second score list. Candidate lengths are one after filling the last coordinate. Hidden axes change neither score, and a full reply reveals exactly its own integer beyond public data.

Solving for $A$ using the uncentered indicators and a zero column sum gives maximum absolute row sum $1923/16$. Thus $V^\top A=I$. The constant filler cancels and each remaining filler error is at most $D_i$. Bounding $R^2D_i$ and $R^2 E$ at $R=1$ gives $D_i<1$ and $E/M<1/375$. Away from $a$, $24\cdot4\kappa R+E<q B$ with $q=47/2000$. The positive axial components exclude zero updates. Two updates within this transverse ratio have cosine above $(1-q^2)/(1+q^2)=3997791/4002209$. This includes $a$ at zero sum. Otherwise its axial fraction is at most $1/8$, giving incident cosine below $1/8+q=297/2000$. One aggregate measurement of $\|x_a\|^2$ would decide the verdict at $\kappa^2$.

## Finite libraries and the limit

Fix the coins, reuse repeats and pad to 63 distinct observations. Identical observed values force every successive choice and the same stopped decision. With the dependent row omitted the two path masses agree. Otherwise the bad to good mass ratio on each good path is
$$
\frac{h(j-1)+h(j+1)}{2h(j)}=c=\cos(\pi/(2L+2)).
$$
The out-of-range term vanishes. For instance at $L=2$, omitting the first row of $(2,0,0,-2)$ permits only $(1,0,0,-2)$ among failures. Its relative mass is $\sqrt3/2$. Enumeration in $\mathbb Z[\sqrt3]$ confirms $cP_G\le P_B$ on every observation of up to three of four rows. Summing disjoint approval paths and averaging coins gives $p_b\le\min(1,\alpha/c)$ since each bad panel has risk at most $\alpha$. This also gives worst two-sided error at least $c/(1+c)$. Both stated 5% ceilings check.

Independent draws proportional to $r_i$ give expected product $(S/H)^2$. The scaled approval lies in $[0,1]$ for $\alpha\le1/4$, with risk exactly $\alpha$ on each failure and coverage $\alpha/(1-H^{-2})$ on every pass. Forcing distinct IDs breaks this rule. At $L=1$ with only $z_{64}=1$ nonzero, the product then vanishes and risk rises from $1/20$ to $16129/322560$. The two bounds give excess of order $\alpha/L^2$ for caps 2 through 63. The two pairs of one-row marginals in the proof agree, forcing $p_0=p_1=\alpha$. Reading all rows decides $S$.

Letting $L$ grow forces infimum coverage at most $\alpha$ under any hard cap below 64, even for rules indexed by $L$. A coin attains it. Counting only approvals before row 64 gives the same bound. Coverage $\beta$ on every pass thus requires supremum full-read probability at least $(\beta-\alpha)_+$ on passes and worst expected cost at least 64 times that. Disjoint masses $\min(\alpha,\beta)$ for immediate approval and $(\beta-\alpha)_+$ for full testing attain both. At sure coverage and 5% risk this costs 60.8 in expectation.

## Scope and replay

The [31 and 62 limits](../../probes/same-function.md) cover 12 hits and exact membership or direction respectively. They require coverage on perfect sets and start with [unknown full rankings](../../probes/finite-keys.md). Here those rankings are supplied and declining every distinct pair would violate positive coverage on passes. Risk is over coins on each fixed failure. The [local theorem](../../information/no-early.md) keeps observations fixed and allows vanishing angular margins. Here the public scale varies and centered lengths approach zero. The construction leaves [T cutoff savings](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md), [LESSER ranking recovery](../../../../records/7176d152-6714-4b3a-91ec-f008325c9add.md) and prevalence on trained models open. What guarantee survives a fixed positive lower bound on centered lengths?

Both transcripts matched with Python 3.11.15 from the repository root.

~~~sh
set -e -o pipefail
x=artifacts/tc-followup
r="$x/reviews/wide-gap"
shasum -a 256 -c "$r/inputs.sha256"
(cd "$r" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$x/information/wide_gap.py" | cmp - "$x/information/wide-gap.txt"
python3.11 -B "$r/check.py" | cmp - "$r/check.txt"
~~~
