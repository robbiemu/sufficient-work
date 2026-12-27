# How much separation can all the answer strings have?

**Supported.** At [the pinned revisions](inputs.sha256), [the margin proof](../../information/margin.md) gives the sharp unrestricted threshold and a single public instance realizing all $2^{1953}$ answer strings with gap $1/320$. The supremum permits changing the public data as the target gap increases. A [separate extension](endpoint.md) bounds the loss when those data stay fixed.

## The balanced split

For unit vectors let $d=\rho-\delta$, $h=\rho+\delta$ and $D_p=(1+(p-1)d)/p$. In the low-within, high-across pattern on $p+q=r$ vertices, the group means have squared lengths at most $D_p,D_q$ and dot at least $h$. Thus $D_pD_q\ge h^2$. After multiplying by $pq$, the difference depends on the split only through $-4\rho\delta pq$. The balanced split is strongest. Its quadratic has negative leading coefficient, positive constant and negative value at $1-\rho$, so there is a unique positive root.

Below or at that root, $1+(r-1)d>0$, including when $d<0$. Therefore $D_p\ge D_r>0$. For any real test vector, minimizing the quadratic form over the threshold entries $d,h$ puts the high edges between opposite signs. With absolute masses $s,t$ in the two parts the form is at least $D_ps^2+D_qt^2-2hst$ by Cauchy–Schwarz within each part. The determinant test applies, and one sign alone gives the bound $D_rs^2$. This proves positive semidefiniteness for all patterns and strict definiteness below the root. At zero margin a positive interior gap also gives strict low answers under the binary convention.

For $r=3$ take $(1,0),(3/5,4/5),(3/5,-4/5)$. The last two average to $(3/5,0)$. Their mutual dot is $-7/25$, so $\rho=4/25$ and $\delta_*=11/25$ attain equality. The [replay](check.py) checks all eight determinants. For $r=63$ it tests all split sizes at the two rational endpoints in the draft. Only $31+32$ obstructs the upper endpoint.

## Fixed observations and the cube

For any fixed interior margin the finite family of threshold matrices has a positive minimum eigenvalue. Include the central matrix $R$ too. One sufficiently small $\gamma$ gives positive definiteness after the unit-diagonal restoration in [§3](../../information/three-queries.md), since the Schur correction is quadratic in $\gamma$ and the contrast block linear. One sufficiently small $\epsilon$ then pays for the prescribed coordinates throughout the family and an open neighborhood of $\gamma R$.

For the stated $2^{-50},2^{-54}$ scales, the independent check sums the affine tail directly and compares winners to outsiders at both ends of each interval. Only two rows tie at a changing cutoff. All 3,969 ordered pairs have strict interior witnesses. Before the fourth coordinate fills out the head, the largest squared prefix is $3/16$. The prescribed squared lengths are at most $(135297/131072)\epsilon^2$.

Solving the centered inverse by elimination gives the absolute row bound $1923/16$. In the symmetric cube the perturbation has operator norm at most $63/320$ by the row sums. Thus the contrast floor before subtraction is $\gamma/320$. With the draft's $p,y,\ell$, the prescribed Gram costs at most $p$ on the mean, $p\ell$ per cross entry and $63p\ell^2$ in contrast operator norm, by the triangle inequality. The ratio of the left to right sides of the Schur inequality lies strictly between 1.8 and 1.9.

As a direct control, make every off-diagonal cosine $255/320$, then change just the first pair to $257/320$. Both reconstructed candidate Grams have unit diagonal and give the exact requested update Grams. All 64 leading minors of $G-64pI$ are positive in each case. The prescribed Gram has trace at most $64p$, so each residual factors in 64 free coordinates. The classifier's logit derivatives at initialization are the readout feature and the hidden vector, with zero derivative on the hidden table. Logistic loss halves every gradient. This realizes the geometry when the table is outside the observation interface.

## What the separation buys

The binary witnesses use diagonal one in $U$. Allowing $U_{ii}=U_{jj}=321/320$ at $U_{ij}=257/320$ gives cosine $257/321$, closer to threshold. The cube guarantees feasibility. The larger adaptive lower bound has its own existential gap.

Indeed, on the finite threshold family alone one exact squared norm suffices. Use coefficients $Vw$ with $w_i=2^{i+126i^2}$, $0\le i<63$. Subtract the known all-low reply and divide by $4\gamma\delta$. The result is $\sum_{\rm high} w_iw_j$. The 1,953 exponents are distinct because reduction modulo 126 recovers $i+j$ and the quotient gives $i^2+j^2$. This encodes every bit in one real reply. The continuous family matters to the 2,016 bound.

On the [whole cube with the matching cosine promise](cube.md), reading the diagonals first reduces the cost to at most 64 adaptive linear replies or 94 squared norms. How many replies suffice over the entire family compatible with the public scores under that same $1/320$ promise?

This addresses [LESSER's centered direction diagnostic](../../../tc-overnight/reports/selection.md) after all scores are supplied. The example gives no trained-model prevalence, finite-precision guarantee or individual cutoff savings under [T](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md).

## Replay

Internal Codex audit with Python 3.11.15 and its standard library. The [submitted output](../../information/three_check.txt) reproduced byte for byte. Compare the [independent output](check.txt) from the repository root.

~~~sh
set -e -o pipefail
x=artifacts/tc-followup
r="$x/reviews/margin-geometry"
shasum -a 256 -c "$r/inputs.sha256"
(cd "$r" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$x/information/three_check.py" | cmp - "$x/information/three_check.txt"
python3.11 -B "$r/check.py" | cmp - "$r/check.txt"
python3.11 -B "$r/cube.py" | cmp - "$r/cube.txt"
~~~
