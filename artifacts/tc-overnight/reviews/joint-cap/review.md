# Independent review of the rectangular entry bound

**Verdict — supports the uniform asymptotic.** I checked the signed cap theorem in [rectangular-rate.md](../../shared/theory/rectangular-rate.md#sharp-price-of-bounding-every-entry), including its construction and the exclusions it uses. The [input hashes](inputs.sha256) identify the revision on base `40977a9`. The argument below includes an explicit error estimate. Write $p=2^{b-2}$ for $b\ge3$, $\delta=1/100$, $B_*=2\delta^2/p$ and $\rho=\delta-\sqrt{pB/2}$. For $A\ge20$, $A^2\ge p$ and every $0\le B<B_*$ I obtain

$$
1-\frac{107}{A^2}
\le \frac{5p A^4 F_A(B)}{\rho^2}
\le 1+\frac{1200}{A^2}.
$$

The proof uses a single allocation and fixed books across draws, with $rhq\le4p$. It allows arbitrary conditional distributions on the triples for the lower bound. For existence, joint encoders range over a product of finite simplices. Separate encoders with independent private coins use the continuous image of a product of local simplices. Shared input-independent coins allow the convex hull of the finitely many deterministic local assignments. These sets are compact. The capped books are compact too, feasibility is closed and the number of allocations is finite.

## Construction and cap

Each untransformed source matrix row has both coordinates in $[1,3]$, so multiplying by $E^{-1}$ preserves strict positivity. Every private input column is nonnegative and nonzero before multiplication by $E$. Invertibility preserves the distinctions between the low and high matrix groups, four first inputs and two second inputs. Thus the stated allocation $(p,2,2)$ works deterministically even with separate observations.

Set $\eta=\rho/(A^2-200)$. Expanding the proposed change of basis, the low shared rows divided by $A$ are
$(10+21\eta c_i,-10+59\eta c_i)/80$.
The scaled high rows are $((2u+7v)/16,(9v-2u)/16)$, both entries at most one in magnitude, with equality at $(u,v)=(1,2)$. Multiplying private words by $A$, the largest absolute fixed entries are 12 in the first book and $177/10$ across the fixed second columns. The remaining low column has entries $A^2-82,A^2-242$. This checks all entries, including the large private word.

The high products are exact. The low first offsets are $\eta c(-2/5,1/5)$ and the low second residual is $(\rho-\delta)ce^\top$. Hence $D_1=\eta^2/(5p)$ and $D_2=B$. The upper ratio is $(1-200/A^2)^{-2}\le1+1200/A^2$ since $200/A^2\le1/2$. The same expanded books at $\eta=0$ achieve $D_1=0$ at $B_*$ and remain feasible above it.

## Why random messages cannot change the leading term

At an optimum the conditional first and second mean squared errors on any draw are at most $2pD_1\le2\eta^2/5$ and $2pB<4\delta^2$. The probability of first residual norm at least $2\eta$ or second residual norm at least $1/40$ is therefore at most $1/10+16/25<1$. Choose one surviving message per draw. This is a proof device. The selected messages need not jointly define a local encoder or respect the average budget.

The three rank tests apply since $2\eta<1/40$. Each forbidden sharing would give three rows or columns in dimension at most two. The [independent check](check.py) bounds the oriented determinants of the three displayed matrices on the entire closed entrywise perturbation boxes of radius $1/40$. The determinant is affine separately in every perturbation and in $u\in[2,3]$, so the corner checks suffice. The smallest oriented determinant is $31/40$.

Distinct first targets have separation at least $1/p>4\eta$ by their coordinates. The selected messages need $rh\ge2p$. The first rank test requires $q\ge2$, so the capacity binds and each first cell is used exactly once. There is a single selected second word per low or high class. The second test forces disjoint first indices for the two high types. The third test forbids a low and a high in the same shared row. Thus $h\ge2$ and every low row contains $h$ lows out of two. This forces $h=2$, $r=p$ and one low row. Every high row has one of each high type.

The note's two-stage selection also works. Markov's inequality at first tolerance $A^{-1}$ discards mass at most $2p D_1 A^2$ per draw. Once all cells are occupied, a different cell incurs a fixed positive first loss for fixed $p$ and sufficiently large $A$. Its total probability is $O_p(D_1)$. The resulting adjustment of the low residual estimate is $O_p(D_1)$ since $pB$ is bounded and the retained mass tends to one. This is $O_p(\rho^2 A^{-4})$, which remains negligible compared with $\rho$.

The following two minima remove the need for the factor $w$ in this example.

* The selected first cell minimizes first error among all cells for its draw. Every other cell lies within $2\eta$ of a different target. Its distance to the current target exceeds $2\eta$. Each selected first residual is therefore at most $\sqrt{2pD_1}\le\eta$.
* Any close low second prediction at a high shared row would violate the third rank test. Use its first column divided by three in place of the normalized low first prediction, since the target column is $3g$. A close low second prediction exists and both low targets coincide. Their global minimum second residual is realized at the sole low shared row $U_0$ with the same nearest second word $W_0$. The two draws together imply $\|U_0W_0-S_L\|_F\le\sqrt{pB}$, even if the encoder had used other messages.

It follows that $|c^\top U_0W_0e/2|\ge\rho$ and $|g^\top U_0W_0e/3|\le21$. In particular there is no additive error that could dominate $\rho$ near the endpoint.

## Quantitative lower bound

Use the note's $V,\ell,n,v$ ordered by the low draws. The entries of $\ell$ differ from the corresponding entries of $(1,2)$ by at most $\eta$, and $v$ is within this tolerance of $(3,8)$ or $(8,3)$. The nominal determinants are $2,-13$. Thus $|\det(\ell,v)|\ge2-14\eta-2\eta^2\ge2-15\eta>0$ and $V$ is invertible. We have $\|v\|\le10$, $\|\ell\|\le\sqrt5+2\eta$.

Write $n=\alpha\ell+\beta v$ and multiply by $V^{-1}W_0e$. The cross term uses $|e_2^\top U_H W_0 e|\le2A^2$, because both factors are capped. Cramer's rule gives

$$
\rho\le21|\alpha|+2A^2|\beta|
\le \frac{210+2A^2(\sqrt5+2\eta)}{2-15\eta}\|n\|.
$$

Projecting the two minimum first residuals onto $c$ gives $D_1\ge\|n\|^2/p$. Consequently the normalized ratio is at least

$$
\left(\frac{1-15\eta/2}{1+\eta+53/A^2}\right)^2
\ge 1-17\eta-106/A^2
\ge 1-107/A^2,
$$

using $\eta\le2\delta/A^2$. The estimate holds even for budgets approaching $B_*$ as a function of $A$.

## Boundary and scope

At $p=2$, $A=20$, $B=0$ the construction gives $D_1=1/4{,}000{,}000{,}000$, four times the asymptotic leading term. At $B_*=1/10{,}000$ the first loss can vanish and the ratio itself is undefined. The finite-cap calculation gives an upper witness only.

This review concerns signed real entries, fixed books and the stated source family. It leaves finite precision, random redesign of books between draws, other source laws and small-cap optima open. It establishes no calibration cost saving for the broader C question. The claims about exact additional capacity and the two-bit threshold are outside this review.

## Reproduction

An independent Codex agent wrote this argument and the separate standard-library check. The supplied replay matched its transcript under Python 3.11.15. The [independent output](check.txt) reports minima over 2,048 determinant corners, counts of all compatible low and high type placements at $p=2,4,8$ after the rank restrictions, and 64 exact signed constructions including $\rho=10^{-120}$ and the endpoint. The analytic argument supplies the quantifiers over encoders, budgets and rates.

Run from the project root with the bundle in its intended review directory.

```sh
set -e
set -o pipefail
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
d=artifacts/tc-overnight/reviews/joint-cap
t=artifacts/tc-overnight/shared/theory
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$t/check_rectangular_rate.py" | diff -u "$t/check_rectangular_rate.txt" -
python3.11 -B "$d/check.py" | diff -u "$d/check.txt" -
```
