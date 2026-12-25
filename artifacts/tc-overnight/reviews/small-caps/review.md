# Independent review of smaller fixed-point caps

**Verdict — supports both claims.** For the [four equiprobable draws](../../shared/theory/positive-vectors.md#contract), two choices per index field, signed books on the same grid, exact products and $B=0$, the [smaller-cap result](../../shared/theory/positive-small-caps.md) gives $4T^2\min D_1=20$ eventually for fixed $27/32<\alpha<1$. At equality on the left the construction works with the negative endpoint allowed. For each fixed rational $0<\alpha<1$ the eventual minimum on every exponent class modulo a computable period is effectively determined. I found no material defect.

This is an independent Codex proof review and standard-library replay on base `40977a929f31b931c4372f2c9e1d462c6d3c5b1b`. The [input hashes](inputs.sha256) pin the reviewed evidence. The checks below use Python 3.11.15.

## Why the reduction covers the encoders

Vanishing first loss forces four distinct designated cells. Each has positive probability on its draw eventually, so exact second loss requires an exact second choice there. For mixed tables, normalize using the two first words. Each limiting row is invertible and needs both second slots to realize $(2,4)$ and $(3,6)$. The [independent check](check.py) verifies that the two unordered pairs of inverse images disagree in each of the four mixed assignments up to relabeling. Inversion is continuous here. For pure rows a nearest first choice and one exact second word per row are feasible locally on this source. Hence stochastic decisions and common coins cannot lower this minimum.

I checked the [integer reduction](../../shared/theory/positive-fixed.md#integer-reduction) at zero budget. In the notation there, writing $D=uP+vH_2$ gives $Tu\to s-tU_2/V_2$ and $Tv\to t/V_2$. Applying this to $w$ with $Pw=Dw=2T$ gives $|t|\ge |V_2|/\alpha^2$. Scaling a coarser grid by $2^q$ scales the first error numerator by $16^q$. Both displayed constructions fit eventually, giving $\alpha^4 E_{\max}<36$. Thus $t^2\le10E_{\max}$ excludes the reversed ordering, and $b=(b_0)_1=t$ would imply $t^2\le E_{\max}$, also impossible.

## Independent exclusion and a near miss

For $\Delta$ diverging, $Dw=2T$ requires $\|D\|_\infty\ge2$. The cap bound forces $|t|=13$ at $E\le19$. Evaluating the two high minors of the original first columns at the root of $tT+C_0$ excludes all 76 tuples. At least one elimination constant is nonzero in every case.

With $\Delta$ bounded, take fixed $x,y$ and normalize $y\ge0$ for the lower bound. The growing integer $L$ divides $2C_0(t-b)$, forcing $C_0=0$. Also $w'-y=-H^{-1}e\to0$ gives $e=0$. The conditions $\|y\|_1\ge7$ and $\|y\|_\infty<|t|/2$ leave $|t|\ge9$. The 26 low tuples give 66 full tuples. The manuscript's bound $\Delta\le565$ follows from the formula for $D$ using $|s|\le6$ and $\|h\|_\infty\le5$ when $|t|\le11$. At $|t|=12$, $P=Th/\Delta-D/2$ forces $D$ even once $T$ absorbs the power of two in $\Delta$. The equation $Dy=t$ then requires $\|D\|_\infty\ge4$, giving $\Delta\le50$.

The [replay](check.txt) enumerates integer $D$ first. Its coordinates have magnitude at most $6+8\cdot12/6=22$ by the row identity and the two limiting caps. Recover $x$ from $Dx=s$ and $\det[x\ y]=\Delta$. This gives 926 cases after the limiting caps. The supplied checker applies different preliminary divisibility filters, so its intermediate count differs. For $N=\Delta M$, Cramer's rule gives $w=(2/t)\operatorname{adj}(N)(1,2)^\top$. Testing $T$ modulo $\operatorname{lcm}(\Delta,|t|)$ suffices for all matrix and word divisibilities.

Only two residues with their respective tuples give integral matrices. Both have $E=16$, $x=(9,-1)$, $y=(5,3)$, and require $w_1=(192\pm5T)/6$. Neither is integral for $T\equiv4\bmod6$. In one case the second column of $M$ is $(-5T/32+2,-5T/32-2)^\top$. Adding 1 to both entries gives $w_1=(224-5T)/6$ and costs four more units. The unique extreme coordinate at large $d$ can be flipped to $-27T/32$. At $\alpha=1$ even the strict cap permits the [construction with $E=10$](../../shared/theory/positive-fixed.md#constructing-the-books), so the upper endpoint matters.

## Periodicity and limits

The exact low equations give the coefficient pair of $w$ on $x,y$ as $2T(t-b,T+a_1-s)/(tT+C_0)$. This and the row identity justify both finite vector bounds. If $J\ne0$ or $C_0\ne0$, one factor is restricted to finitely many divisors. Eventual integrality of the resulting rational functions requires a zero polynomial-division remainder, since rational polynomials at integer arguments have bounded denominators. The remaining congruences and cap signs are effective.

If both constants vanish, the basis $\beta,V$ has determinant 3. Since $Dw'$ is integral and tends to $t\ne0$, it forces $\xi=0$. A nonzero $\eta$ requires $-\eta t$ to be an integer multiple of $L$, leaving finitely many choices. Otherwise each stored entry uses at most one factor besides $T$ and constants. When both factors grow, the leading nonzero term of each cleared cap inequality fixes its sign, with identically zero tested separately. Fixing either small factor returns to the preceding case. In the remaining interval each residue of the exponent $j$ occurs eventually, and both powers of two are past their transients. Taking a common period and minimizing over a finite union is valid for strict and weak inequalities.

This last part is a proof audit. The replay covers the finite exclusion and constructions. It does not implement a solver for arbitrary ratios, establish a nontrivial optimal period or determine the first valid exponent. The construction alone leaves the strict endpoint $27/32$ undecided. The result concerns this fixed source and decoder. It leaves the sketch cost criterion of [C](../../../../investigation/6a4393e6-ff85-476e-85d5-4e6aa305c9b8.md), the separate grid questions [C4](../../../../investigation/c6996cc8-c36b-422c-881b-dab42beecb1e.md) and [C4a](../../../../investigation/5000eda7-4ed3-44b1-927f-15741c4fd991.md), and the selection criterion of [T](../../../../investigation/b5b93d2d-6e5b-4679-92be-417d295592cf.md) open.

## Reproduce from the project root

    set -eo pipefail
    review=artifacts/tc-overnight/reviews/small-caps
    theory=artifacts/tc-overnight/shared/theory
    (cd "$review" && shasum -a 256 -c SHA256SUMS)
    shasum -a 256 -c "$review/inputs.sha256"
    export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
    python3.11 -B "$theory/check_positive_small.py" | cmp - "$theory/check_positive_small.txt"
    python3.11 -B "$review/check.py" | cmp - "$review/check.txt"
