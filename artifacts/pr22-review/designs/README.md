# One table of designs for every ceiling

For a fixed source in the weighted reducing-plane family, the minimum table size is **one plus the number of distinct amplitude ratios on positive folds**. Each entry fixes its transforms and joint rounding law once. For each requested second-loss ceiling, the sender can choose probabilities over those entries. Section 4 of the AI-assisted second review of PR #22 proposed this count. The proof below checks it against the written support theorem and its review at revision `3b75e7ed`. [PR review](https://github.com/robbiemu/sufficient-work/pull/22#issuecomment-8111394490) · [Weighted support](../../tc-followup/axes/weighted-global/README.md) · [Support audit](../../tc-followup/reviews/weighted-global/review.md)

## Model

Supply $C_t=W X_t$ of operator norm at most one, with common $m\times k$ weight and private input width $n_t$. Each entry chooses a common orthogonal output change, private orthogonal input changes, a common invertible inner change and a joint law. Real transforms are free. All transformed scalars are in range for adjacent ternary rounding. Given the entry, every scalar has its prescribed mean, one rounded weight is reused and both product means are correct. The loss $D_t$ is the expected squared Frobenius error. Write $(x,y)=(E_2,E_1)$ where $E_t=D_t-(\|C_t\|_*-\|C_t\|_F^2)$. The ceiling $b$ is on $x$ averaged over the chosen entries. [Model and attainment](../../tc-overnight/shared/theory/weighted-planes.md#attainment-and-the-unrestricted-plane-family)

The two output Grams reduce mutually orthogonal planes with one positive singular amplitude $A_i,B_i$ per task, respectively. For ordinary line angle $\alpha_i$ put $w_i=\cos\alpha_i+\sin\alpha_i-1$. On the remainder the Grams commute. Equal or perpendicular lines, or a block on which one Gram vanishes, can be included in that remainder. Only indices with $w_i>0$ enter the sums below. Write $r_i=A_i/B_i$ and let $d$ be the number of distinct such ratios.

## Proof

For every design and $\lambda>0$ the weighted support theorem gives

$$
y+\lambda x\ \ge\ H(\lambda)=\sum_i \min(A_i,\lambda B_i)w_i .
$$

This permits arbitrary output axes, including axes mixing several planes and the remainder. Correct conditional product means let one apply the entrywise bound $\mathbb E Z^2\ge|\mathbb E Z|$ to every integer output. Linearity then gives the same support bound for every mixture. [Support proof](../../tc-followup/axes/weighted-global/README.md#conditional-randomized-frontier)

Start at $(0,\sum_i A_iw_i)$. At each ratio in descending order, add $(\sum B_iw_i,-\sum A_iw_i)$ over the entire tied group. These $d+1$ vertices are attainable. On each plane align to the second task's line until the plane switches, then align to the first. Align both tasks on the commuting remainder and choose the private singular axes. The active planes and active common eigenlines lie in the image of $W$. Complete their basis inside that image first, lift the basis through $W$, and scale kernel vectors to bring both private factors into range. The resulting deterministic partial identity and adjacent input rounding realize the stated losses at the **supplied width**, including deficient rank. [Supplied-factor construction](../../tc-overnight/shared/theory/nuclear-axes.md#simultaneous-nuclear-minima-in-all-dimensions) · [Attainment audit](../../tc-followup/reviews/weighted-global/review.md#conditional-frontier-and-scope)

Install one complete design per vertex. For $b$ between consecutive vertices, mix them to give $x=b$. Their line has price $\lambda$ equal to the switching ratio, so the attained $y=H(\lambda)-\lambda b$ is optimal for the inclusive ceiling. Beyond the last vertex that design attains $y=0$. Below $b=0$ the second nuclear floor makes the request infeasible. With no positive fold the only required vertex is $(0,0)$.

For necessity, choose a positive price $\lambda$ strictly between successive distinct ratios, above the largest or below the smallest. On an open interval about that price,

$$
H(t)=y_j+t x_j,\qquad
x_j=\sum_{r_i>\lambda} B_iw_i,\qquad
y_j=\sum_{r_i<\lambda} A_iw_i .
$$

A fixed loss pair attaining equality at $\lambda$ satisfies the support bound also at $\lambda+\epsilon$ and $\lambda-\epsilon$ in this interval. Subtracting the equality gives $x\ge x_j$ and $x\le x_j$, hence $y=y_j$. At ceiling $x_j$ an optimal mixture has $y=y_j$ and must spend all of $x_j$ by the positive price. Each positive-probability entry therefore attains equality at $\lambda$ and has the very same pair. The $d+1$ vertices are distinct because each switched group has positive total step in both coordinates. Each vertex needs its own installed entry. This uses only the vertex ceilings for the lower bound and includes both endpoints. Tied planes may supply additional pure contacts in the interior of one edge.

## What the count prices

One pure design still has random scalar rounding. The interpolation uses a separate random choice of design with an arbitrary real mixing probability. At a single ceiling, at most two preselected designs suffice. When the receiver knows the ceiling and the table, the adjacent pair is determined and one bit can select its member. A standalone fixed-width index into the whole table takes $\lceil\log_2(d+1)\rceil$ bits, in addition to the $2k(m+n_1+n_2)$ scalar bits. Designing, installing and communicating the real transforms are separate costs. The general deterministic optimum between contacts remains open for this reducing-plane family. Lean proves the deterministic and conditional frontiers for a joint plane. The higher-rank support and the installed count here have written proofs. [Deterministic contacts](../../tc-followup/axes/weighted-global/README.md#why-contacts-have-whole-plane-costs) · [Lean plane theorem](../../../lean/SharedAxes/Plane.lean)

## Rational example

Take three coordinate planes with $(\cos\alpha_i,\sin\alpha_i)=(3/5,4/5)$ and one common eigenline. The first product's amplitudes are $(1,1/2,1/4)$ on the planes and $3/4$ on that line. The second's are $(1/2,1/2,1/4)$ and $1/8$. Use $W=\operatorname{diag}(1,1,1,1,1,1,1,0)$, one private column per plane or line, and constant kernel rows $5$ and $-7$ in the private factors. Scaling the eighth inner axis by $8$ brings both kernel rows into range.

The active ratios $2,1,1$ give three required vertices $(0,7/10),(1/5,3/10),(1/2,0)$. The common eigenline contributes no edge. Skipping the middle vertex would give $21/50$ at $b=1/5$ using the two extremes. At switch price $1$, the pure contacts $(3/10,1/5)$ and $(2/5,1/10)$ cost no additional table entries. The middle and last vertices mixed equally attain $(7/20,3/20)$, between these two contacts.

The exact replay constructs the supplied factors and all eight whole-plane assignments, checks the fixed transforms and losses, and tests coincident and perpendicular endpoint angles. The supporting inequalities for arbitrary axes come from the written proof. From the repository root run the following with assertions enabled. [Source](check.py) · [Expected output](check.txt)

~~~sh
set -o pipefail
python3.11 -B artifacts/pr22-review/designs/check.py | diff -u artifacts/pr22-review/designs/check.txt -
~~~
