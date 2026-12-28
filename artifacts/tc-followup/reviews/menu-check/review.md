# Internal review of the paid two-line menus

I support the [two-entry formula and finite search](../paid/menus.md) and the [opposed-line bound and equality tests](../paid/antipodal.md) at [manifest](../paid/SHA256SUMS) SHA-256 `eaf85fb5620138ff2c50a7972b7bca7aa8f0616cda5aef237b730d2334971c0b`. This is an internal AI check.

The [contract](../../axes/paid-plane.md) fixes $A=I_2$, two lengths in $(0,1]$, and the relative angle. The encoder sees both lines and deterministically selects a public axis before rounding. The total is $16+b$ bits for the shared ternary weight, two inputs and one of $M=2^b$ entries. Exact table values, storage, search and transform work are separate. The expectation over draws must meet both ceilings at each source angle. Product means and integer outputs give the entrywise lower bound via $\mathbb E Z^2\ge|\mathbb E Z|$. Inverting the output rotation in the inner map gives one identity weight and adjacent in-range input rounding attaining both bounds. This justifies using closed arcs even with [admissible dependencies](../../../tc-overnight/shared/theory/nuclear-axes.md#model).

## Checks on the arguments

In radians $L=\pi/2$. A radius $t\le L/2$ in task $i$ gives ceiling $d_i-d_i^2+d_i f(t)$ with $f(t)=\cos t+\sin t-1$. I use $x,y$ for the two radii and rescale all angles together in the numerical examples.

For two entries let $q=L/2$, $a=q-y$, $b'=q-x$. When both missed arcs are nonempty, the spacing $t$ must belong to $[2\max(a,b'),q]$ and satisfy $t\le\phi-a-b'$ or $t\ge\phi+a+b'$. This gives both branches of the formula. At zero missed radius all comparisons involving that open arc disappear. For $\phi=q$ the resulting jump from the left limit $L/3$ to $L/4$ at $y=q$ is genuine. For coincident lines the tighter common excess radius uses $\max(d_1,d_2)$, giving the stated one-dimensional bit exponent.

For arbitrary counts, pin one axis and compare every lower endpoint with every upper endpoint at each contact. The resulting graph includes self-loops. A simple cycle has at most $M$ edges, each with slope $0,1,2$ in $x$, giving denominators at most $2M$ in integral input units. At a fixed scaled price, flooring the axes preserves all comparisons. Closedness then suffices at cell boundaries. For exact real inputs the lift differences have absolute value at most three. Paths from the pinned axis use at most $M-1$ edges after dropping nonnegative cycles, validating the finite coefficient lists. The subset search can still be exponential.

For opposed lines take $N=2M$ and units $h=L/N=1$. Write $2y=m+r$ with $m$ integral and $0<r<1$. At $x=q+1-y+e$, each pair of starts must fit its forward and reverse distances into $k$ and $N-k$ gaps of size at most $1+e$. For $k\le m-1$ this forces $e\ge r/m$. For $k\ge m$ it forces $e\ge(1-r)/(N-m-1)$, with that branch impossible at $m=N-1$. At equality with the smaller term cut any unsaturated gap. A unique active branch forces a fixed stride $s$ on the remaining path. All residue counts are even exactly when $s\mid M$. A tie duplicates one vertex on the odd ring of size $N-1$, leaving every other stride cycle odd. The proposed placements attain each passing case.

At integral $2y/h$ the original even-cycle test still matters for general counts. For example $M=3,y=5/2$ gives two triangles at stride four. The ordered-start solver also handles coincident starts. Inserting a distance equality adds two opposite edges whose joint traversal contains a removable closed walk, justifying its shortest-path update.

## Independent check of both eight-entry prices

Take $L=16$, $\phi=8$. Each entry covers two intervals of length $\ell=x+y-8$ with starts separated by $d=8+y-x$. Checking the two examples gives bounds that extend over these ranges.

| Range of $y$ | Claimed $x$ | First starts of the eight pairs |
| --- | --- | --- |
| $[3/2,24/13]$ | $8-y/3$ | $4j,4j+\ell$ for $0\le j<4$ |
| $[2,13/6]$ | $7$ | $2j$ for $0\le j<8$ |

Add $d$ for the partner and $y$ to the first start for the axis, modulo 16. In the first row $d=2\ell$ and the block gaps are $\ell,\ell,\ell,4-3\ell$. In the second $d=2+\ell$ and gaps alternate between $\ell$ and $2-\ell$. Every gap is at most $\ell$.

At any smaller $x$, $2\ell<d$ and $11\ell<16-d$, so each directed pair spans three or four gaps. [Exhaustive enumeration](check.py) takes the least unused label and tries both signs of both strides. The 194 pairings fall into three cases.

* In 176 cases two disjoint four-gap paths imply $16\le8\ell+2d$.
* In 16 cases a cyclic relabeling gives the walk $0,4,5,2,3,7,8,11,12,15,16$. It uses four forward pairs, one reversed pair and five single gaps, giving $16\le5\ell+3d$.
* In two cases every second label starts a three-gap pair. Three disjoint pairs imply $16\le7\ell+3d$. Summing all eight gives $8d\le16+8\ell$ since every second gap is counted twice.

In row one, each of $8\ell+2d,5\ell+3d,7\ell+3d$ is at most 16 at the displayed price and strictly smaller below it. In row two the first two bounds work the same way, while $8d\le16+8\ell$ requires $x\ge7$. This proves the examples $89/12$ at $7/4$ and $7$ at $32/15$ without a denominator assumption.

## Boundary and reproduction

Random selection changes the result. With unit lengths, $\phi=q$, $M=2$ and $y=q/2$, the deterministic optimum is $x=q$. Mix axes $0,q$ equally before rounding using the same one-bit field. At every angle both expected losses are $(f(t)+f(q-t))/2\le f(q/2)$ by concavity, where $t$ is the distance to axis zero. Determining the full randomized frontier is a follow-up.

The conclusions cover a fixed-rate, unclipped scalar subproblem of [OP4](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md). General clipping, other coupling rules, vector and nested-lattice codecs remain open here. The argument supplies neither [calibration sketch costs](../../../../records/6a4393e6-ff85-476e-85d5-4e6aa305c9b8.md) nor [gradient cutoff savings](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md).

Python 3.11.15 reproduced the [saved output](../paid/check.txt) byte for byte. The [new checks](check.txt) price all anchored integral menus for 115 small instances over candidate denominators, test eight three-entry bounds, and check both eight-entry constructions at six budgets. From the repository root run

    set -e -o pipefail
    prior=artifacts/tc-followup/reviews/paid
    audit=artifacts/tc-followup/reviews/menu-check
    shasum -a 256 -c "$audit/inputs.sha256"
    (cd "$prior" && shasum -a 256 -c SHA256SUMS)
    python3.11 -B "$prior/check.py" | diff -u "$prior/check.txt" -
    python3.11 -B "$audit/check.py" | diff -u "$audit/check.txt" -
    (cd "$audit" && shasum -a 256 -c SHA256SUMS)
