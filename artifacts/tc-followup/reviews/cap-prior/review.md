# Seven-bit decoder endpoints

The minimum worst-case circle loss is **one half** at every sphere budget in the closed interval
$[1-c^2,0.1535]$, where $c=0.922602194543989\ldots$ and $1-c^2=0.148805190622614\ldots$. The lower endpoint is the smallest sphere budget compatible with circle loss one half. The upper endpoint is a certified budget through which the 31-site exclusion holds.

## Where the bounds come from

Lluis Eriksson’s Theorem 1 gives exactly the 32-site height $c$ and the equality configuration. The 12 icosahedron vertices and 20 normalized face centers are the classical configuration discussed by Tarnai and Wenninger and tabulated by Hardin, Sloane and Smith. Sections 2–7 of Eriksson’s proof also contain the substantive angle argument in the frozen calculation. Both mark degrees at most five, choose a weight that makes the one-mark isosceles triangle stationary, bound the other mark counts, and sum over a triangulated hull. The two weights agree exactly. If $p$ is the adjacent vertex–center inner product and $q$ the neighboring center–center inner product, Eriksson’s $t$ and the frozen $\lambda$ both equal $2((1+p)/(1+q)-1)$. [Eriksson, v1](https://airr.science/papers/ARR-2026-18YK5FEZFS9CXAM0/ARR-2026-18YK5FEZFS9CXAM0-v1.pdf)

For 31 distinct sites, Proposition 3, equation (9), gives a count defect $2/15+4t/5-2s=0.1371261581\ldots$ with $s=0.0207$. The count term alone gives a squared-loss lower bound of $0.1509850500\ldots$. At the tested height $\sqrt{1-0.1535}$, the allowance in (9) is $116(c-\sqrt{1-0.1535})=0.2955504054\ldots$. Even the abstract mark counts of 56 one-mark faces and two two-mark faces, with 12 degree-five and 19 degree-six vertices, fit this allowance when the one-mark penalties are zero. The stronger 31-site exclusion uses the frozen calculation’s separate 58-face test at this height. [Frozen calculation](../../cover/thirty-two.md)

I checked the degree deficit sum, the signed-angle bound when the facet circumcenter lies outside its triangle, and the interval arithmetic used for the tangent inequalities. The frozen integer replay reproduced its transcript exactly. A separate floating-point calculation solved the stationarity equation for each mixed row. The largest face score was $12.880109002$ rounded up, below the required mean $12.881305084$ rounded down. The integer certificate supplies the strict comparison, including both tangent endpoints. [Integer certificate](../../cover/angles.py) · [Independent calculation](check.py)

## How the endpoints enter the decoder

Take $A=I_5$, arbitrary independent unit targets in orthogonal two- and three-dimensional subspaces, and 128 preinstalled common modes with one fixed output per task per mode. A sphere output of radius $r>0$ can cover a unit target at squared loss $B<1$ only if their angular cosine is at least

$$
\frac{1+r^2-B}{2r}=\sqrt{1-B}+\frac{(r-\sqrt{1-B})^2}{2r}.
$$

A zero word has loss one. Thus the congruent-cap lower bounds apply to every choice of fixed word radii. For every circle target, its compatible modes must cover the entire sphere. At $B\le0.1535$ this requires at least 32 modes. At circle loss $d<1/2$, each word covers at most the fraction $\arccos(\sqrt{1-d})/\pi<1/4$ of the circle. Averaging the 128 arc indicators gives some target with at most 31 compatible modes. At $d=1/2$ the average is at most 32, so some target has at most 32 modes, which requires $B\ge 1-c^2$. [Charged field model and averaging argument](../../../tc-overnight/shared/theory/charged-circles.md)

For attainment, take the Cartesian product of four equally spaced circle directions scaled by $1/\sqrt2$ and the 32 sphere directions scaled by $c$. A block rotation for each pair maps the two fixed seed words to those outputs. The single seven-bit index selects the common mode and attains both losses with zero private bits.

## Reproduction

The frozen local manifest hashes to `960e17b7a793469da82abd1bd0ea0a9290a2dcb47d5150ecc3f35ebb829cd76b`. The external v1 PDF linked above hashes to `cf7af9d80ebe39a8ce4051ac0e4bfa2840b1cf593f4e1eb5890c65d79486d135`.

From the repository root run

```sh
shasum -a 256 -c artifacts/tc-followup/reviews/cap-prior/inputs.sha256
python3.11 -B artifacts/tc-followup/cover/angles.py | diff -u artifacts/tc-followup/cover/angles.txt -
python3.11 -B artifacts/tc-followup/reviews/cap-prior/check.py
```
