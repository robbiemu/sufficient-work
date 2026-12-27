# A seven-bit GaugeFloors decoder on a circle and a sphere

The least worst-case first squared loss is **\(1/2\)** at every second budget
\[
 D_* \ \le B\le\ 0.1535,\qquad
 D_* = 1-\frac{1}{\tan^2(36^\circ)+2\tan(36^\circ)\tan(24^\circ)}
      =0.148805190622614\ldots .
\]
This internal Codex review supports both covering inputs and their use in a charged, deterministic vector code. The sphere needs exactly 32 words throughout this interval. The left endpoint is sharp for the decoder plateau. The upper crossover remains open. This settles the stated subproblem of GaugeFloors. The broader criterion also asks for other codebooks, clipping, rounding couplings and lattice models. [Pinned covering proof](../../cover/thirty-two.md) · [Charged decoder model](../../../tc-overnight/shared/theory/charged-circles.md) · [GaugeFloors criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md)

## What the mode count forces

Fix \(A=I_5\). The two unit targets range over the whole Cartesian product \(S^1\times S^2\) in orthogonal two- and three-dimensional blocks. A joint encoder sees both targets and selects one of 128 preinstalled reconstruction pairs. Each pair has two fixed words with freely designed radii. Only the common seven-bit index is sent.

At loss \(D<1\), a nonzero word \(r v\) with \(\|v\|=1\) covers only directions with
\[
 x\cdot v\ge \frac{1+r^2-D}{2r}\ge\sqrt{1-D}.
\]
The last inequality follows from \((r-\sqrt{1-D})^2\ge0\). The radius \(r=\sqrt{1-D}\) attains it. A zero word covers no direction at such a loss.

Fix any first target. Its compatible modes must cover the entire second sphere, so at least 32 modes must be compatible there whenever \(B\le0.1535\). If the first loss is \(D_1<1\), each first word covers at most the fraction \(\arcsin(\sqrt{D_1})/\pi\) of the circle. Integrating the compatible count gives
\[
 32\le 128\,\arcsin(\sqrt{D_1})/\pi.
\]
This gives \(D_1\ge1/2\). The same lower bound holds immediately for \(D_1\ge1\). For \(B<D_*\), any feasible code needs at least 33 compatible modes at each first target. The bound there becomes \(D_1\ge\sin^2(33\pi/128)>1/2\).

Use four equally spaced first directions with radius \(1/\sqrt2\) and the 32 verified second directions with radius \(h_*=\sqrt{1-D_*}\). Their Cartesian product has exactly 128 pairs. Each pair is obtained by applying one fixed block rotation to the same two private words, one per block. Both private fields cost zero bits. A circle target halfway between adjacent first centers has nearest loss \(1/2\). A second target normal to a supporting face has three nearest words, each at squared loss \(D_*\). These targets can occur together. Selecting a mode from \(A\) alone would leave just one spherical word for this fixed \(A\). Its opposite direction has loss \((1+r)^2\ge1\). Joint selection is a substantive model assumption.

## Audit of the two spherical costs

**Global count.** A covering cosine \(h>0\) bounds the support function of the hull below by \(h\). Separation puts the closed ball of radius \(h\) in the hull. Every distinct unit site is extreme. Triangulating polygonal facets with diagonals and projecting radially gives short great-circle edges and \(F=2N-4\) triangles. Their total angle excess in degrees is 720. At each vertex of degree \(d\le5\), the difference \(360-64d-40(6-d)=24(5-d)\) is nonnegative. Euler's relation gives at least 12 units of positive deficit, including triangulations with degrees above six. Hence the total weighted excess is at least \(720+480\lambda\) for the multiplier in the pinned proof. Extra arbitrary distinct sites handle smaller books.

**Interior and exterior circumcenters.** For a cyclic gap \(u\), tangent components at one endpoint are proportional to \(H(1-\cos u),\sin u\), where \(H\ge h\) is the distance to the triangle plane. The signed base angle \(g_H(u)\) consequently changes sign at 180 degrees. Two incident signed angles add to the face angle. Its positivity follows from \(g_H(360-u)=-g_H(u)\), strict decrease and a positive third gap. On \([0,180]\), \(g'_H=-H/(2\Delta_H)\) with \(\Delta_H(u)=1-(1-H^2)\sin^2(u/2)\). This gives strict concavity in the interior and monotone upper bounds on decreasing \(H\) to \(h\).

For a large gap \(360-s\), set \(v=s/2\), \(c=\cos v\). The other two gaps sum to \(s\le180\). Jensen gives area at most \(4g_H(v)-2g_H(s)-180\). Its derivative in \(H\) is nonpositive because
\[
 \Delta_H(s)-c\Delta_H(v)
 =(1-c)\big[1-(1-H^2)(1+c/2)\big]\ge0
\]
at both tested radii. The two smaller face angles are at most 90. These estimates bound the one- and two-marked prices by the stated endpoint test. The derivative of that bound has the sign of a concave quadratic in \(\sin^2(s/4)\), negative at zero and positive at \(1/2\). Any interior turn is a minimum. The area bound itself increases with \(s\) and handles the zero- and three-marked cases. A triangle with cyclic gaps \(214,101,45\) degrees reproduces the signed-angle formula by direct tangent dot products in the independent replay. [Check](check.py) · [Output](check.txt)

**Local extrema and arithmetic.** When all gaps are at most 180 degrees, the two equal-weight terms in each mixed price are bounded by concavity. For one marked corner the coefficients on the opposite and incident gaps are \(a=2\), \(b=2+\lambda\). For two marks they are \(a=2+2\lambda\), \(b=2+\lambda\). The resulting function of the distinguished gap \(x\) is strictly concave. At \(D_*\) the gaps giving \(g(x)=24\) and \(g(180-x/2)=36\) satisfy \(b/a=\Delta_h(180-x/2)/\Delta_h(x)\) in the one-mark case. This gives the maximum \(12+8\lambda\) and forces \(H=h_*\) in equality. For the other mixed cases a tangent bounds the function on the full closed interval, and its larger endpoint bounds the maximum. An independent numerical check locates the stationary points by solving \(a\Delta_h(180-x/2)=b\Delta_h(x)\) as a quadratic in \(\cos(x/2)\). [Stationary values](check.txt)

The source's directed integer calculations cover every remaining strict comparison. The tighter mixed tangent for 58 faces has upper bound \(12.880109042\), below the required \(12.881305084\). I checked floor and ceiling rounding, positive denominators, the square-root endpoints and the arctangent addition identity used for \(g\). The argument bounds give absolute errors below one \(10^{-39}\) mesh unit for the degree-61 arctangent and degree-60 sine and cosine polynomials. Machin's identity follows from \(\tan(4\arctan(1/5))=120/119\) and subtraction of \(\arctan(1/239)\) in the first quadrant. The certificate replay matched its transcript byte for byte. This excludes 31 sites at \(0.1535\) itself. With 32 sites at \(D_*\), every face must attain equality, which rules out every strictly smaller loss. [Source certificate](../../cover/angles.py) · [Pinned transcript](../../cover/angles.txt)

**Actual reconstruction words.** The independent replay builds the 12 primary sites from cyclic permutations of \((0,\pm1,\pm(1+\sqrt5)/2)\) and the other 20 from normalized face sums. For an edge endpoint \(u\) and its incident face centers \(c,d\), write \(a=1/\sqrt5\), \(u\cdot c=u\cdot d=p=\sqrt{(1+2a)/3}\), \(c\cdot d=q=\sqrt5/3\). The normal \(W=\alpha u+\beta(c+d)\) with \(\alpha=1+q-2p,\ \beta=1-p\) has common dot \(s=1+q-2p^2\) at those sites. Integer arithmetic in the golden ratio and rational square-root brackets put every other site strictly inside its supporting halfspace. This checks 1,740 inequalities for 60 distinct triangular facets, the maximum possible with 32 vertices. Their common squared height is \(s/(\alpha+2\beta)\). The face angles computed from \(p,q\) are \(72,60,60\) degrees. Their signed base angles \(36,36,24\) give the exact height \(h_*\) by the gap equations. The hull therefore contains the radius-\(h_*\) ball and the book covers \(S^2\). [Coordinate and support check](check.py) · [Output](check.txt)

The equality conditions also determine the stated book up to a single orthogonal map and relabeling. Each face has one marked 72-degree corner, and all its sides are fixed by its angles. Matching an initial face determines the two dot products for each new vertex across a shared edge. The two solutions are reflections in the span of the edge, and the adjacent triangle occupies the opposite side. Connectivity propagates the fixed map to every site.

## Reproduction

Run from the repository root with Python 3.11.15 and its standard library. The input manifest records the exact local proof, certificate, decoder model and criterion used in the review. [Input revisions](inputs.sha256) · [Review manifest](SHA256SUMS)

~~~sh
set -o pipefail
shasum -a 256 -c artifacts/tc-followup/reviews/cover/inputs.sha256
(cd artifacts/tc-followup/cover && shasum -a 256 -c early.sha256)
python3.11 -B artifacts/tc-followup/cover/angles.py | diff -u artifacts/tc-followup/cover/angles.txt -
python3.11 -B artifacts/tc-followup/reviews/cover/check.py | diff -u artifacts/tc-followup/reviews/cover/check.txt -
(cd artifacts/tc-followup/reviews/cover && shasum -a 256 -c SHA256SUMS)
~~~
