# Can the kernel make Hadamard signing cheaper?

**Unrestricted HS remains open.** The best next test is the case where the quadratic score vanishes identically. On one explicit family, asking for substantial motion outside the kernel already forces the exact integer product problem in scalar probes. Yet a move entirely in the kernel can reach just as many faces and satisfy every original test. The distinction is visible at order 32.

[Previous checkpoint](hs-transcripts.md) · [Brief and credit](../records/f7f2ff04-d770-4f10-913e-695d0d24f6ff.md) · [Pause and handoff](../records/6f74e2c4-61a2-4889-aaf5-48c1adb3e299.md)

## What a solution owes

For a raw sign Hadamard $A$ of order $d$ let $H=A/\sqrt d$. [HS](../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) asks for one deterministic shared sign vector $s$ with
$$
 \|H\operatorname{diag}(s)x_i\|_\infty
 \le \|x_i\|_2\sqrt{2\ln(4md)/d}
$$
for every member of a fixed bank of $m$ vectors in $\widetilde O(md)$ total work, including setup and matrix access. The [exact-real model](../artifacts/kh-sprint-2026-12-19/h1/scan.md#statement) allows long registers in the signing algorithms. These bounds count arithmetic operations. Bit complexity remains separate. A scalar probe reads one sign. Probe bounds can allow unlimited work between reads. In the cube algorithms we count products by $A$ or $A^\top$ on polynomially bounded integers separately from other work. Paying for those products from raw entries remains a central problem.

ChatGPT 6.3 Pro proposed simultaneous progress on a cube section and exact row-sum certificates in its review of [the preceding revision](https://github.com/robbiemu/sufficient-work/commit/a5d466fd78090f9da33fc9c4b5f3a6a4ab0cc1fd). **robbiemu** adopted both directions, emphasized the cube and requested this pause for outside guidance. The linked records separate those choices from the derivations and checks.

## The two halves

Take arbitrary input and output halves $J,R$ of size $k=d/2$, extend $v$ on $J$ by zero and set $Z=2H_{R,J}^{\top}H_{R,J}-I$. For inverse-polylogarithmic $\nu>0$ seek
$$
 \|v\|_\infty\le1,\quad \sqrt2\|Hv\|_\infty\le1,\quad
 \|v\|_2^2\ge k/\mathrm{polylog}(d),\quad
 v^\top Zv\le2\nu\|v\|_2^2 .
$$
The factor $\sqrt2$ gives the stronger box for the [flat live half](../artifacts/hs-transcripts/motion.md). The review's unscaled box follows immediately. Trace zero and $\|Z\|\le1$ put at least $\nu k/(1+\nu)$ dimensions below or at $\nu$. A vertex of the graph over this subspace inside the two boxes has at least that many tight inequalities. Each tight coordinate contributes one to $\|(v,\sqrt2 Hv)\|^2=3\|v\|^2$. Existence is easy. Finding enough such coordinates cheaply is the issue.

**A small example.** In the [paired-channel construction](../artifacts/hs-structure/half-only.md#a-kernel-point-with-the-same-face-count), take $t=q=N=2$. Two copies of a private transform act on neighboring channels. The difference cancels outside a designated set. A shift of the input Walsh label moves the signal from channels 0 and 2 into 0 and 1, so the difference disappears.

| Order 32, eight tight inputs | Raw peak | $v^\top Zv$ | $\lVert Zv\rVert^2$ |
| --- | ---: | ---: | ---: |
| Favorable direction | 4 | $-8$ | 8 |
| Shifted direction | 4 | 0 | 0 |

Both pass regardless of the private signs at this small size. The example illustrates the geometry. For $q\ge2$, if the first collection of tables is public Walsh, a shifted choice can avoid every private read by enumeration.

## Positive constructions and where they stop

* **Most halves.** For every sign Hadamard, fix either half. [Two deterministic sparse trials](../artifacts/hs-structure/halves.md) use two forward products and linear other work to reach $\Omega_h(d/\log d)$ input faces for all but a $d^{-h}$ fraction of opposite halves, for fixed $h\ge1$ at sufficiently large orders. The first halves of Walsh defeat both trials and the six-product fallback. The exceptional pairs can matter in an adaptive walk.
* **Some worst-case pairs.** [Adaptive choices of columns](../artifacts/hs-structure/nonlinear.md) cancel concentrated entries when two specified arrays are diffuse up to unknown low rank. This costs polylogarithmically many products and near-linear other work. [Repeated factors](../artifacts/hs-structure/kernel.md) with structured halves can fill both boxes exactly in the kernel at flatness one. For [two differently wired blocks](../artifacts/hs-structure/wiring.md), each with a constant first column, a single list handles every output half for most permutations, with the input half fixed independently.
* **Charging access.** For [two arbitrary repeated factors](../artifacts/hs-structure/frames.md), knowing one true group suffices for near-linear discovery and products, arbitrary half pairs and, separately, sharp HS signing. The [two-stage construction](../artifacts/hs-structure/two-stage.md) handles the review's obstructing Walsh family by choosing a fresh word. A [discounted walk](../artifacts/hs-structure/discount.md) adds a signed energy comparison on an integer bank with extra peak allowance. On dense tables it still pays quadratic setup.

## What the negative results actually exclude

**Strengthening the move.** For the paired family, give away the layout and $Z$ with $Z^3=Z$, keeping both collections of tables independently arbitrary and private. Requiring $\|Zv\|^2\ge k/\mathrm{polylog}(d)$ even with a loose raw peak $d^{1-\gamma}$ for fixed $0<\gamma<1/2$ would [force near-linear exact product probes](../artifacts/hs-structure/half-only.md) at arbitrary dyadic orders if solved in near-linear probes. The implication holds even for lists of polylogarithmic size. A favorable Rayleigh margin of inverse-polylogarithmic size on a long move suffices here since $|v^\top Zv|\le\|Zv\|^2$. [Sparse continuous odd extraction](../artifacts/hs-structure/escape.md) from an arbitrary valid response can vanish despite many tight coordinates.

**Changing supports.** Given boxed moves of squared length $\ge |S|/\mathrm{polylog}(d)$ on every dyadic-size support $S$ with sufficiently accurate raw images, [fractional rounding](../artifacts/hs-structure/motion-products.md) computes exact bounded integer products in near-linear work if each call is near-linear. It decreases $\sum_j\sqrt{1-|x_j|}$ until rounding yields a signed indicator with total input error at most $1/16$. Including the image errors still gives less than half a unit of output error. Iterating on odd coordinates removes the unknown signs. Without images a range of support sizes and loose peaks yields a separate probe implication.

**Relying on geometry alone.** For actual sign tables, [fixed spaces of dimension $r$ on both sides](../artifacts/hs-structure/spans.md) can limit squared length to $7r\sqrt n+60r^3$. Adaptive choices can escape. The [one-sided](../artifacts/hs-structure/nearly-flat.md) and [two-sided](../artifacts/hs-structure/whole-cube.md) adaptive adversaries instead use real rotations near Walsh. Even with public sums and signs, fewer than $\lfloor n^{1/32}\rfloor$ arbitrary real products can leave only $O(n^{30/32})$ guaranteed squared length in the two-sided problem. Those rotations violate exact sign magnitudes.

## Independent check on the row-sum route

At a completed table with $b$ nonzero row sums the shortest [certificate](../artifacts/hs-structure/certificates.md) has size between $d+b-1$ and $bd$. The fractional optimum is $d$. Typical Walsh column signings need at least $(1/2-o(1))d\log_2d$ reads even against row permutations. This is compatible with near-linear cost. [Minimal trades](../artifacts/hs-structure/minimal.md) can encode a smaller Hadamard and still share one hit. [Approximate rank](../artifacts/hs-structure/masks.md) and [affine row restrictions](../artifacts/hs-structure/pivots.md) give further cheap cases.

For all sufficiently large $d=4^a$, after any set of at most $c_0d^{25/24}/(\ln d)^{1/6}$ reads at certain centers, [two relaxations](../artifacts/hs-structure/geometry.md) can accept the same incorrect integral output using separate witnesses. A super-near-linear certificate lower bound requires **actual sign completions**. Look next for placements that avoid common hits and realize the wrong product under both sets of constraints in one table.

## Exact next experiment

Take $H=W_2\otimes U$ with normalized Walsh $W_2$, $U$ any normalized sign Hadamard of dyadic order $n$, and both halves first. Then $Z=0$. Find a deterministic $x$ with $\|x\|_\infty,\|Ux\|_\infty\le1$ and squared length at least $n/\mathrm{polylog}(n)$ using polylogarithmically many bounded integer products by the raw table and its transpose and $\widetilde O(n)$ other work. Try selecting new directions from observed entries after a peak, using the exact sign identity $nU_{ij}^2=1$. Test signed Walsh and the [concentrated-column example](../artifacts/hs-structure/nonlinear.md) first. Reject a rule trapped in predetermined spans or one that would work unchanged for the real rotations.

This isolates a necessary special case of the cube algorithm. A solution would still owe nonzero scores, changing live sets, general banks and charged products. The evidence rules out several shortcuts and leaves both outcomes for unrestricted HS plausible.

## Evidence for external review

| Claim | Record and independent audit |
| --- | --- |
| Simultaneous faces | [Result](../records/ae8c6141-79ca-4bbb-8039-f89e014e2757.md) · [Review](../records/f85dd87a-dc5e-4f42-8ef5-93ac748ca7ab.md) |
| Products and kernel escape | [Result](../records/920b9696-33fe-4907-8d9c-8f8fc213e3c1.md) · [Review](../records/bfc40756-2310-4a1f-b25b-fa2ddb187177.md) |
| Fixed spaces and real rotations | [Result](../records/b60503c0-b13d-4105-a8a6-24abafa37e0c.md) · [Review](../records/87402439-78ec-47db-a950-17301bc30513.md) |
| Weighted algorithms and hidden factors | [Result](../records/b0964081-a267-42c4-8da3-8493e323948b.md) · [Review](../records/eea148db-46e3-42e0-9d6d-31d7992555b1.md) |
| Certificates and trades | [Result](../records/f5d7f9ce-1fcc-485c-93e4-27c351b7e61a.md) · [Review](../records/70f7712a-ae7f-41d2-99e0-911aa574f80d.md) |
| Local counts and false outputs | [Result](../records/80ed7b13-8561-472d-bec3-39fe306507a6.md) · [Review](../records/dabeda24-65fd-4af8-a651-4e762f17081e.md) |

Each result pins the evidence by SHA-256. From the repository root run `for check in artifacts/hs-structure/*_check.py; do python3 -B "$check" || exit 1; done`. The column and minimal-trade notes also include short inline replays. These are mathematical arguments with finite checks. The [Lean advisory evaluation](lean-linter.md) covers the existing formal development separately.
