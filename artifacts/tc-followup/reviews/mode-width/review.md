# One mode bit at a hard second ceiling

**Supported.** For a fixed factorization and two fixed products in the conditional ternary model, the convexified entrywise program gives the first infimum over finite zero paddings at every feasible second ceiling. At all sufficiently large widths, one can meet the ceiling exactly as an inequality with first excess over the program at most $C/\sqrt{k}$. The same $C$ and width threshold work across all ceilings of this source. The two preinstalled designs can depend on the requested ceiling. The fields and their mode cost $2k(m+n_1+n_2)+1$ bits. This internal Codex audit checked the [proof](../../axes/mode-width/README.md) at SHA-256 04d43adb232ae705c06e34b29595255cda707f111ac3ab491296fcbed6ee9caf and the [source bundle](../../axes/mode-width/SHA256SUMS) at 7819dbe81f5af4c761f82af309b17d5a8d2852de99e30fa97182848c3e9396a0.

## The convex program and its endpoint

Conditional on a design, an integer output $Z$ with mean $t$ satisfies $\mathbb E Z^2\ge |\mathbb E Z|$. Each policy's loss pair therefore dominates its mean orientation price coordinatewise. This mean belongs to the convex hull of the compact orientation set. A planar hull boundary point belongs to a supporting point or segment, whose extreme endpoints occur in the original orientation set. In the lower-dimensional cases the hull's own endpoints suffice. Thus two modes suffice for a program minimum.

At $B=N_2$ every positive-mass mode must already have its second price at $N_2$. The least first price there is achieved by one orientation, with the second product a signed partial matching. Its $d$ active rows are coordinate axes in the joint image. Copy those rows with $d$ deterministic unit weight columns. The residual has rank $r-d$, disjoint output rows and zero second block. Append weight-only and private-only directions as needed to restore the two source spaces. These completions fit since $a+b-r\le h$ for source ranks $a,b$ and width $h$. The residual alone requires replication. This pays the second floor at every width large enough for the construction, including when $d=0$ or $d=r$. The exact check inverts a shear on a source of ranks $(a,b,r)=(3,3,2)$ and integrates all sixteen draws, giving $(D_1,D_2)=(2/5,2/9)$ at width four. [Replication and orbit audit](../padded-triples/review.md)

For every left basis diagonalizing the second Gram, its rows in the second product are orthogonal and admit private axes attaining $N_2$. Thus $L_0=V(N_2)$ is an endpoint certificate for **all** such left bases and every first private turn. The spectral transport estimate applies directly to the entrywise prices. Its off-diagonal bound uses the excess of the second absolute entry sum over the nuclear norm. For example the reviewed sorted-diagonal version permits
$$
K_0=(1+\sqrt2)\sqrt{2mn_1}\,\|C_1\|_{\rm op}\|C_2\|_{\rm op}/g,
$$
where $g$ is the smallest gap between distinct eigenvalues of the full second Gram. The linear estimate persists under mixing. When that Gram is scalar every left basis can pay its floor and $V$ is constant. [Transport proof](../rank-endpoint/transport.md) · [Independent transport audit](../slope-check/review.md)

Convexity orders the secant from $u$ to $v$ above the secant from $N_2$ to $u$ for $N_2<u<v$. The latter slope is at least $-K_0$, and monotonicity gives the upper slope zero. With a common orientation allowance $e$, solving at $B-e$ therefore adds at most $(1+K_0)e$ to the first loss and spends at most $B$ on the second. For $N_2\le B<N_2+e$ the single exact-floor construction works with the same rate. Below $N_2$ every mode is infeasible. For algebraic inputs, orthogonality, an inverse gauge, adjacent ternary supports, conditional joint laws and the final average inequalities have finite real polynomial descriptions. A test at positive tolerance terminates on increasing width by this bound. Table size and computation remain separate costs.

## Uniformity across moving axes

Write $\ell=\lfloor k/h\rfloor$. All original rotated magnitudes $c$ have a common upper bound $M$. For $\mu=c\sqrt\ell\ge K$ the count law has $v=\mu-c^2$ and exterior offsets $\pm\mu/2+O(1)$. The variance error and each rounding offset are uniformly bounded. Cubic interpolation consequently gives exterior mass $2/\mu+O_M(\mu^{-2})$ on each side and positive interior masses bounded below once $K$ is large. This gives $\mathbb E|N-\mu|=O_M(1)$ and $\mu/3\le N\le2\mu$ on the support. For two large types,
$$
\mathbb E|N_iN_j/\ell-c_ic_j|
\le \big(2M\mathbb E|N_i-\mu_i|+M\mathbb E|N_j-\mu_j|\big)/\sqrt\ell .
$$
The total probability reserved for triples is $O(\ell^{-1/2})$ even at the largest supported counts. Every ordinary pair mean is at most $8M^2$ for large $\ell$. Choosing $K/3>(m+n_1+n_2)(8M^2+1)$ and increasing $K$ for positivity pays all pair reservations. Total hit counts in each group are $O(\sqrt\ell)$, so the singleton placements fit too. The [physical-slot audit](../padded-triples/review.md#independence-across-slots-and-channels) checks the factorial-moment argument for the resulting large fields through degree three.

Each small physical field has probability below $K/\ell$ and is drawn independently of every other field in the construction. Conditioned on large partner positions, the number of joint hits with one such field type is binomial on at most $2M\sqrt\ell$ slots. Its first and second moments are $O(\ell^{-1/2})$. A small-small pair has at most $K^2/\ell$ expected hits and the same order of second moment. Summing over the fixed number of groups gives these bounds for the absolute additional output and its square. The large-only output is bounded in every realization, controlling the cross term with the small output. The omitted mean is $O(\ell^{-1/2})$. The second moment of adjacent integer rounding is Lipschitz on the full bounded range of partial targets, including points outside $[-1,1]$. At the full target this moment equals $|t|$. The argument preserves exact independence through order three because every small field is an independent extension.

The [independent check](check.py) starts from $A=(1,1,1)$, private first rows $(1,1),(0,-1),(0,0)$ and private second column $(0,0,1/2)^\top$. Rotate the first input so the first two channels contribute $c+s$ and $-s$ to one cell, with $c^2+s^2=1$. On the small side the retained target is **above one**, while the true target $c$ is below one. Six exact cases take $s\sqrt{\ell}$ just below or above 256, with three widths. Integrating 1,024 or 4,096 count vectors gives positive scaled excesses below 512 throughout. Their constants differ across the cutoff. The calculation checks both the slot and the pair-hit capacities. [Transcript](check.txt)

## What the OP4 controls establish

I checked the [guide audit](../op4-guide/review.md) at [manifest](../op4-guide/SHA256SUMS) SHA-256 7db5b2eb74b3b4a2136c5a1c2766005059d2c9927566a3f31d1b52b5c3d27bf9 against the [revised guide](../../reports/op4.md) at 6cd5dcb8f74dd878a65691e385a21477fcd2fdc9e9e82b5ea576b061362dcf72.

* **Fixed axes and paid modes give different answers.** For unit lines at $\pi/4$ a fixed basis has folded distance at least $\pi/8$ from one line and pays at least $\sqrt{1+1/\sqrt2}-1$ there. Two equally likely alignments give $(\sqrt2-1)/2$ per task. On the [four-plane family](../../axes/weighted-global/README.md), row equality groups every row that projects onto a first-task line by the two priced amplitudes and ordinary angle. The sum of those row masses counts whole rows, yielding whole-plane *costs* even when the basis mixes planes. Explicit multiplication of the mixed basis gives $(E_2,E_1)=(18/65,9/25)$. Exhausting the sixteen whole-plane assignments gives three contacts at price $3/2$ and excludes $(23/130,51/100)$. The separate split-plane formula also requires its activity, simplicity, distinct-price and small-angle hypotheses. [Split-plane proof](../../axes/flag-k/deterministic.md)
* **The two preinstalled designs may need to change with the ceiling.** A fixed pair attaining both extreme budgets on those four planes must contain a mode at $(0,629/650)$ and one at $(233/325,0)$. At each endpoint its zero coordinate forces every used mode to attain that coordinate. Fixed-orientation integer bounds put all mixtures above the chord between the two modes. At second excess $1/13$ the chord costs $5032/5825$, exceeding the true $33/50$ by $95/466$. Mode-conditional independence is also material. Alternately aligning $e_1$ and $(3,4)^\top/5$ puts the two private second-coordinate hits in disjoint modes. Their unconditional joint probability is zero although the product of their marginal probabilities is $4/25$.
* **The private-space obstruction uses minimum weight rank.** In the two-triangle hyperplane, ternary second coordinates at 23 and 24 obey $v_{23}+3v_{24}=0\bmod128$ and must both vanish. For an edge witness the right side becomes $-\lambda_j$, forcing column 24 of the incidence correction to be $(-1,1,0,0,0)^\top$. At rank 14 this excludes even the list with private rank completion omitted. At weight rank 15 five private-only rows supported on the second task complete the same hyperplane to rank 19. The identity weight with five zero columns gives the target at width 20 under independent rounding. The second guide control on the negative six-cycle follows because one row must disagree with one of two different independent input signs. Minimizing over row signs gives second floors $1/2$ for independent input signs and zero for fair scalar marginals. [Private-space proof](../../axes/threewise-source/README.md) · [Cycle assumptions](../../coupling/relaxation.md)
* **The reported sizes survive replay.** At width 14 the contradiction coefficients are $501/8,430/7,52$, all below 64, giving the lower excess $1/8192$. Rational enclosures of the four contrast lengths give upper excess below $0.008130$. The seven archived row receipts total 784,791 points and 208,710,996 fresh pairs. Removing duplicated tile work still exceeds the original allowance in every continuation. The two bank payloads, penalty extrema, 119 and 168 relative-test passes, 168 passing brackets per rule and 83,668,608 bits each agree with the receipts. These are archive checks. The deterministic vector code assumes a joint encoder on the full product source, the rotation table fixes the joint list of eigenvalue pairs and the two coset senders know the instance and have independent streams of fine-cell dither. [Finite gap](../../axes/dependence-gap/README.md) · [Vector decoder](../../cover/decoder.md) · [Paid axes](../../axes/paid.md) · [Coset contract](../../lattices/menus.md)

The result gives a width-limit converse and matching construction for this conditional scalar encoder. A fixed padded width can have a strict gap even with the mode bit. On the original rank-14 incidence source, padding preserves both exterior ranks and each used mode at the second floor must reach that floor itself. The [rank obstruction](../../axes/dependence/README.md) then leaves a positive first gap at each finite width. Its decay rate with width is a further question. The [wider OP4 criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) also asks for priced-codebook geometry, clipping and reuse.

## Reproduction

Run from the repository root with Python 3.11.15. The local proof and archive checks below reproduce the pinned transcripts byte for byte.

~~~sh
set -eo pipefail
x=artifacts/tc-followup
d="$x/reviews/mode-width"
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$d/check.py" | cmp - "$d/check.txt"
for name in axes/mode-width reviews/op4-guide axes/weighted-global reviews/weighted-global \
  axes/threewise-source reviews/threewise-source axes/dependence-gap reviews/dependence-gap \
  axes/padded-triples reviews/padded-triples axes/dependence reviews/independence \
  reviews/rank-endpoint reviews/slope-check
do
  p="$x/$name"
  shasum -a 256 -c "$p/inputs.sha256"
  (cd "$p" && shasum -a 256 -c SHA256SUMS)
  python3.11 -B "$p/check.py" | cmp - "$p/check.txt"
done
~~~
