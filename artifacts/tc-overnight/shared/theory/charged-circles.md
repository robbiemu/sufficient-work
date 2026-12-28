# A sharp finite-bit converse for two products on circles

One can account for **every message bit**, give a nonzero worst-case distortion, and quantify the cost of sharing a weight index. The key quantity is the **integer number of shared choices** that survive the other product's distortion limit. This solves a structured vector-quantization model of [Sao et al., Open Problem 4](https://arxiv.org/html/2609.05641v1#S10). It requires no free instance-dependent axes or per-message scale. It gives a minimax guarantee over a specified population. The [per-instance law](#once-the-books-have-been-chosen) and the [calibration experiment](../../plans/shared.md) answer different questions.

## Source and decoder

Two channels carry unit vectors $c_t=A b_t$, each in a known two-dimensional plane $P_t$ with a public orthonormal basis. The pair may range independently over the two entire circles. Sine and cosine features of two independent angles have this form. No approximate low-rank premise is needed. The check is exact plane membership and unit norm. For the construction using a change of basis, $A$ is square and invertible. Every target pair is possible for each such $A$.

A joint encoder sees both inputs and the weight. It sends one common weight index $s$ among $M$ choices, and one index each among $m,n$ private words. All three counts are positive integer field capacities. Duplicate labels are allowed, including coincident zero-radius words. The decoder forms $U_s v_{1i}$ and $U_s v_{2j}$ using the **same** $U_s$. Under separate fixed fields this costs

$$
 \lceil\log_2 M\rceil+\lceil\log_2 m\rceil+\lceil\log_2 n\rceil
$$

bits. Unused field values are unavailable. Books and policies are preinstalled. Outputs lie in the respective planes with radii in prescribed nonempty compact sets $\mathcal R_t\subseteq[0,\infty)$, for example a fixed grid or a cap $[0,R_t]$. Each word has one fixed radius once designed. There is no extra radius index. Loss is squared Euclidean distance.

First allow each private book to depend on the common index. Equivalently, each mode specifies two output lists. Indeed for any preinstalled invertible $U_s$ take $v_{ti}=U_s^{-1}z_{ti}$ for the desired output $z_{ti}$ in that mode. The product-preserving inner transform $G=A^{-1}U_s$ gives $AG=U_s$, $G^{-1}b_t=U_s^{-1}c_t$. The weight quantizer fixes its codewords. The input encoder uses nearest reconstruction in the $U_s^\top U_s$ metric. This can only improve any supplied pair of private choices. Any minimizing tie rule works.

**Stronger implementation.** When the two planes are orthogonal, $k\ge4$, the optimal construction below uses identical private books across modes, and only a finite list of block-orthogonal $U_s$. Each block rotates one regular polygon, independently of the other. The right-factor metric is ordinary Euclidean. The planes and matrices are fixed beforehand. Nothing real-valued is transmitted. This special case keeps the private maps fixed across all values of the shared factor. The converse even allows mode-dependent books.

## Sharp law for every budget

For an angular tolerance $0\le x\le\pi$ define

$$
 J_t(x)=\min_{r\in\mathcal R_t} (1+r^2-2r\cos x).
$$

This function is continuous and nondecreasing. For radius 1 it is $2-2\cos x$. With an amplitude cap the minimizing $r$ is $\min(R_t,\max(0,\cos x))$. For a finite radius grid it is a nearest grid point to $\cos x$. These formulas include overload when the required radius lies beyond a cap.

**Theorem.** Design a code for a given budget $B$. Require loss on task 2 at most $B$ for **every** target pair and minimize worst-case loss on task 1. If $B<J_2(0)$ the demand is impossible. Otherwise let
$$
 x_2=\max\{x\in[0,\pi]:J_2(x)\le B\},\quad
 h=\min(1,n x_2/\pi),\qquad K=\lfloor M h\rfloor .
$$
If $K=0$ the demand is also impossible. For $K\ge1$ put
$$
 q=\lceil 1/h\rceil,\qquad
 g_*=\max\{1/K,\ q/M\}.
$$
Then the least worst-case loss is exactly
$$
 \boxed{J_1(\pi g_*/m).}
$$
The books may be designed for the budget. No single code's optimality for all budgets is assumed. A zero decoded output covers its whole circle at loss 1. For unrestricted radii the optimal value at an angle $x$ is $\sin^2 x$ up to $\pi/2$ and 1 thereafter.

### Lower bound

Normalize a circle to a full turn of length one. At tolerance $D_t$ a single word covers at most an arc of fractional length $x_t/\pi$ where $x_t$ is the largest angle allowed by $J_t$. This follows from the cosine rule, also for a zero word. In one mode the union of the first arcs has measure at most $g=\min(1,m x_1/\pi)$ and the union of the second arcs at most $h$. Every admissible pair in that mode lies in their Cartesian product.

By averaging, some second direction is covered in at most $\lfloor M h\rfloor$ modes. With that direction fixed the entire first circle must still be covered. Hence $K g\ge1$. In particular $K=0$ is impossible even if every mode has a codeword exactly on some second target. In the reverse direction $\lfloor M g\rfloor h\ge1$, so $M g\ge q$. Thus $g\ge g_*$ and $D_1\ge J_1(\pi g_*/m)$. The area bound $Mgh\ge1$ alone misses the floors.

### Attaining cover

Use a regular $m$-gon and $n$-gon in each mode, including the one-vertex case. In the first choose a common radius attaining $J_1(\pi g_*/m)$, and in the second one attaining $J_2(\pi h/n)$. If the normalized first phase is $u$, a polygon at phases $(a+i)/m$, $0\le i<m$, covers at least the condition that $mu\bmod1$ is within $g_*/2$ of $a$ on the unit circle. Use $nv\bmod1$ and $h/2$ in the second. It suffices to cover this unit torus by $M$ rectangles of widths $g_*,h$, centered at $(a,b)$.

* If $Kq\le M$, use a $K$ by $q$ regular grid. The widths cover the spacings. Extra modes can be unused.
* Otherwise, use the $M$ centers
$$
 (a_j,b_j)=(qj/M\bmod1,\ j/M),\qquad 0\le j<M .
$$
Any second coordinate is covered by at least $K$ consecutive cyclic indices. Among them take $p=\lceil M/q\rceil\le K$ consecutive indices. Their first centers are equally stepped by $q/M$ on a lift. The first $p-1$ steps have total length below one turn, and the remaining circular gap is at most $q/M$. Therefore intervals of width $q/M=g_*$ cover every first coordinate.

Closed end intervals give inclusive budgets, also when a point lies on a boundary. Mapping the centers back to polygon rotations gives the code. This proves both the lower bound and its attainment. ∎

**Finite specification of the design.** The [independent review](../../reviews/circles/review.md) observes that one may use $h_0=\max(K/M,1/q)\le h$ instead of $h$ for the second radius and the lookup. This leaves $\lfloor M h_0\rfloor=K$ and $\lceil 1/h_0\rceil=q$ unchanged. The resulting rotations use rational turns. Their sine and cosine have algebraic descriptions. This also applies to the chosen radii for rational caps and finite rational radius grids. A general compact radius set or arbitrary public basis may need a separate specification.

## Five bits, no real side information

Use $M=8$, $m=n=2$, $\mathcal R_1=\mathcal R_2=\{1\}$, with the two coordinate planes in $\mathbb R^4$. The fixed private books are $\{\pm e_1\}$ and $\{\pm e_3\}$. Let the eight weights be block rotations by $3j/16$ and $j/16$ **turns**, $0\le j<8$. With
$$
 B=2-2\cos(3\pi/16)\simeq0.33706
$$
one gets $h=3/8$, $K=q=3$, $g_*=3/8$. The sharp first loss is $B$. The area bound would need only $g\ge1/3$, which is too low. Decreasing the second budget even slightly drops $K$ to 2, making the best first loss $2-\sqrt2$. Below $2-2\cos(\pi/16)$ there is no feasible code.

For the symmetric maximum of the two unit-radius losses this example also matches the **unrestricted 32-word joint code** in the stated output model. Set $M=32,m=n=1$ in the converse. At that same $B$, $h=3/16$, $K=q=6$ and $g_*=3/16$. No 32 decoded pairs can strictly improve the maximum. Two independent fixed-field encoders with a total of five bits have at most four words in one field, hence worst loss at least $2-\sqrt2$, attainable with regular polygons. Sending the shared index separately for both products instead would use eight bits and permit two different weight choices. That would change the model.

If radii up to 1 are allowed, use the single fixed radius $\cos(3\pi/16)$ on both polygons. The analogous sharp symmetric value becomes $\sin^2(3\pi/16)$. No real number changes per message. If a radius cap drops below this choice, clipping enters through $J_t$.

**A boundary on information.** If the shared weight index is required to depend only on $A$, fix one $A$ and let its two input vectors vary over the full population. There is just one usable mode, irrespective of the size of the weight book. The law applies with $M=1$. In the five-bit unit example each two-word field then has worst loss at least 2. The new guarantee needs joint offline encoding. It gives no bound of that quality for a static weight selected before unseen requests arrive.

## Once the books have been chosen

On a fixed pair and any fixed finite books, take the two independent nearest losses in each mode. A mode with task-2 loss above budget cannot work, and among the remaining modes the smallest first loss is an attained lower bound. Keeping nondominated pairs gives all breakpoints. This step costs $O(M(m+n))$ distance evaluations and $O(M\log M)$ sorting. No test-time continuum search is needed.

For the designed circles the encoder can locate the covering mode directly using circular order and integer rounding. In the grid case round both compressed phases to the nearest grid centers. In the second construction find the leftmost integer index in a lifted interval $M[nv-h/2,nv+h/2]$ after reducing $nv$ modulo one. Use the first $p$ indices from there and round the first phase to their stepped centers, also testing both ends across the wrap. Reduce the chosen integer modulo $M$. Then round to the two nearest polygon vertices. This uses boundedly many phase operations with exact comparisons in a real arithmetic model. Direct checking of the two losses certifies the choice. At a floating boundary one needs exact or enclosing arithmetic, or a verified list search.

Charge forming the two products, checking the public plane and norm premises, and any setup. Direct multiplication of two $k$-vectors by dense $A$ takes $O(k^2)$ arithmetic. Explicitly forming $G$ can cost $O(k^3)$ but is unnecessary for output-metric selection. In the four-dimensional implementation the mode table holds $M$ pairs of rotations, the private lists hold $m+n$ words, and both products still have to be reconstructed. The bit count excludes public book storage and encoder work. The loss bound implies no runtime gain.

[Exact circular coverage checks](check_circles.py) use rational turn fractions and compare both construction branches, the step immediately below each feasible threshold, and the five-bit comparison. The proof uses no lattice decoder or Gaussian source model.
