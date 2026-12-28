# Two-budget Gram relaxation on signed cycles

**Supports the mixed-cycle and cactus laws.** This internal Codex review checks the [cycle note](../../coupling/relaxation.md) at `cf7aa3bad4b7` under the [fixed scalar contract](../../coupling/README.md#contract-and-general-reduction). Both the $(1-b)_+$ law and the displayed Gram formula require both tasks on the negative cycle. On a cactus the sum of block upper sets is the upward closure of the attainable pairs. The frontier takes the least first coordinate at each feasible second ceiling.

## Four signs and the rate

Write the four rounded entries in order as $a_1,a_2,d_1,d_2\in\{0,1\}$. Direct multiplication gives the target rows $(-1,1),(-1,-2)$ and errors $(a_1-d_1,a_1-d_2),(a_2-d_1,1-a_2-d_2)$. Complementing all four bits negates all errors. The [independent enumeration](check.py) gets four draws each at $(0,1),(1,0),(1,2),(2,1)$. Pairing each draw with its complement preserves the losses and makes every bit fair. Mixing the two lower pairs gives $D_1^*(b)=(1-b)_+$ for second ceiling $b\ge0$. This also obeys the prescribed law in the [exact transport model](../../../tc-overnight/shared/theory/shared-correlated.md) since each input has a single fair bit.

The shared weight and both columns cost $2(6+6)=24$ bits. The separate four-bit design preinstalls the positions, eight frozen values and two-point alphabets. A plain $2n$-cycle in the general construction has $m=n,k=2n$ and costs $8n^2$ bits including zeros.

The Gram loss on edge $ij$ is $(1-M_{ij}\langle x_i,y_j\rangle)/2$. The actual signs and the constant function give a feasible Gram in $L^2$. Conversely the vector candidate can take a common orthogonal constant. For the compact example orthogonal unit $x_1,x_2$ and $y_{1,2}=(x_1\pm x_2)/\sqrt2$ give sum $2-\sqrt2<1$, ruling out a sign law.

## An independent certificate at every ceiling

Undo the signs of a negative cycle along a walk so $u_N=-u_0$ and edge losses are $(1-\langle u_{i-1},u_i\rangle)/2$. For $0<h<\pi$ put
$$
 F_h(x,y)=\cot h\,(\|x\|^2+\|y\|^2)-2\langle x,y\rangle/\sin h .
$$
For positive $h,k$ with $h+k<\pi$, completing the square gives
$$
 F_h(x,y)+F_k(y,z)-F_{h+k}(x,z)=
 \frac{\sin(h+k)}{\sin h\sin k}
 \left\|y-\frac{x\sin k+z\sin h}{\sin(h+k)}\right\|^2 .
$$
For increments $h_i>0$ summing to $\pi$, merge until two remain. Their sum is $F_h(x,y)+F_{\pi-h}(y,-x)=0$. Thus the initial sum is nonnegative in every dimension.

Choose $\alpha=(\pi-\theta)/p$ on task one and $\beta=\theta/q$ on task two, with $0<\theta<\pi$. For unit vectors the inequality becomes
$$
 \frac{D_1-p\sin^2(\alpha/2)}{\sin\alpha}+
 \frac{D_2-q\sin^2(\beta/2)}{\sin\beta}\ge0.
$$
Following those turns along a semicircle attains both reference values. The second increases continuously from zero to $q\sin^2(\pi/(2q))$. Inverting it gives the displayed budget formula. At zero ceiling take $\theta\downarrow0$ in the first-loss bound with $D_2=0$. At or above the upper threshold the end construction gives zero first loss. Negative ceilings are infeasible.

With all increments $\pi/N$, the same certificate gives the Gram minimum sum $N\sin^2(\pi/(2N))\le\pi^2/(4N)$. Every real sign draw violates at least one edge by parity. Flipping one requested sign makes propagation consistent, so the minimum is one. Hence the ratio grows without bound. On mixed cycles the violation can be assigned to either task before symmetrizing and mixing. On a monochrome cycle put the whole minimum in its own task. With task one alone the actual first optimum is one for all $b\ge0$. With task two alone it is zero for $b\ge1$ and infeasible below one.

## Gluing and a boundary

Root the tree of blocks and articulation vertices in each component. Each new block has at most one assigned vertex. Rotate its planar realization to match that vector. Bridges and balanced cycles can propagate signed copies at zero loss. Restricting a global Gram gives the reverse inclusion for the sum of the block upper sets. A prescribed joint input law can tie otherwise separate blocks together.

The [exact replay](check.txt) certifies Gram pairs $(1/5,2/5)$ for the square, $(1/25,2/5)$ for a six-cycle with $(p,q)=(2,4)$ and $(2/25,4/5)$ for two such cycles sharing one row with an added bridge. For a candidate signed dot $c_e$, edge sign $s_e$ and price $w_e$, insert $w_e\begin{pmatrix}c_e&-s_e\\-s_e&c_e\end{pmatrix}$ on that edge. The sum is positive semidefinite by rational elimination. Its inner product with any competing Gram is four times the priced loss excess. Both prices are positive, certifying optimality at the indicated ceilings.

Edge sharing breaks this accounting. Take $M$ with rows $(-1,1,1),(1,1,1)$. Both negative squares use the unique negative edge. Giving all vertices the same fair sign costs one in total, below the sum of the two Gram minima $4-2\sqrt2$. A next question is which constraints suffice when cycles meet in more than one vertex.

This covers fixed coordinates, scalar marginals and expected product losses. The [GaugeFloors criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) remains open for general couplings, transforms, clipping and other code geometries. This check used local arguments and Python 3.11.15. External papers were outside its scope.

~~~sh
set -e
set -o pipefail
D=artifacts/tc-followup/reviews/gram-relaxation
C=artifacts/tc-followup/coupling
shasum -a 256 -c "$D/inputs.sha256"
python3.11 -B "$C/check.py" | cmp - "$C/check.txt"
python3.11 -B "$D/check.py" | cmp - "$D/check.txt"
(cd "$D" && shasum -a 256 -c SHA256SUMS)
~~~
