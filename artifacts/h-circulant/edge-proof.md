# An exactly orthogonal example at width 128

Replacing the sign matrix on the [original planted triples](transfer.md#a-finite-failure-of-transfer) with its polar factor caused large errors. Here we keep that polar factor and ask which **new inputs** give a robust sign test. The answer includes ordinary graph edges, so a spanning forest suffices for calibration. The graph was chosen by inspecting the quantizer on all local signs. It is an engineered input class. Only the labels are hidden.

## The sign test

Use $d=128$ and the [same sign circulant](layer.md#the-width-128-calculation) $C=A/\sqrt d$, with $A$ the raw sign matrix. Set
$$
 P=C(C^\top C)^{-1/2},\qquad V=\sqrt d\,P,\qquad q=\operatorname{sign}(V_{:,0}).
$$
Use $PD_s$ on **both** operands. Orthogonality preserves their dot product before quantization. Use the [W1A4 policy](layer.md#a-one-bit-weight-and-a-four-bit-activation) and weight $e_0$. A global reversal has no effect, so fix $s_0=1$. Write
$$
 x=e_0+k e_i+(32-k)\tau e_j,\qquad
 1\le i<j\le127,\quad k\in\{16,18,20,22,24\},\quad \tau=\pm1 .
$$
The reference output is one. Write $a=s_i$, $b=\tau s_j$, $z=V_{:,0}+akV_{:,i}+b(32-k)V_{:,j}$, and $H=\|z\|_\infty$. With nearest-even rounding and clipping to $[-7,7]$, put
$$
 n=q^\top\operatorname{clip}\left(\operatorname{round}\frac{70z}{9H}\right),\qquad
 \widehat y=9Hn/(70d).
$$
Indeed the weight uses levels $\pm1/\sqrt d$, and the activation step is $9H/(70\sqrt d)$. The error is $(\widehat y-1)^2$.

For each pair keep the first $k$ in increasing order for which the error is **below $1/200$ for both $a=b$ choices** and **above $1/50$ for both $a\ne b$ choices**. Discard pairs with no such $k$. The [integer check](edge_proof.py) gives exactly 407 edges. Thus a 1% squared relative error limit is equivalent on these inputs to the single equation $s_i s_j=\tau$.

**Every real normalized sign Hadamard of order 128 predicts zero for every mask.** This includes Sylvester–Walsh. Multiply each raw row by its column-zero sign. The activation codes change by the same sign by oddness, so the dot product with the transformed binary weight stays unchanged. The new first column is constant. Columns $i,j$ now have zero means and zero product mean by orthogonality. Hence they give four equally frequent sign patterns even after multiplication by $a,b$. The raw peak is 33. For $k=16+2r$, $0\le r\le4$, the four values $33,-31,1+4r,1-4r$ give codes $7,-7,r,-r$ at step $297/70$. Their sum vanishes, so the squared relative error is one.

This separation occurs even though the inputs have only three nonzeros and both transforms readily meet the peak benchmark. Indeed $\|x\|_1\le\sqrt3\|x\|_2$, and the entry check below gives $\max|V_{ij}|<1.35$, with $1.35\sqrt3<\sqrt{2\ln(4d)}$.

## The split

Traverse the accepted pairs in lexicographic order, keeping an edge for calibration if it joins two previously disconnected components. These 123 edges form a spanning forest. The remaining 284 edges are held out. For hidden signs $h_i$, let $\tau=h_i h_j$. Propagate signs along the calibration edges from arbitrary roots. Every held-out equation follows by multiplying the labels along its unique forest path. This works for **all** hidden masks. No evaluation labels enter the propagation.

The first held-out edge is $(4,77,16)$. Its calibration path is $4,49,1,77$. Multiplying the three labels cancels both internal signs. The output depends slightly on the orientation even for the correct product.

| $(a,b)$ | Raw peak $H$ | Integer dot $n$ | Squared relative error |
| --- | ---: | ---: | ---: |
| $(+,+)$ | 39.79780 | 25 | 0.000000376 |
| $(-,-)$ | 38.30961 | 25 | 0.00144280 |
| $(+,-)$ | 37.82305 | 31 | 0.03159472 |
| $(-,+)$ | 40.10072 | 21 | 0.02375464 |

Changing just this held-out label while retaining its three calibration labels makes the four equations inconsistent. Every mask then has at least one severe output among the four. The held-out graph alone has forest size 114. Its equations have binary rank 114 because edge labels on a forest can be assigned freely and the paths determine the others. Thus a uniform random mask passes every held-out row with probability $2^{-114}$ for fixed consistent labels. Any list of $r$ masks independent of uniform hidden signs succeeds with probability at most $r2^{-114}$ by a union bound. This assertion concerns perfect coverage, separately from timing.

## Certifying irrational entries with integers

Run `python3 -B artifacts/h-circulant/edge_proof.py` with the standard library. The script uses only integers in the certificate. It constructs an approximate inverse square root $B$ on the grid $1/D$, $D=2^{64}$, by twelve rounded iterations starting at the identity with update $B(3I-C^\top C B^2)/2$. Convolution on integer first columns performs the matrix products. The following checks suffice independently of convergence of the iteration.

1. $B$ is real symmetric, and the absolute column sum of $(B-I)^2$ is below one. All columns of this circulant have the same absolute sum. Thus $\|B-I\|_{2\to2}<1$ and $B$ is positive definite.
2. Write $U=AB$. Since $B$ commutes with $C^\top C$, $U/\sqrt d$ has the same polar factor as $C$. Let $\rho$ be the absolute column sum of $U^\top U/d-I$. Its operator norm is at most $\rho$. Every singular value $t$ of $U/\sqrt d$ has $|t-1|\le |t^2-1|\le\rho$. The entry error in $U$ relative to $V$ is at most $\sqrt d\,\rho$. The code rounds $12D\rho$ up to 388 and checks signs and the $1.35$ upper bound with this margin.
3. In integer units $D$, each raw coordinate and the peak have error at most $r=33\cdot388$. Each positive rounding boundary compares $140|z_l|$ with $9(2c+1)H$ for $0\le c\le6$. The comparison error is at most $(140+9\cdot13)r=257r$. The script checks the adjacent boundaries of the reported magnitude, with only a lower boundary needed for magnitude seven. A certified nonzero magnitude also fixes the sign. Thus the dot $n$ is exact.
4. With integer peak estimate $H_D$, the absolute numerator of $\widehat y-1$ at denominator $70dD$ is within $9|n|r$ of $|9n H_D-70dD|$. Squaring the nonnegative interval endpoints and cross-multiplying certifies each needed strict inequality. A witness to failure suffices to skip the remaining orientations for a rejected $k$. A successful $k$ requires all four checks.

The digest covers the ordered triples written as decimal `i,j,k` plus a newline each. This certifies the entire input-class rule. The [timing experiment](edges.md) uses floating point and measures a single labeled bank. Its setup and decision checks are separate.

## Dense perturbations

The sign test at the 1% severe threshold also holds on full-dimensional neighborhoods. Keep one common weight $e_0+f$ with $\|f\|_1\le 2^{-10}$ and replace each activation by $x+g$ with $\|g\|_1\le h$, allowing different perturbations per row. Use $h=2^{-20}$ for the entire graph. A larger $h=2^{-10}$ works for a certified subset of 254 edges with a new forest of size 123 and 131 remaining edges.

To see this, the integer check certifies $\min |V_{ij}|>0.65$ and $\max |V_{ij}|<1.35$. Thus every mask retains the weight codes. For each of the four orientations, the function `robust_edges` increases the activation enclosure radius from $33\cdot388$ to
$$
 33\cdot388 + 1.35 D h .
$$
It checks the nearest boundary to every raw absolute coordinate against $257$ times this radius. The nearest positive odd multiple of $9H_D$ to $140|z_D|$ among the seven thresholds has multiplier $\min(13,2\lfloor70|z_D|/(9H_D)\rfloor+1)$. This test keeps all 407 edges for the first radius and certifies the indicated subset at the second. For sign Hadamards, even the larger perturbation stays inside the code boundaries by the four-pattern calculation, whose smallest unperturbed distance to a half step in code units is $7/198$. Indeed $257h<2\cdot297\cdot7/198$.

The codes stay fixed while the polar peak changes by at most $1.35h$. Thus the prediction changes by at most $1.215h$ since $|n|\le7d$. The reference changes by at most $b=h+(24+h)/1024$. At $h\le2^{-10}$,
$$
 \sqrt{1/200}+1.215h+b < (1-b)/10,\qquad
 \sqrt{1/50}-1.215h-b > (1+b)/10 .
$$
The 1% classification therefore survives, and the Hadamard prediction remains zero. For perturbed inputs recover the three indices by keeping magnitudes greater than $1/2$, then read the sign at $j$ as before. The measured run used the unperturbed graph. Its precise scores and timings do not extend by this proof.

The larger radius cannot cover all 407 edges. On held-out edge $(78,123,18)$ use $\tau=s_0=1$, $s_{78}=s_{123}=-1$, $f=0$ and $g=e_0/1024$. This agreeing mask exceeds the 1% severe threshold. The last regression scales the input by 1024, so the raw integer coefficients are $1025,-18432,-14336$ and the reference is 1025. This suffices to refute uniform coverage by that radius. The subset of 254 is a sufficient family with no maximality claim.

## Lean boundary

[`WalshSigns.Circulant.hadamard_edge_zero`](../../lean/WalshSigns/Research/CirculantLayer.lean) takes three pairwise orthogonal raw sign columns on a nonempty finite row set. The mask signs and label are absorbed into the columns. It proves the peak 33 and zero integer dot with the project's rational INT4 codes for every $0\le r\le4$. Dequantization multiplies the zero by $9H/(70d)$. The polar enclosure, classification, perturbations and timing rely on the separate arguments above and the [replay](verification.md).
