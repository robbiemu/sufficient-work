# What one failed product can reveal

This is a project verification of §§1–3 of ChatGPT 6.3 Pro's [supplied review](../../records/26ba8d24-c1bc-4b06-9195-07695e2f8237.md) following the [three open sketches](../hs-cube/questions.md). The missing-row test, the quantitative translation bound, the expected-kernel method, the periodic score test and the grid obstruction below are from that review. The separate [grid note](grid.md) treats §4 and a change in its hypotheses.

Let $A$ be a raw sign Hadamard of order $n=2^k$ and $H=A/\sqrt n$. Throughout the first two parts count polylogarithmically many products by $A,A^\top$ on polynomially bounded integer vectors separately from $\widetilde O(n)$ other work, including scalar probes. Use exact-real operations for real weights. Dephasing uses an anchor row and column. Undo its signs on the final answer.

## Translations without a high moment

Let $D$ be the group of binary translations of the set of dephased rows. There is a deterministic sign word $x$ with
$$
 \|Ax\|_\infty\le\max\{n/|D|,c_k\sqrt n\},\qquad
 c_k=1\text{ for even }k,\quad c_k=\sqrt2\text{ for odd }k.
$$
At even width and $|D|\ge\sqrt n$ every output of $Hx$ has absolute value one, by conservation of squared length. This handles both opposite scoring halves for this full flat input. At arbitrary $D$, rescaling gives a point of squared length at least $\min(|D|^2,n/c_k^2)$ with input and normalized output peaks at most one. The transpose gives a second point by taking its normalized image as input. Such an image need not be a sign word.

Use the [singleton and slice construction](../hs-cube/questions.md#can-a-violation-expose-a-false-translation). In brief, at most $k$ splitting columns isolate a singleton label $z$ by always following the smaller part. The label histogram has period group $G$ containing the projected $D$, injective since a translation fixing the singleton is zero. For $g\in G$ let $r(g)$ be the unique row labelled $z+g$. Write $P=|G|$, $Q=n/P$. Any linear retraction of the label space onto $G$ partitions the shifted labels into slices $S_b$ of size $Q$ by histogram invariance. Recompute after each cut.

Write $(-1)^{h_y(g)}=A_{r(g),y}A_{r(0),y}$. A true translation $d$ sends $S_b$ to $S_{b+d}$, multiplying column $y$ by $(-1)^{h_y(d)}$, and $h_y(g+d)+h_y(g)=h_y(d)$. Guess a character $\chi_b(y)=(-1)^{\lambda_y(b)}$ from values on a basis of $G$. A prediction on a genuine $d$ can be wrong until the column has been checked. Read **all columns involved in each witness** in full. A nonlinear $h_y$ cuts $G$ to its proper subgroup of constant derivatives containing $D$ (absolute sign autocorrelation $P$). Otherwise the checked characters are valid. If the classes of equal $\lambda_y$ differ in size, their Walsh histogram gives $b\ne0$ with $\sum_y\chi_b(y)\ne0$. Orthogonality of $r(0)$ and $r(b)$ reveals a disagreement and hence a nonlinear column.

With equal class sizes assign classes to rows in $S_0$. If $P<Q$ use different rows. Otherwise split the character coordinates of $\lambda_y$ **linearly** as $(h,j)$ with $P/Q$ possibilities for $h$ and $Q$ for $j$. Give each $j$ a different row $i_j$ and use the sign $\sigma_h$ of a sum of consecutive disjoint bit products on $h$. For $P<Q$ take $\sigma=1$. Copy the assigned row on each class, multiplied by that sign. Compute $Ax$ and return if its peak is at most
$$
 L(P)=Q \ (P<Q),\qquad L(P)=Q\,2^{\lceil(\log_2(P/Q))/2\rceil}=c_k\sqrt n \ (P\ge Q).
$$

On failure choose a violating row $i\in S_a$ and set $t_y=A_{iy}\chi_a(y)$. The response $At$ tests occurrence in $S_0$ by equality to $n$.

* **Missing.** Find a set $Y$ of $O(\log n)$ columns where no row of $S_0$ agrees throughout with $t$. At most four candidates have correlation above $n/2$ by Parseval. With at least eight left, at least half disagree on at least $n/4$ positions. A transpose product on the remaining indicator therefore finds a column eliminating at least an eighth. Finish fewer than eight by direct reads. Check the columns. If all are linear, count rows in each $S_b$ agreeing with $t$ on $Y$ after multiplying by $\chi_b$. This count is invariant under $D$, zero at 0 and positive at $a$. Cut to its periods.
* **Present.** Suppose $t=A_{i'}$. In a class $c$ form $B=A[S_0,c]$. If all $(BB^\top)_{i',i_j}=Q1_{i'=i_j}$, the predicted response has peak at most $L(P)$. For $P<Q$ at most one class contributes. For $P\ge Q$ the $h$-sum is a Walsh sum of paired-bit signs times $Q$, with a factor two for a leftover bit. Reading $i'$ finds a violating class using the already copied signs. Locally set $w=B^\top e_{i'}$ and $u=Bw-Qe_{i'}$. Then $u\ne0$, $u_{i'}=0$ and $w^\top B^\top u=\|u\|^2$. A nonzero entry $y$ of $B^\top u=(B^\top B-QI)w$ yields a distinct column $y'$ with nonzero inner product in this block. Use restricted products by zero extension, reading column $y$ and multiplying its restriction by the transpose to locate $y'$. Inputs have magnitude at most $O(n)$ even when $Q^2>n$. Check the two columns. If both are linear, their common character cancels in the pair product. Its sum on $S_b$ is invariant under $D$, nonzero at 0 and sums to zero over $b$. Cut to its periods.

All period tests use Walsh autocorrelations on at most $n$ points. The character bits on a basis cost at most $k$ rows, with other characters evaluated only as needed. At most $k$ strict cuts occur. Since $P\ge |D|$, success proves the bound.

The old $2\sqrt n$ strict trigger for $P\ge Q$ also works. In the equal-moment branch $Q^{1/(2m)}\le\sqrt2$ for $m=\max(1,\lceil\log_2 Q\rceil)$, so the second peak exceeds $\sqrt{2n}$ and the same Gram argument applies. When moments differ, bisecting each argument of the multilinear difference isolates a nonzero tuple, even with repeated columns. Only the local powers need $O(\log^2 n)$ bits.

### A strict improvement at sixteen

Index rows by $u+4a$ and columns by $b+4v$ for two-bit words. Use exponent
$u\cdot b+a\cdot v+1_{a=3}1_{b=3}$.
The four columns $1,2,4,8$ give labels $(u,a)$ with singleton zero. The basis predicts ordinary Walsh characters. The first sign is $(-1)^{1_{b=3}+1_{v=3}}$. Its peak 8 is exactly the old trigger and twice the new limit. Row $(0,3)$ gives a missing translated row with signs $(-1)^{1_{b=3}}$. Column $(3,0)$ exposes the nonlinearity $1_{a=3}$, cutting to the four true $u$-translations. Assigning class $b$ to row $(0,b)$ now gives $(-1)^{b\cdot v+1_{b=3}}$ with output $4(-1)^{u\cdot a}$ by summing over $v$.

## Learning a phase by eliminating forms

Assume a known bijection to the $k$-bit column labels and an optional known base sign absorbed into $A$. Write $U$ for normalized Walsh, $q$ for a quadratic with $q(0)=0$ and alternating binary polar matrix $J$. Set $s_\xi=(-1)^{q(\xi)}$ and $x=U^\top s$. With $\widehat a_i$ the row Walsh sum divided by $n$,
$$
 (Hx)_i=\sum_\xi\widehat a_i(\xi)s_\xi,\qquad
 x^2=M1_C,\qquad
 M=|\ker J|,\quad C=\{z:z\cdot u=q(u)\text{ for all }u\in\ker J\}.
$$
Squares here are entrywise. Squaring the transform and grouping by differences kills every difference outside the radical. On the radical $q$ is linear, giving the coset indicator. Thus $\|x\|^2=n$.

Keep a space $\mathcal L$ of alternating forms. For a failed row impose agreement of $q$ with an affine function on its actual Fourier support. Use the upper-triangular representative and eliminate the $k+1$ auxiliary affine coefficients over the binary field. This costs $n\,\mathrm{poly}(k)$ by streaming elimination. The condition implies unit output magnitude by inversion. Failure at peak above one therefore cuts the dimension strictly. A product on the integer Walsh numerators of size at most $n$ tests every output.

To choose a form, minimize conditionally the expected radical size. On a linear space the expectation is
$$
 E(\mathcal L)=\sum_v 2^{-\operatorname{rank}(J\mapsto Jv\mid\mathcal L)} .
$$
On an affine restriction count zero for an inconsistent equation $Jv=0$ and use the rank of the direction space otherwise. Enumerating $n$ vectors and fixing basis coefficients one by one costs $\widetilde O(n)$. Before fixing coefficients the spaces always contain the final homogeneous space $\mathcal L_*$ for all rows, so the conditional choice gives $M\le E(\mathcal L_*)$. At most $\binom k2$ failures occur. Every success has all output magnitudes one by Parseval. Divide by $\sqrt M$ for length squared $n/M$ in the two boxes. A polylogarithmic expectation suffices. At even $k$ an expectation strictly below four forces a nonsingular choice since alternating ranks are even.

For example, if all supports lie in translates of one $d$-space, imposing zero polar pairing within it gives evaluation ranks $k-d$ at nonzero vectors in it and $k-1$ elsewhere. For two possible direction spaces of dimensions at most $k/2$ at even width, enlarge both to $k/2$ and split the ambient space into intersection, separate complements and a final complement. If the intersection has dimension $c$, the last part also has dimension $c$. The allowed pairings include all those with the last part and all between the two separate complements. Thus the evaluation ranks for nonzero vectors are $k-1$ with a nonzero last component, $c$ in the intersection, $k/2$ in just one space and $k-c-1$ in the remaining part of the sum (one shared scalar constraint). Their contributions are bounded respectively by $2,1,2,2$. Including zero gives $E\le8$. The learner does not need the two spaces as input.

### Periodic support and one specified score

For a flat live set $I$, take $V$ to be the span of the Fourier support of $1_I$. A stronger condition makes each row difference span $R_i$ enlarged by $V$ isotropic. For a point $\xi_i$ of the row support the functional $u\mapsto q(u)+\xi_i^\top Ju$ on $R_i+V$ agrees with $q$ on its intersection with $\ker J$. Extend both together to a character address $z_i\in C$. The phase on $\xi_i+R_i+V$ is a signed character at $z_i$. For $x_t(y)=x(y+t)$ frequency expansion hence gives
$$
 \big(H(1_I\odot x_t)\big)_i^2=1_I(z_i+t).
$$
Indeed a row frequency $\xi$ and indicator frequency $\nu$ acquire the factor $s_{\xi+\nu}(-1)^{t\cdot(\xi+\nu)}$. The sum factors into the shifted row value and shifted indicator, up to sign.

Learn the address on $V$ by the ratios of responses to $x$ times basis characters of $V$ to the response to $x$. Test their magnitudes and consistency with $C$. Choose the coset $t_0+(\ker J)^\perp$ maximizing the constant $N=\|1_I\odot x_{t_0}\|^2\ge |I|$. The predicted squares each average $N/n$ on this coset. Minimize one given weighted sum there by Walsh correlation with the address weight histogram. **Check the chosen response** by a product. Any failed test forces a strict cut by the offending row's isotropy condition. All the character, shifted and masked product inputs still have integer numerators bounded by $n$. This uses the expectation for the stronger conditions. After scaling by $1/\sqrt M$ the input fits the unit box and the output score is at most the flat mean for that energy. For the tighter cap $\sqrt{|I|/n}$ scale the original masked shift by $\min(M^{-1/2},\sqrt{|I|/n})$.

At order four with Walsh, $q(\xi)=\xi_0\xi_1$ and $I=\{0\}$, the basis tests pass. The address predictions give one 1 and three zeros, yet the true squares are all $1/4$. The last product is essential. Neither an arbitrary useful labelling nor small final radical size follows from orthogonality.

## Overflow and trapping

Write $P=H^\top P_KH$ for the projection associated with output entries above $B>1$ in magnitude for a sign input $s$. Put $u=(I-P)s$, $J=\{j:|u_j|>B\}$, $j=|J|$, $C=P_{JJ}$ and $D=P_{J,J^c}$. Then $DD^\top=C-C^2$. If $j>0$,
$$
 (B-1+\lambda_{\min})^2 j < (n-j)\max_i\lambda_i(1-\lambda_i)
$$
where the eigenvalues are those of $C$ including zeros. Indeed $\|u_J\|>B\sqrt j$ while the two contributions have norms at most $(1-\lambda_{\min})\sqrt j$ and $\|D\|\sqrt{n-j}$. Thus a partial isometry on the restricted block forbids a second overflow. For $v=1_{J^c}\odot u$ and $\delta=\|u\|^2/n$, the identity $s^\top u=\|u\|^2$ and $\|u_J\|_1\le\|u_J\|^2/B$ give
$$
 \|v\|^2\ge (1-1/B)^2\delta^2 n,\qquad
 \|Hv\|_\infty\le B+\|u_J\|_1/\sqrt n .
$$
The second bound uses the entry magnitudes. These bounds can certify a long move when the surviving mass is large and the second tail is small.

### A closed two-dimensional space

In the [grid](grid.md#statement) let $m\ge4$ be even and $f(a)=(-1)^{a_L\cdot a_R}$, $E=\{a:f(a)=1\}$, $g=1_{E^c}$ and $(-1)^F=f$. If $b$ is a unit word, $\pi_b$ interchanges zero and $b$. Otherwise it is identity. Take the same rule for $\sigma_a$ indexed by $a$. Start with $s(b,v)=f(v)$. The swaps preserve $f$. The normalized output equals $\sqrt q\,1_{u=0}$ on $E$ and $-f(u)$ elsewhere. For $1<B<(\sqrt q-1)/2$, the first deletion and pullback give $(f-\sqrt q\,e_0)/2$ in every input block. Indeed the deleted part in the inverse inner transform is the Walsh image of $1_E$ and $1_E=(1+f)/2$. Deleting the overflow at $v=0$ leaves $(f-e_0)/2$, whose next peak is $(\sqrt q-1)/2$.

The input space of repeated $\alpha f+\beta e_0$ maps onto the two independent output levels supported on $\{u=0,a\in E\}$ and $\{a\notin E\}$ with the above sign patterns. Both spaces are closed under common odd scalar maps and linear combinations. Keep the axes separate. Start from the aligned seed, combine vectors on their own axis, use $H$ from input to output and $H^\top$ from output to input. These operations and the common odd maps stay in the two spaces. The two boxes imply $|\alpha+\beta|,|\sqrt q\,\alpha+\beta|\le1$. The squared length is therefore at most $q+4q(q-1)/(\sqrt q-1)^2=O(\sqrt n)$. This does not restrict a coordinate-dependent update.

The dephased translation groups are trivial. A projective row multiplier must be a signed character in $v$ on each $b$. At $b=0$ this forces a fixed change $a\mapsto a+t$. At every unit $b$ the derivative of the transposition at $t$ must be constant and hence equal to $t$ by looking outside the four possible affected positions. Thus translation by $t$ preserves each pair $\{0,b\}$, forcing $t=0$. The multiplier is then a function of $b$, a signed character at $a=0$ and a signed character after each unit transposition. Agreement away from two positions forces equal characters since distinct ones differ in at least $q/2$ positions. Invariance under all unit swaps makes it constant. The exponent is symmetric after reindexing, giving the column result as well. The [aligned-product recovery](grid.md#what-the-ordinary-responses-give) uses information outside these two spaces.
