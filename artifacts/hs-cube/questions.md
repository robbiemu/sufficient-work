# Questions left at the pause

These are **unreviewed sketches**, kept here so the next external review can challenge them. No result in this checkpoint relies on them. The first and third came from GPT-6.3 Astra explorations. The second came from OpenAI Codex while interpreting the [row-memory trials](../../records/e8e691c2-31eb-451a-bd84-f06f5f5be4b7.md). In all three, $A$ is a raw sign Hadamard of dyadic order $n$, $H=A/\sqrt n$. The budget grants bounded integer products and charges other work and sign reads.

## Can a violation expose a false translation?

This proposed algorithm targets a single zero-score vector for a hidden symmetry of order at least $\sqrt n$. It tries to refine the group from a **full** failed response. Start by making the first row and column positive. Let $D$ be the binary translations preserving the set of dephased rows in bits $M$, with $A_{iy}=(-1)^{M_{iy}}$ in these coordinates.

1. Project the rows onto at most $\log_2 n$ selected columns so that one projected label $z$ has a unique row. Split the current cell using a column distinguishing two of its rows and follow the smaller part. Compute the period group $G$ of the label histogram by Walsh autocorrelation. The projection of $D$ lies in $G$ and should be injective by uniqueness at $z$. Identify $D$ with this projection. For $g\in G$ write $r(g)$ for the row at $z+g$. Set $h_y(g)=M_{r(g),y}+M_{r(0),y}$ in bits. For each true $d\in D$, translation by $d$ multiplies column $y$ by $(-1)^{h_y(d)}$ and $h_y(g+d)+h_y(g)=h_y(d)$.
2. While $P=|G|\ge\sqrt n$, put $Q=n/P$. Choose a linear retraction $\pi$ onto $G$. The slices $S_b$ of rows with $\pi(\mathrm{label}+z)=b$ have size $Q$. Use the values of $h_y$ on a basis to define a linear form $\lambda_y$ and put $\chi_b(y)=(-1)^{\lambda_y(b)}$. If any inspected full column has nonlinear $h_y$, intersect $G$ with the subgroup of shifts where the derivative of $h_y$ is constant. Recompute after this strict cut. The subgroup is available from Walsh autocorrelations of the signs. If the classes of equal $\lambda_y$ have unequal sizes, use a nonzero Walsh coefficient $\sum_y\chi_b(y)$, $b\ne0$. Comparison with the orthogonal rows $r(0),r(b)$ exposes a wrong prediction.
3. When classes have size $Q$, split their binary labels into $(h,j)$ ranging over $P/Q$ and $Q$ possibilities. Assign $j$ bijectively to rows $i_j\in S_0$. Take $x_y=\sigma_h A_{i_j,y}$ with $\sigma$ the quadratic Walsh sign pairing consecutive bits of $h$ and ignoring any leftover bit. If $\|Ax\|_\infty\le2\sqrt n$, undo dephasing and return the scaled signs $x/2$.
4. For a violation in slice $a$, compare the power sums of $Ax$ on $S_a$ and $A(\chi_a\odot x)$ on $S_0$ at even exponent $2m$, $m=\max(1,\lceil\log_2 Q\rceil)$. If unequal, write the difference as a multilinear form with $2m$ copies of $x$. Bisect each argument in turn, retaining a nonzero difference. This uses ternary inputs to the products. It should expose a tuple $Y$ of columns, allowing repetition, such that
   $$
       C_a\ne C_0\prod_{y\in Y}\chi_a(y),\qquad
       C_b=\sum_{i\in S_b}\prod_{y\in Y} A_{iy}.
   $$
5. If the sums agree, some row $i\in S_0$ of the second response has magnitude above $\sqrt{2n}$ since $2^m\ge Q$. If for every class block $B=A[S_0,(h,j)]$ we had $(BB^\top)_{i,i_j}=Q1_{i=i_j}$, the quadratic sign sum would give magnitude at most $Q\sqrt{2P/Q}=\sqrt{2n}$. Locate a violating class from row $i$ and the assignment. Read the block since $Q^2\le n$. Put $t=B^\top e_i$ and $u=Bt-Qe_i\ne0$. Now $t^\top B^\top u=\|u\|^2$ since $u_i=0$. A nonzero entry at $y$ of $B^\top u=(B^\top B-QI)t$ gives a nonorthogonal pair $Y=(y,y')$ in that block. Then $C_0\ne0$ and $\sum_b C_b=0$ by full column orthogonality. The two predicted labels agree, so the tuple identity fails somewhere.
6. Read the tuple columns and check their $h_y$ as above. If all are linear, then $b\mapsto C_b\prod_{y\in Y}\chi_b(y)$ should be invariant under $D$ and nonconstant. Replace $G$ by its proper period subgroup and restart. This would give at most $\log_2 n$ cuts. Falling below $\sqrt n$ would certify a small translation group on this axis.

**First audit.** Try to falsify the containment of $D$ after retraction, the equality branch and the work charged to expose each tuple. A successful audit would still leave small groups, general scores and product acquisition. The transpose trial would need to return its normalized image to obtain the requested orientation.

## Can learned labels choose a quadratic sign?

Suppose observations have supplied a bijection of physical columns with binary words of even length $k=\log_2 n$. Absorb a known base sign into the columns. Write $U$ for normalized Walsh in those labels. Try $x=U^\top s$ where $s_\xi=(-1)^{q(\xi)}$ and $q$ is quadratic with nonsingular alternating polar form $J$. This would make $x$ a sign word.

For a failed row, read it and Walsh transform it. Let $R$ be the span of differences of frequencies in its support. If $J$ vanishes on $R\times R$, the restriction of $s$ to that affine coset agrees with a signed character. That would make the normalized response a single signed raw row entry, of magnitude one. Thus a violation suggests adding linear constraints on $J$ from the observed differences. If all supports lie in translates of one unknown subspace of dimension at most $k/2$, try keeping the accumulated span isotropic. Test on hidden twists of Walsh where the within-class pair rule loses mass. The important gaps are how to acquire suitable labels and what to do when the constraints preclude nonsingularity. The finite memory tests do not implement this proposal.

## Does a second overflow reveal useful motion?

For a sign trial $s$ and $B>1$, let $K=\{i:|(Hs)_i|>B\}$, $u=(I-H^\top P_KH)s$ and $J=\{j:|u_j|>B\}$. Test whether $J\ne\varnothing$ forces
$$
 (B-1)^2|J|< n\max_i\lambda_i(1-\lambda_i)
$$
for the squared singular values of $H_{K,J}$. The off-diagonal block of the projection $H^\top P_KH$ is the candidate witness. In the exact partial-isometry case this would exclude a second overflow. Even then the entire trial can disappear if all its output energy lies on $K$. The missing quantity is a lower bound on useful energy after changing the trial.
