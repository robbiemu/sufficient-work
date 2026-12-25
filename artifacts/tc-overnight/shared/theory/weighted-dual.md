# A second sufficient test for unequal alternating scales

This extends Case B of [the weighted plane note](weighted-planes.md), SHA-256 `6fe142f1d77530aa83c8b721f4559bf3465cfc4f801be980c18ad3e04b87ae9b`. Keep its product-unbiased, in-range ternary model, free axes and notation, with task 1 and task 2 scales $a_i,b_i$ and ordinary principal cosine and sine $c_i,s_i$. There are no active directions outside the reducing planes.

**Two-plane consequence.** Suppose $0<p_1\le p_2\le\pi/6$, $a_1/a_2\ge2$ and $b_2/b_1\ge2$. Then the all-budget formula (2) of the weighted note holds, including randomized chords. This allows either or both ordinary angles to be complementary, with no further conditions. The first interval follows from its first-interval proof when $p_1<p_2$, and Case A supplies equal folds. For the last interval we give a second test in place of its inequalities (1).

## A test for the last interval with any number of planes

Choose a plane $k$ with $a_k=\min_i a_i$ and $p_k<\ell$. Set
$$
 c=c_k,\quad s=s_k,\quad g=|c-s|,\quad g_i=|c_i-s_i|,
 \qquad A_i=a_i/a_k,\quad B_i=b_i/b_k.
$$
For every $i\ne k$, require the following matrix to be positive semidefinite at $z=0$ and $z=\tan(p_k/2)$.
$$
 \begin{pmatrix}
  g(A_i-1/2)+z[A_i(c+s)-B_i c_i-s] & -B_i g_i/2\\
  -B_i g_i/2 & g/2+z(s-B_i s_i)
 \end{pmatrix} . \tag{1}
$$
Then for $W=\sum_i b_iw_i$, the optimum under the **unscaled** excess budget $e_2\le B$ satisfies
$$
 \min e_1=a_k f\left(p_k-I\left(\frac{B-W+b_kw_k}{b_k}\right)\right)
 \qquad (W-b_k w_k\le B\le W).
$$
It is attained by placing all other planes fully on task 2. The claim concerns deterministic axes.

To prove it one needs only consider $e_1\le a_k w_k$. Use the pivot subspace and rotation from the second-interval proof of the weighted note, writing $\delta=I(e_1/a_k)$, $A=\sum_i A_i u_i u_i^\top$ on the task 1 image $S$, and $v_i=c_i u_i+s_i l_i$ for the task 2 directions. That proof uses the number of planes only when bounding the final dual test. For clarity, the ordinary angles $\theta_j$ of $S$ to the chosen coordinate space satisfy $\sum_j\theta_j\le\delta$ by (6) there. The orthogonal rotation is
$$
 \begin{pmatrix}I-P&-X^\top\\ X&I-R\end{pmatrix}
$$
with $P=\sum_j t_j K_jK_j^\top$, $R=\sum_j t_j L_jL_j^\top$, $X=\sum_j y_j L_jK_j^\top$, where $K_j\in S,L_j\in S^\perp$ are orthonormal families, $y_j=\sin\theta_j$ and $t_j=1-\cos\theta_j$. Only positive $\theta_j$ enter. The same two row tests give
$$
 \operatorname{tr}(AP)\le 1-\cos\delta,\qquad
 \|XA\|_*\le\sin\delta,
$$
$$
 \frac{W-e_2}{b_k}\le
 \sum_i B_i\big[c_i\langle u_i,Pu_i\rangle+s_i\langle l_i,Rl_i\rangle
 +(c_i-s_i)\langle l_i,Xu_i\rangle\big].
$$
The first trace bound follows by comparing $(1-\cos\theta_j)/f(\theta_j)$ to its value at $\delta$, and the nuclear bound follows from $e_1/a_k\ge\|XA\|_*-\operatorname{tr}(AP)$. Both are immediate when $\delta=0$.

For one $j$ put $z=t_j/y_j=\tan(\theta_j/2)$, $r_i=|\langle K_j,u_i\rangle|$, $q_i=|\langle L_j,l_i\rangle|$. Thus $\sum_i r_i^2=1$ and $\sum_i q_i^2\le1$. By linearity in $z$, (1) is positive semidefinite throughout the interval, including for $i=k$ where the quadratic form is $g(r_k-q_k)^2/2$. Sum the forms on $(r_i,q_i)$. The result gives
$$
 \sum_i B_i[z(c_i r_i^2+s_i q_i^2)+g_i r_i q_i]
 \le [g+z(c+s)]\sum_i A_i r_i^2,
$$
since replacing $\sum_i q_i^2$ by one on the right before cancellation adds a nonnegative amount with coefficient $g/2+zs$. Multiply by $y_j$ and sum over $j$. Testing the nuclear norm against $\sum_j L_j K_j^\top$ gives $\|XA\|_*\ge\sum_j y_j\langle K_j,A K_j\rangle$. Hence
$$
 (W-e_2)/b_k\le(c+s)\operatorname{tr}(AP)+g\|XA\|_*
 \le (c+s)(1-\cos\delta)+g\sin\delta
 = w_k-f(p_k-\delta).
$$
Inversion proves the claimed formula.

## Verifying the uniform range

For the two-plane consequence take $k=2$. We have $A_1\ge2$, $B_1\le1/2$ and $g\ge(\sqrt3-1)/2>.36$. The first diagonal of (1) is at least $1.5g>.54$, since $A_1(c+s)-B_1c_1-s\ge2(c+s)-.5-s>0$. The second is at least $g/2$ unless $s<1/2$. In this latter case $s=\sin p_2$ and $z\le s/(1+\cos p_2)$, so
$$
 z(B_1s_1-s)\le \frac{s(.5-s)}{1+\cos p_2}
 \le \frac{1}{16(1+\sqrt3/2)}<.034.
$$
Thus the second diagonal exceeds $.146$. Their product exceeds $.54\cdot.146>1/16$, while the squared off-diagonal is at most $1/16$. This proves the test.

For example choose ordinary cosine and sine pairs $(9,40)/41,(15,8)/17$ and scales $(1,1/2),(1/2,1)$. The first angle is complementary to its fold, and the previous condition $b_2s_2\ge b_1s_1$ fails because $8/17<20/41$. Here the whole deterministic frontier is exact with successive unscaled excess budgets $0,4/41,4/41+6/17$. This sufficient test leaves open the best permutation and split for arbitrary reducing-plane spectra. It uses the same free transforms and model limits as the weighted note.
