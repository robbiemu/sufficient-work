# A first bank can demand nearly the full row order for a mask-invariant task

Fix **any** public raw sign Hadamard $A$ of dyadic order $d$. The supplied table is $A$ with an unknown row permutation $\pi$. Give the initial signing trial a single public bank of polylogarithmically many flat vectors. For a suitable such bank, the following is true at all sufficiently large orders.

* One legal reply, even restricted to **just the test bits and their halving chains**, is compatible with at most $\exp(O(d\ln\ln d))$ of the $d!$ permutations. This allows any fixed power saving on additional bit errors.
* The optimal worst-case cost in scalar probes of the original table for this restricted output or the whole word is
$$
                        d\log_2 d-O(d\log\log d)
          \quad\text{to}\quad d\log_2 d+O(d).
$$
The lower bound applies also to scalar probes of the compiled table. The upper bound allows free computation.
* The original HS mask on this family costs **zero probes**. Rearranging rows leaves every peak unchanged. With Walsh as template one can find the mask in charged near-linear time as well.

The bank can be drawn uniformly from flat sign inputs of the indicated size, with success probability tending to one. It is chosen for the public family and may be fixed before the permutation is chosen. The conclusion has no assumption that witnesses agree even approximately on the input coordinates. It is a separation in required information, not a super-near-linear lower bound.

## One bank for all witnesses and layouts

Use the [flat bank setup](bank.md#the-flat-bank-really-reaches-this-call) with
$$
       m=\operatorname{pow2ceil}\left((\ln d)^{18+2\lceil c\rceil}\right)
$$
independent uniform sign inputs $S_l$ before normalization. Put $k=c_0 d a^2$ with the length constant there. In the common promised bin each witness has $\sigma=\|v\|/\sqrt d\ge\sqrt{k/d}$ and its unit direction $u$ satisfies $\|u\|_\infty\le1/\sqrt k$.

Write $A^\pi$ for the permuted table and
$$
                       Y^\pi_{li}(u)=(A^\pi\operatorname{diag}(S_l)u)_i .
$$
For two candidate permutations and unit directions $u,w$ under this cap let
$$
                   \rho_i=\sum_j A^\pi_{ij} A^{\pi'}_{ij} u_jw_j .
$$
We claim that one bank works for all the choices as follows. Whenever $|\rho_i|\le1/2$ on at least $d/\ln d$ rows, at least $\Omega(md/\ln d)$ pairs $(l,i)$ obey
$$
              |Y^\pi_{li}(u)|>1,\qquad |Y^{\pi'}_{li}(w)|<1/256.      \tag{1}
$$

Use the [smooth bump](tuple.md#a-uniform-test-against-many-random-signings) $g$ positive on an open set inside the indicated range, and average its values on these response pairs to get $F$. For fixed permutations and directions the mean is at least $c_2/\ln d$ for some $c_2>0$. On each indicated row, replacing the signs of one bank input by independent normals one at a time costs $O(\sum_j(|u_j|+|w_j|)^3)=O(k^{-1/2})$ by Taylor expansion through degree two. The resulting joint normal has unit variances and correlation in $[-1/2,1/2]$. The bump has positive mean bounded away from zero on that compact interval. The other rows contribute nonnegatively.

For fixed directions, replacing the sign array $S$ by $S'$ changes $F$ by at most
$$
             2\operatorname{Lip}(g)
                 \left(\sum_{lj:S_{lj}\ne S'_{lj}}
                         \frac{u_j^2+w_j^2}{m}\right)^{1/2}
$$
by Cauchy–Schwarz and column orthogonality. The expected weighted Hamming distance, with weights $(u_j^2+w_j^2)/m$, to the event $F<c_2/(2\ln d)$ is at least a constant times $(\ln d)^{-2}$ by Jensen, unless that event is empty. Changing one sign changes the distance by at most its weight and the squared weights sum to at most $4/(mk)$. As in [the one-word estimate](information.md#a-fixed-word-covers-exponentially-few-choices), bounded differences bound the probability by
$$
                        \exp(-\Omega(mk/(\ln d)^4)).
$$

For clarity take the fixed-direction estimate with correlation cutoff $2/3$, which only changes the constant $c_2$. Use a Euclidean $(\ln d)^{-2}$-net **within** the capped unit sphere of size $\exp(O(d\ln\ln d))$ by disjoint ball packing. Sum the failure probabilities over two net points and two permutations. This tends to zero since $k=\Omega(d/(\ln d)^{9+2c})$. The correlations change by at most $2/(\ln d)^2$ on approximation. The change of $F$ is at most $\sqrt2\operatorname{Lip}(g)/(\ln d)^2$ by orthogonality. This proves (1) uniformly. Unlike the [small-bank argument](bank.md#why-the-common-modulation-works-uniformly), here a union bound suffices.

## Counting layouts

Two witnesses giving the same test word must have $|\rho_i|>1/2$ on all but at most $d/\ln d$ rows. Indeed put the witness with larger $\sigma$ first, and take the same halving level in both sets of tests with $2^j\tau\in[b\sigma/32,b\sigma/16]$. Each occurrence of (1) forces opposite bits. The two error budgets combined are $o(md/\ln d)$, a contradiction. Interchanging the witnesses does not change $|\rho_i|$.

Fix one surviving permutation $\pi$ and direction $u$. Cover all the second directions by a $1/8$-net in the unit sphere of size at most $17^d$. For each net point $w'$ the matrix
$$
                  R=A^\pi\operatorname{diag}(u_j w'_j) A^\top
$$
has squared row norms $d\sum_j u_j^2(w'_j)^2\le d/k$ by orthogonality. Consequently each row has at most $16d/k$ entries of absolute value above $1/4$. A surviving permutation near this net point must use one of those choices except on at most $d/\ln d$ rows, since the correlation error is at most $1/8$. Thus the number of compatible permutations is at most
$$
                   17^d\,2^d\,(16d/k)^d\, d^{d/\ln d}
                             =\exp(O(d\ln\ln d)).
$$
We have counted even assignments that need not be bijective.

A leaf returning one word has at most this many permutations. Taking binary logarithms of $d!$ divided by that number proves the lower bound. For uniform $\pi$ the reply also contains $d\log_2 d-O(d\log\log d)$ bits of information or more by conditional support size.

For the upper bound identify each row separately. If $h$ rows remain candidates for a physical row then their sum has squared norm $dh$, so some column has absolute imbalance at most $\sqrt h$. Querying it leaves at most $(h+\sqrt h)/2$ candidates. This takes $\log_2 d+O(1)$ steps per row. Indeed while $h\ge4$ the size shrinks by at least a factor $4/3$, and the sum of $\log_2(1+1/\sqrt h)$ along those steps is bounded by an absolute constant by counting backwards. The last three rows can be separated directly. After identification the sign draw proving the public promise can be searched exhaustively. For Walsh, simply read the binary basis columns and apply the public Walsh selector to the bank to obtain boxed data.

## An ambiguity of the remaining order

For Walsh, *every* such flat bank leaves at least one full word valid for $\exp(\Omega(d\ln\ln d))$ permutations. Take a binary linear subspace of column labels of size $h$, the least power of two at least $da^2$. Put signs on these sites and zero elsewhere. This supplies the required length. The same union bound as [for the short support](information.md#matching-probe-bounds), now with $md$ tests, gives a choice fitting all boxes on the common bin since $a^2\ln(md)=o(1)$. Every test output is constant on each coset of the annihilator of the subspace, regardless of the bank signs. Permute independently within those $h$ classes of size $d/h$. All signals can have the same flags, including the public input measurements, and clear every tiny internal bit. The number of permutations is $((d/h)!)^h$ and $\ln(d/h)=\Theta(\ln\ln d)$.

For example if the support consists of the first four labels in width sixteen, the Walsh character there depends on only two row bits. Each of the four values of these row bits leaves four row positions interchangeable. The example explains the residual ambiguity. It is not a finite instance of the asymptotic choice of parameters.

In fact the optimal Walsh depth for the successful banks, for either the test chains or the full word, is
$$
          d\log_2(da^2)+O(d)
       = d\log_2 d-(9+2c)d\log_2\ln d+O(d).
$$
The count above bounds the number of survivors by $(d/k)^d\exp(O(d))$. This gives the lower bound by $k=da^2/32$. Conversely, read the $\log_2 h$ basis columns of this subspace in every row. Their signs determine the restriction of that row to all $h$ sites by multiplication. Hence every test value on the chosen short support is known, and the public measurements and cleared internals complete the word. Searching for the signs on that support uses free computation.
