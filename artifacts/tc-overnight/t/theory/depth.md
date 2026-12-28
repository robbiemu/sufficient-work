# Depth can improve alignment while the rankings diverge

Extend the [tied classifier](signal.md#a-tied-softmax-classifier) by $n$ independently trainable dense layers before the readout. At every finite depth we can reverse all within-label rankings, yet the centered alignment converges to one at fixed batch size. A separate scaling of the head margins determines the eventual ranking. The calculations below need no probe of a candidate gradient under the stated structure.

## Exact calculations at any depth

Keep the tied vocabulary, inputs and query. Use the named orthonormal directions in the construction as **coordinate axes** (extend to an orthonormal basis if needed). Let $\phi(x)=x/(1+|x|)$ act coordinatewise in exactly this basis. A general change of basis need not commute with this nonlinearity. Write $h_{i,0}=CX_i$ and $h_{i,j}=U_j\phi(h_{i,j-1})$ for $j=1,\dots,n$. Each $U_j$ is diagonal at the checkpoint with diagonal $2$ on $f$, $3/2$ on $v$ and $1$ elsewhere. All matrix entries are parameters. Thus
$$
h_{i,j}=f-s_i v/2+A_j(a_i)y_i,\qquad A_j(a)=\frac a{1+ja}.
$$
The logits, probabilities and residuals remain unchanged. The gradient with respect to the last feature is $2s_i\beta v$ after dividing by $\log 2$. Each reverse step multiplies this vector by $\theta=(3/2)\phi'(1/2)=2/3$. In particular, the lookup and $C$ terms are multiplied by $\theta^n$. The gradient block for $U_j$ is
$$
2s_i\beta\theta^{n-j} v
     \left(f/2-s_i v/3+A_j(a_i)y_i\right)^\top .
$$

Use the same decomposition $g_i=g_*+s_i w+u_i$. Each new block has a common component along $vv^\top$, a sign component along $vf^\top$, and a private component along $vy_i^\top$. Hence the same orthogonalities hold. Define
$$
p=\theta^{2n},\quad S_n=\sum_{j=1}^n\theta^{2(n-j)}=\tfrac95(1-p),
\quad \kappa=\frac{R+\beta^2/2}{\beta^2}<1,\quad
Q_n(a)=\kappa A_n(a)^2+4\sum_{j=1}^n\theta^{2(n-j)}A_j(a)^2.
$$
The squared norms of $g_*, w,u_i$ are respectively
$$
\begin{aligned}
B_n &=R+\beta^2(1/8+4p+4S_n/9),\\
W_n &=R/4+\beta^2(1/2+4p+S_n),\\
D_{i,n}&=\beta^2\big[Q_n(a_i)+p(2+4t_i^2)\big].
\end{aligned}
$$
The full query dot is $B_n+s_iW_n+(1+s_i)\beta c\theta^n$ and the candidate squared norm is $B_n+W_n+D_{i,n}+2s_i\beta c\theta^n$. Since $B_n-W_n=3(R-\beta^2/2)/4-5\beta^2 S_n/9<0$, both rankings still separate by sign. Within positives rank by increasing $a_i$ for the head and increasing $D_{i,n}$ for the full model. Within negatives use decreasing values. These rules give an exact order check in $O(Nn+N\log N)$ scalar operations for $n\ge1$, ignoring bit costs. The direct full comparator can use them too.

## Alignment without ranking

For the original ranges $1\le a_i\le 11/10$, $9/10\le t_i\le 1$, the [sharp test](signal.md#a-sharp-test) takes $L^2=W_n$, $H=k$ and
$$
\sigma_n^2=\beta^2\big[Q_n(11/10)+6p\big].
$$
Only the ranges, counts and depth enter. This gives $\sigma_n^2<5W_n/3$. Indeed $A_j(11/10)\le 11/21$ when $j\ge1$, so it suffices to compare
$$
121/100+4(11/21)^2S_n+6p
  < \tfrac53(1/2+4p+S_n).
$$
Both sides are affine in $p$ and the inequality holds at zero and one. In particular at $k=16$ the lower cosine exceeds $91/101$ for every depth.

The actual loss of alignment has a sharp rate. Define
$$
C_\infty=\kappa+36/5,\qquad
\omega_\infty=R/(4\beta^2)+1/2+9/5.
$$
For any sequence of allowed inputs at fixed $k$ with disjoint selections, writing $\gamma_n$ for the centered cosine,
$$
\lim_{n\to\infty} n^2(1-\gamma_n)
  =\frac{C_\infty}{k\omega_\infty}.
$$
The lower cosine from the test has the same limit after this transformation. More generally, put $r_n=|S\mathbin{\triangle} F|/2$, the number of exchanged rows. Even for varying overlaps,
$$
 n^2(1-\gamma_n)-\frac{r_n C_\infty}{k^2\omega_\infty}\longrightarrow0.
$$

**Proof.** Uniformly over the ranges, $n^2 D_{i,n}/\beta^2\to C_\infty$ and $n^2\sigma_n^2/\beta^2\to C_\infty$. In $n^2 Q_n$, terms $j\le n/2$ contribute $O(n^2\theta^n)$. For the rest $nA_j(a)\le2$, and at each fixed lag $n-j$ this tends uniformly to one. The geometric tail is summable. Also $W_n/\beta^2\to\omega_\infty$.

Every selected update is $w$ plus a centered sum of orthogonal private components perpendicular to $w$. Its squared norm is $W_n+O(n^{-2})$. For any two such selections $S,F$,
$$
\|d_S-d_F\|^2=k^{-2}\sum_{i\in S\mathbin{\triangle} F}D_{i,n}.
$$
Subtract $(\|d_S\|-\|d_F\|)^2=O(n^{-4})$ from the left and divide by $2\|d_S\|\|d_F\|$ to obtain $1-\gamma_n$. Uniform convergence and the $2r_n$ terms give the general formula, specializing to the first claim at $r_n=k$. For the test, the complement of the lower cosine equals $\sigma_n^2/(kW_n+\sigma_n^2/2)$, proving the second. ∎

## Which comparisons flip

Index candidates by $i=1,\ldots,4k$ and put $\eta_i=i/[10(4k+1)]$, $t_i=1-\eta_i$, $a_i=1+\delta_n\eta_i$. Take $a_q=t_q=1$ and $0<\delta_n\le1$. The following cover different margin regimes.

* **Reversal for every finite depth.** Use $\delta_n=p/(1+4S_n)$. Since $A'_j(a)\le1$, the derivative of $Q_n(1+\delta_n\eta)$ in $\eta$ is at most $2.2p$. The derivative of $4p(1-\eta)^2$ is at most $-7.2p$. Thus $D_{i,n}$ strictly decreases with $i$ as the head normalizer increases. Recall is zero and Kendall $\tau=1/(4k-1)$ at every finite depth.
* **Eventual agreement.** At fixed $\delta_n=\delta>0$, the last feature term alone gives $Q'_n(a)\ge2\kappa/(1+1.1n)^3$. This eventually beats the exponentially decaying opposing derivative after multiplication by $\delta$. The complete rankings then agree.
* **Transition.** Suppose $\delta_n/(n^3p)\to\lambda$ with $0\le\lambda<\infty$. For a pair $i\ne j$ the sign of $D_{i,n}-D_{j,n}$ eventually equals the sign of
$$
(\eta_i-\eta_j)\big[2\lambda C_\infty-8+4(\eta_i+\eta_j)\big]
$$
whenever this expression is nonzero. At zero the leading term gives no decision.

To verify the transition, $n^3Q'_n(a)\to2C_\infty$ uniformly for $1\le a\le1+\delta_n/10$. Indeed $(A_j^2)'=2a/(1+ja)^3$, so the geometric argument above applies with cubic scaling and $a\to1$. Divide the pair difference by $\beta^2p$ and use the mean value theorem. The limit is the displayed expression. At $k=16$, whenever the limiting within-label keys are pairwise distinct, as in all three rows below, the eventual rankings are obtained by sorting $4\eta_i^2+2(\lambda C_\infty-4)\eta_i$ ascending in positives and descending in negatives.

| $\lambda$ | Eventual overlap | Eventual Kendall $\tau$ |
| --- | ---: | ---: |
| $2/5$ | 0/16 | $1/63$ |
| $47/100$ | 1/16 | $73/126$ |
| $1/2$ | 16/16 | $1$ |

A tie in the limiting keys leaves that comparison unresolved. It need not settle in either direction as the depth increases. The ranking failures at growing depth use shrinking head margins. Exact rankings can be unstable to rounding in these regimes. This is an explicit family of nonlinear networks evaluated at chosen checkpoints. There is no claim that training more layers improves a particular model.

Run `python3 -B depth.py` beside `signal.py` and compare `depth.txt`. Direct sparse forward and reverse calculations use rational arithmetic at depths 0, 1, 4 and 8. The table uses the limiting keys, separate from those finite replays.
