# Copying from arbitrary invariant column Grams

The upper bound in [the scrambled layout](scramble.md) extends to **all** [invariant column Grams](commute.md). Physical rows restricted to a block need not be repeated copies of an orthogonal basis. Many of the coefficients in each test may be small and nonzero.

Take a raw sign Hadamard $P$ of order $d$ and a known partition of its columns into parts $J$ of size at most $n$. Suppose
$$
                    G_J=P_{:,J}P_{:,J}^{\top}
$$
is known for every part. For example, these matrices are fixed over a family allowing every combination of its block choices, by varying one block at a time in $\sum_JG_J=dI$. At a transcript one can also take the components of the relative orthogonal maps in [the component test](commute.md). We count **additional scalar probes**, with free computation, including enumeration to obtain the common matrices from a known family. We do not charge for discovering the partition and matrices from scratch because we assume this information.

Take $1\le m\le d$ flat inputs, with signs relative to the first input constant within each part. At sufficiently large $d$, if
$$
                    d/n^2\ \ge\ 10^9\ln(4md),                         \tag{1}
$$
then a single batch of at most $d$ probes suffices for the [sharp HS peak](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md). The addresses and one overall sign per part can all be fixed before the replies. In particular for $d=Bn$, $B=nL$ and $L$ polylogarithmic in $n$, this works at $L\ge C\ln n$ for an absolute $C$. The lower example in [the scrambled layout](scramble.md) applies already to a subclass at $L\le c\ln n$. This comparison is for **copying**. The algorithm here gives no near-linear bound on the time to search for the copies and their signs.

## From copies to a discrepancy problem

Write $M=md$, $\lambda=\sqrt{2\ln(4M)}$, $\epsilon=10^{-4}$. Normalize each input to norm one or zero. More generally take $x_{ij}=\tau_j c_{iJ}$ on each part, $\tau_j\in\{\pm1\}$. For sufficiently large $M$, it suffices to have
$$
    \max_{i,J}|J|^2 c_{iJ}^2\le \frac1{10^9\ln(4M)},\qquad
    \max_J d|J|\sum_i c_{iJ}^2\le M^{3/4}.                           \tag{2}
$$
For the flat bank take $\tau$ to be the signs of the first input. Then $|c_{iJ}|=1/\sqrt d$, and (1) implies (2) since $mn\le m\sqrt d\le (md)^{3/4}$ for $m\le d$.

Choose one independent uniform physical row $r_J$ per part. The test matrix $A$ with $M$ rows has entries
$$
                         A_{(i,y),J}=c_{iJ} G_J[y,r_J].
$$
For every choice, $\lambda\max |A_{(i,y),J}|\le\epsilon$ by (2). Also $G_JG_K=0$ for disjoint parts, $G_J^2=dG_J$ and $G_J[y,y]=|J|$. Thus $A^\top A$ is diagonal with entries $d|J|\sum_i c_{iJ}^2$, so $\|A\|_{\rm op}^2\le M^{3/4}$.

The squared norm of a given test row is a sum of independent terms in $[0,1/H]$ for $H=10^9\ln(4M)$, of total expectation $\sum_J|J|c_{iJ}^2\le1$. For the sum multiplied by $H$, the exponential moment at $t=\ln(1+\epsilon)$ is at most $\exp(H(e^t-1))$ by the exponential secant on $[0,1]$. The probability of squared norm above $1+\epsilon$ is therefore at most
$$
   \exp\{-H((1+\epsilon)\ln(1+\epsilon)-\epsilon)\}
       \le e^{-H\epsilon^2/3}<1/M .
$$
Fix a choice passing all $M$ tests by enumeration. The lemma below gives signs $\xi_J$ with $\|A\xi\|_\infty<\lambda$. Find these by enumeration as well. Read $P[r_J,j]$ for $j\in J$ and return $s_j=\tau_j\xi_J P[r_J,j]$. Now $P\operatorname{diag}(s)x_i$ at $y$ equals $(A\xi)_{(i,y)}$ on every possible table. Dividing by $\sqrt d$ gives the normalized peak.

## A discrepancy lemma

Let $A$ be a real matrix with $M$ rows $a_j$ and any finite number of columns. Suppose
$$
 \max_j\|a_j\|_2^2\le 1+\epsilon,\qquad
 \lambda\max_{j,i}|a_{ji}|\le\epsilon,\qquad
 \|A\|_{\rm op}^2\le M^{3/4}.                                         \tag{3}
$$
For all sufficiently large $M$, some sign vector $X$ has $\|AX\|_\infty<\lambda$.

The small excess in squared norm can already spoil a direct union bound. We will keep a bound on exponential moments as we impose the tests. If a tilt of the sign distribution were to increase the weighted mass too much, we could remove the bias by random flips. The key is to bound the **loss** on each test, which is small when the test barely changes. A bound on failure probability alone will suffice for the few tests with large changes.

### Induction over the tests

Let $\kappa=1+\epsilon$, $\ell=(1-\epsilon)\lambda$. Use an even function $g$ equal to one for $|t|\le\ell$, linear from one to zero as $|t|$ goes from $\ell$ to $\lambda$, then zero. For a set $S$ of tests put
$$
 F_S(X)=\prod_{j\in S}g(a_j\cdot X),\qquad
 Z_S=\mathbb E F_S(X),\qquad
 W_S(w)=e^{-\kappa\|w\|_2^2/2}\mathbb E[F_S(X)e^{w\cdot X}],
$$
with independent fair signs $X$. We prove
$$
                     Z_S>0,\qquad \sup_w W_S(w)\le 2Z_S .             \tag{4}
$$
The empty set satisfies this by $\cosh t\le e^{t^2/2}$, which also gives $W_S(w)\le e^{-\epsilon\|w\|_2^2/2}$ for every $S$.

Suppose (4) holds for all smaller sets. For each $j\in S$ write $T=S\setminus\{j\}$. Applying (4) for $T$ at $w=\pm\ell a_j/\kappa^2$ bounds the weighted probability of $|a_j\cdot X|\ge\ell$. Thus
$$
      Z_S\ge (1-4e^{-\ell^2/(2\kappa^2)}) Z_T
            \ge (1-4M^{-.99})Z_T .
$$
In particular $Z_S\ge(1-4M^{-.99})^{|S|}\ge\exp(-8 M^{.01})$ for large $M$. Let $w$ maximize $W_S$, which is continuous and tends to zero at infinity. Then $W_S(w)\ge Z_S$ gives $\|w\|_2^2=O(M^{.01})$. Differentiating at the maximum gives
$$
        u:=\kappa w
        =\frac{\mathbb E[X F_S(X)e^{w\cdot X}]}
               {\mathbb E[F_S(X)e^{w\cdot X}]}.
$$
Reflecting coordinates and the corresponding matrix columns if needed, assume $0\le u_i\le1$.

### Removing the bias

Under the product law $\mu_w$ with density $e^{w\cdot X}/\prod_i\cosh w_i$ relative to fair signs, write
$$
    D(w)=\mathbb E_{\mu_w}F_S(X),\qquad
    R(w)=e^{-\kappa\|w\|_2^2/2}\prod_i\cosh w_i,\qquad W_S(w)=R(w)D(w).
$$
Independently flip each $X_i=+1$ with probability $u_i/(1+u_i)$, leaving negative signs alone. Call the result $Y$. Its conditional mean in coordinate $i$ is $(X_i-u_i)/(1+u_i)$, so this step would center each coordinate under the $F_S$-weighted law at $w$. Under $\mu_w$ itself, $Y$ has product law $\mu_{w'}$ with
$$
                     \tanh w'_i=\frac{\tanh w_i-u_i}{1+u_i}.
$$
We have $|w'_i|\le w_i/2$. Indeed $0\le w_i\le1$, $\tanh w_i\ge 3w_i/4$ by concavity on $[0,1]$, and $\tanh(w_i/2)\ge3w_i/8>(\kappa-3/4)w_i$ for $w_i>0$. By maximality and $(\ln\cosh t)'=\tanh t\le t$ for $t\ge0$,
$$
              \frac{D(w')}{D(w)}\le\frac{R(w)}{R(w')}
                            \le e^{-3\epsilon\|w\|_2^2/8}.            \tag{5}
$$
We will show $D(w')\ge (1-o(1))D(w)$ uniformly. By (5), this forces $\|w\|_2^2=o(1)$. Convexity of $v\mapsto\ln\mathbb E[F_S(X)e^{v\cdot X}]$ and its tangent at $w$ then give
$$
      \ln W_S(w)-\ln Z_S\le u\cdot w-\kappa\|w\|_2^2/2
                         =\kappa\|w\|_2^2/2<\ln 2 .
$$
This will close the induction.

### Cost of one test

The loss in $F_S$ is bounded above by
$$
 \sum_{j\in S} F_{S\setminus\{j\}}(X)\,
   {\bf1}_{|a_j\cdot Y|\ge\ell}
       \min\left(1,\frac{|a_j\cdot(Y-X)|}{\epsilon\lambda}\right).    \tag{6}
$$
Indeed one may replace each final factor by the minimum of the initial and final factors, telescope the decreases and use the Lipschitz constant of $g$.

For a fixed $j$ with $T=S\setminus\{j\}$ use the positive, generally unnormalized expectation
$$
      \mathcal E[f]=\mathbb E_{\mu_w,\,{\rm flips}}[F_T(X) f]/D(w).
$$
For all vectors $v$, the induction hypothesis and the comparison of $Z_T$ and $Z_S$ imply
$$
  \mathcal E e^{v\cdot(X-u)}
      =e^{\kappa\|v\|_2^2/2}\frac{W_T(w+v)}{W_S(w)}
      \le 3e^{\kappa\|v\|_2^2/2}.                                    \tag{7}
$$
Take $a=\pm a_j$, $0\le s\le\lambda$, $t_i=s a_i$ and
$$
      b_i=\tfrac12\ln\frac{e^{2t_i}+u_i}{1+u_i},\qquad
      H_s=\sum_i\left[-t_i+(1+u_i)b_i+\frac{\kappa b_i^2}{2}\right].
$$
Given $X$, the conditional mean of $e^{s a\cdot Y}$ is $\exp\sum_i[-t_i+(1+X_i)b_i]$, by considering $X_i=-1,+1$ separately. Hence (7) gives
$$
                         \mathcal E e^{s a\cdot Y}\le 3e^{H_s}.        \tag{8}
$$
For $b(t)=\tfrac12\ln((e^{2t}+u)/(1+u))$ we have $0\le b'\le1$, $b''=2b'(1-b')\le1/2$, $|b'''|\le1$. On $|t|\le\epsilon$ the function $f(t)=-t+(1+u)b(t)+\kappa b(t)^2/2$ has $|f'''(t)|\le4$. Also $f(0)=f'(0)=0$ and
$$
 f''(0)=(1+u)b''(0)+\kappa b'(0)^2
       =\frac{2u+2u^2+\kappa}{(1+u)^2}
       \le\kappa+\frac{u^2}{(1+u)^2}.
$$
Taylor's bound yields
$$
             H_s\le\frac{s^2}{2}\left[
                (\kappa+2\epsilon)\|a\|_2^2
                  +\sum_i a_i^2\frac{u_i^2}{(1+u_i)^2}\right].       \tag{9}
$$

To use the size of the change in (6), put $q_j=\sum_i a_i^2 u_i$. We claim
$$
 \mathcal E[e^{s a\cdot Y}|a\cdot(Y-X)|]
       \le C_0 e^{H_s}\left(|a\cdot u|+(1+\lambda)\sqrt{q_j}\right)   \tag{10}
$$
for an absolute constant $C_0$. Weighting the conditional flip law by $e^{s a\cdot Y}$ and normalizing keeps the flips independent and changes their probabilities on positive sites to
$$
                     p_i=\frac{u_i}{e^{2t_i}+u_i}\le2u_i .
$$
In this law $a\cdot(Y-X)$ has variance at most $8q_j$ and mean $-\sum_i a_i p_i(1+X_i)$. Put $c_i=a_i p_i$. Since $|(1+u_i)p_i-u_i|\le 3u_i|t_i|$, the absolute mean is at most
$$
              |a\cdot u|+3s q_j+|c\cdot(X-u)|.
$$
The conditional mean absolute change is bounded by this plus $\sqrt{8q_j}$. To average the last random term against $e^{b\cdot(X-u)}$, use (7) at $b\pm h c$ with $h=1/((1+\|b\|_2)\|c\|_2)$ when $c\ne0$. Indeed $h|z|\le e^{hz}+e^{-hz}$ and $\|b\pm h c\|_2^2\le\|b\|_2^2+3$, so
$$
       \mathcal E[e^{b\cdot(X-u)}|c\cdot(X-u)|]
       \le 6 e^{3\kappa/2}(1+\|b\|_2)\|c\|_2 e^{\kappa\|b\|_2^2/2}.
$$
This also holds for $c=0$. Now $\|c\|_2\le2\sqrt{q_j}$, $\|b\|_2\le s\|a\|_2$ and $q_j\le\kappa$. Restoring the conditional exponential factor as in (8) proves (10).

### Summing the losses

Put $h_i=\sum_j a_{ji}^2$. Then $\max_i h_i\le M^{3/4}$ and $\sum_i h_i\le\kappa M$. A test is exceptional if $\sum_i a_{ji}^2 u_i^2>.005$. There are at most $200\sum_i h_i u_i^2=O(M^{.76})$ such tests. On every test (9) gives $H_s\le1.26s^2/2$ since $u_i/(1+u_i)\le1/2$. Using (8) at $s=\ell/1.26$ for both signs of each exceptional test bounds its contribution in (6), after dividing the expected loss by $D(w)$, by
$$
             6e^{-\ell^2/(2\cdot1.26)}\le 6 M^{-.78}.
$$
The total from these tests tends to zero.

On each other test we have $H_s\le1.01s^2/2$. Using the second term in the minimum in (6) and (10) at $s=\ell/1.01$ gives total normalized loss at most
$$
   \frac{2 C_0 M^{-.98}}{\epsilon\lambda}
      \left(\sum_j|a_j\cdot u|+(1+\lambda)\sum_j\sqrt{q_j}\right).
$$
Here
$$
 \sum_j|a_j\cdot u|\le\sqrt M\|Au\|_2=O(M^{.88}),\qquad
 \sum_j q_j=\sum_i h_i u_i\le\Big(\sum_i h_i^2\Big)^{1/2}\|u\|_2
                   =O(M^{.88}).
$$
Thus $\sum_j\sqrt{q_j}=O(M^{.94})$ by Cauchy–Schwarz, and the displayed loss tends to zero as well. This proves the comparison after (5) and hence (4). Taking all tests gives $Z_S>0$, so some sign vector passes them all.

## A copy outside the repeated-basis model

In the raw Walsh table of order $16$ use bit vectors $e_1,\ldots,e_4$ and write $\chi_v(y)=(-1)^{v\cdot y}$. Partition the columns into the four translates of $J=\{0,e_1,e_2,e_3\}$ by $0,v,e_4,v+e_4$, where $v=e_1+e_2+e_3$. On $J$ the inner product of restricted rows $0$ and $e_1$ is $2$. A repeated orthogonal basis up to signs would allow only $0,\pm4$. Permutations and sign changes of columns within parts preserve the Grams.

For one positive flat input, copy physical row zero on each part with signs $(1,1,1,-1)$ in the order above. The peak is two, since the response at $y$ is
$$
 \frac{(1+\chi_{e_1}+\chi_{e_2}+\chi_{e_3})
       (1+\chi_v+\chi_{e_4}-\chi_v\chi_{e_4})}{4}
$$
with characters evaluated at $y$. The second factor in the numerator always has magnitude two. This small example illustrates the rule outside the asymptotic sufficient condition. If instead the only part is the full set of columns, every copy on that same input has peak $\sqrt{16}=4>\sqrt{2\ln64}$. The size restriction matters even for a known Gram.
