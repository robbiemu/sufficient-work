# Freezing one circulant before seeing any bank

The [joint construction](joint.md) chooses Fourier phases using an actual bank. Can a single phase choice support **all** future banks in their original order? Some [balanced choices fail](skew.md). Here the random choices concern only the matrix. Once preparation succeeds, the mask algorithm is deterministic for every bank.

## Statement

Give a length-$d$ sign word $a$ of [sampled radial error](phase.md) $\epsilon$, along a family with $\epsilon\ln\ln d\to0$. A randomized algorithm takes $\widetilde O(d)$ operations in the project's [exact-real model](../../drafts/shared-signs-from-a-table-or-circuit-v3.tex) and $\widetilde O(d)$ independent fair bits to produce a first column or report failure. With probability at least $1-\exp(-\Omega((\ln d)^2))$ the output defines a real orthogonal circulant $Q$ with both properties below.

* $\|Q-C\|_{2\to2}=O(\sqrt\epsilon)$ for the normalized sign circulant $C$, and $\max_{p,j}|\sqrt d\,Q_{pj}-a_{p-j}|=O(\sqrt{\epsilon\ln\ln d})$.
* **Simultaneously** for all $1\le m\le d$ and all $x_1,\ldots,x_m\in\mathbb R^d$, the [deterministic selector](selector.md) in its second normalization takes $\widetilde O(md)$ work to find one mask $s$ satisfying
$$
 \|Q D_s x_i\|_\infty\le
 (\lambda-1/(4\lambda))\|x_i\|_2/\sqrt d
 \quad\text{for every }i,\qquad \lambda=\sqrt{2\ln(4md)} .
$$

There is no permutation. The [all-circle premise](phase.md#what-is-conditional) supplies such words in every sufficiently large dimension, conditionally. The charge starts with the word in hand. For $\epsilon=0$ use the sign circulant directly. In the other cases the proof gives a **Monte Carlo** preparation. There is no efficient test here that certifies the conclusion for all future banks. One can check [selector condition (2)](selector.md#a-second-data-dependent-criterion) for an actual bank in its stated budget. The time bound counts arithmetic operations, including those on very large integers.

## A finite set is enough

Write $L=\lceil\log_2(8d)\rceil$, and $b_l=dQ_{l0}^2-1$. Assume $\|b\|_\infty=o(1)$. For nonnegative $u$ put
$$
 T_b(u)=\frac1d\sum_p\exp\left(
 \tfrac12\sum_l b_l u_{p-l}-\|u\|_2^2/768\right).
$$
It suffices to have $T_b(u)\le1.12$ on the grid
$$
 \mathcal U=\{u\in\{0,1/L,\ldots,1\}^d:\ \sum_j u_j\le4L\}.
$$
Its cardinality is at most $(d+1)^{4L^2}=\exp(O(L^3))$, by encoding $4L^2$ unit tokens with an extra discard position.

Indeed given an input use the selector's $w_j=\lambda^2 x_j^2/\|x\|_2^2$ and $A=\sum_j\min(w_j^2,w_j)$, taking zeros on zero inputs. Let $v_j=\min(w_j,1)$. Then $\sum v_j\le4L$ and $\|v\|^2\le A$. For $S_j=\sum_{k<j}v_k$ and a common uniform $r\in[0,1)$ set
$$
 U_j=(\lfloor L(S_j+v_j)+r\rfloor-\lfloor LS_j+r\rfloor)/L .
$$
This is a distribution on $\mathcal U$ by telescoping, has mean $v$, and satisfies $\mathbb E\|U\|^2\le\|v\|^2+4$ since each variance is at most $v_j/L$. Jensen's inequality on each exponential gives $T_b(v)\le e^{4/768}\mathbb E T_b(U)$. In the selector exponent, replacing $v$ by $w$ and changing the penalty to $-A/384$ costs at most
$$
 \|b\|_\infty A/2 - A/384+\|v\|^2/768\le0
$$
eventually. Hence each input contributes at most $1.12e^{4/768}<5/4$ on average over shifts. This reduction is only for the proof. Preparation enumerates no grid points.

For example with $d=4$ and $L=5$, $v=(1,3/10,1/10,0)$ is the equal mixture of $(1,2/5,0,0)$ and $(1,1/5,1/5,0)$. The mean squared norm increases by just $1/50$. This illustrates the rounding step alone.

## Random directions and entry control

Use $e,\Delta,c,B=\Delta R$ from [the rational phase map](joint.md#the-rational-phase-map) and both stages of [the entry protection procedure](joint.md#protecting-the-entries), with the following change. At each step draw an independent vector $\rho$ of $d$ fair signs and make the move $z\gets z+\gamma v$, $v=M\rho$, $\gamma=L^{-100}$. No bank, potentials or choice of orientation is needed by the algorithm. The matrices $M$ and the marked rows depend on earlier moves. Here $v$ denotes a step direction, separate from the clipped weights above.

We give the probability estimates explicitly. For any row vector $a$ known before drawing the signs, $\mathbb E\exp(t a\rho)\le\exp(t^2\|a\|^2/2)$ conditionally by $\cosh x\le e^{x^2/2}$. Thus for a running sum of these increments the chance of absolute value reaching $h$ while the cumulative squared row norms are at most $V$ is at most $2e^{-h^2/(2V)}$. Indeed subtract $t^2/2$ times the cumulative variance bound in the exponent, stop at the crossing or the step limit, and use $t=\pm h/V$. All stopping times here are bounded.

We also use the following one-step bound for any symmetric $D$ fixed before the draw.
$$
 X=\rho^\top D\rho-\operatorname{tr}D,\qquad
 \mathbb E e^{tX}\le\exp(8t^2 d\|D\|_{2\to2}^2). \tag{1}
$$
Choose a subset $S$ by including each index independently with probability $1/2$. The off-diagonal sum $X$ equals the average over $S$ of $4\rho_S^\top D_{S,S^c}\rho_{S^c}$ for each fixed $\rho$. Apply Jensen, then condition on $S,\rho_S$ and use the linear bound with norm at most $4\sqrt d\|D\|_{2\to2}$. The subset is an analysis device.

At every step $\|M\|,\|R\|\le1$ in operator norm. The linear bound gives $\|v\|_\infty,\|Rv\|_\infty\le L^7$ except with probability at most $4d e^{-L^{14}/2}$ per step. Also, until leaving the cube,
$$
 |z^\top v|/d\le d^{-1/3},\qquad
 \left|\|v\|^2-\operatorname{tr}(MM^\top)\right|/d\le d^{-1/3}
$$
except with probability $O(\exp(-\Omega(d^{1/3})))$ per step by the linear bound and (1). These estimates hold together with probability $1-o(1)$ over the polylogarithmic number of steps. We always apply the estimates conditionally on the **past**, without conditioning a fresh direction on satisfying a cap.

**First stage.** Use the live set $F$, marked set $I$, contraction $M$, two counters $y_l,u'_l$, clock $\Xi$ and first-stage step limit in the joint proof. Abort this trial on either direction cap failing, leaving the cube, exceeding $\Xi=3$, exceeding $|I|=dL^{-20}$, any $|u'_l|\ge1$, or failing to reach $|F|\le d/L^3$ in time. Before stopping, $\operatorname{tr}(MM^\top)\ge |F|-|I|$. On the preceding likely events, one step increases $\|z\|^2/d$ by at least
$$
 \gamma^2(|F|/d-L^{-20}-d^{-1/3})-2\gamma d^{-1/3}
 \ \ge\ \gamma^2|F|/(2d).
$$
The direction cap and live threshold keep the step in the cube. Thus $\Xi\le2$ and there is enough time to reach the target if the other tests pass.

Each $y_l$ receives increments with conditional variance proxy at most $\gamma^2|F|/d$, and stops receiving them at $|y_l|\ge10^4\sqrt{\ln L}$. Up through clock three its marking probability is at most $2\exp(-10^8\ln L/6)$. Markov's inequality for the count shows that reaching more than $dL^{-20}$ marks before this clock limit has probability $o(1)$. For a marked row the squared norm of $R_{l,:}M$ is at most $L^{-10}$, so the accumulated proxy for $u'_l$ is at most $5000L^{-7}$. Even after summing over all $d$ rows the probability of a leakage crossing tends to zero. The overshoot in $y_l$ is at most $\gamma L^7$. This proves that this stage passes with probability $1-o(1)$ and keeps $\|Rz\|_\infty\le10^4\sqrt{\ln L}+2$.

**Second stage.** Write $z^0$ for the starting point, with $V(z^0)=\sum_j(1-(z_j^0)^2)\le d/L^3+2d/L^8$. Use $M=\operatorname{diag}(b_j')$ with $b_j'=\min(1,(1-|z_j|)/\gamma)$ for $32L/\gamma^2$ steps. Abort on cap failure, leaving the cube, any $|(R(z-z^0))_l|\ge1$, or $\sum_j\sqrt{1-z_j^2}>d^{-10}$ at the end. Here $\|v\|^2=\sum_j(b_j')^2=n_b$ deterministically and the cube is preserved. Telescoping $V$ and using the likely linear bound above gives at every prefix
$$
 \sum_{\text{steps}}\gamma^2 n_b/d
 \le V(z^0)/d+64 L\gamma^{-1}d^{-1/3}\le 3/L^3 .
$$
The left side bounds the accumulated proxy for each row of $R(z-z^0)$ by the entry bound on $R$. Thus the probability of a crossing while this holds is at most $2d\exp(-L^3/6)$. By [the square-root estimate](balance.md#finish-without-a-large-boundary-error), the expected final sum of square roots is at most $d e^{-16L}$ if we run all the steps regardless of abort tests. This bounds the chance of failing the final test on an otherwise successful trial by $d^{11}e^{-16L}=o(1)$.

Together these tests pass with probability $1-o(1)$. At every surviving point, $\|Bz\|_\infty=O(\Delta\sqrt{\ln L})=o(1)$. All tests cost $\widetilde O(d)$ per trial by the circuits in the joint proof.

## Why averaging over all shifts matters

Fix $u\in\mathcal U$. Use [equations (3)–(6) of the joint proof](joint.md#a-potential-for-a-quadratic-form) with the $d$ rows $u_{p-l}$, $\sigma=\|u\|^2$ and $\nu=\Delta^4\sigma/d$. Those estimates need only nonnegative weights at most one with mass at most $4L$. Define
$$
 E_u(z)=d^{-1}\sum_p e^{P_p(z)},\qquad a_p=e^{P_p(z)}/d.
$$
At every surviving point, $\max_p a_p\le d^{-1+o(1)}$ uniformly over the grid. Indeed $(c+Bz)_l^2-1=o(1)$ uniformly, so the unpenalized sum in $f$ is $o(L)$. The nonnegative corrections in $P$ cost $O((\Delta^2+\Delta^4)L)=o(L)$ by the bounds on $h,g$.

Stack the rows $g_p^\top$ and $G_p^\top$ from that proof into $A$ and $G$. Put $W_{pl}=u_{p-l}$, $Z=\operatorname{diag}(z)$, $D=I-Z^2$, $q=c+Bz$, and $K=W(B\circ B)$, where $\circ$ is entrywise multiplication. The definitions give
$$
 \begin{aligned}
 A&=W\operatorname{diag}(q)B-KZ,\\
 G&=A-2\alpha(A\circ A)Z
   +2\alpha\big[(W\circ(AD B^\top)) B-(K\circ A)D\big]
   -2\beta\nu\mathbf1 z^\top .
 \end{aligned} \tag{2}
$$
In particular $K_{pj}=2h_{pj}$. Each row and column sum of $W$ is at most $4L$, so $\|W\|\le4L$. Entrywise multiplication satisfies $\|X\circ Y\|\le\|X\|\|Y\|$ by restricting $X\otimes Y$ to the diagonal row and column indices. All matrix norms here are operator norms. Since $\nu d=O(L)$, (2) gives $\|A\|=O(L)$ and $\|G\|=O(L^2)$. Hence
$$
 \|\nabla E_u(z)\|=\|G^\top a\|\le d^{-1/2+o(1)}. \tag{3}
$$
Individual row gradients alone would not give this saving.

Write $v^\top H_u v=\sum_p a_p\mathcal Q_p(v)$ for the weighted quadratic term of [the one-step estimate](joint.md#one-simultaneous-step), with $H_u$ symmetric. Then
$$
 \|H_u\|\le d^{-1+o(1)} . \tag{4}
$$
For the $v^\top H_p v$ terms this follows from $\max_l\sum_p a_p W_{pl}\le4L\max_p a_p$, and the same bound works for the $W_{pl}^2$ in $R_v$. The diagonal terms obey it since $h_{pj},g_{pj}^2,\nu$ are $O(L^2/d)$ and $\sum a_p\le d^{o(1)}$. Finally the gradient squares contribute $G^\top\operatorname{diag}(a)G$, bounded by (2). These estimates explain the role of a complete cyclic orbit of **weights**, as distinct from trying a list of cyclic sign masks.

## All grid points at once

At a surviving history apply the conditional linear bound with (3), and (1) with $M^\top H_u M$ using (4). Except with probability $\exp(-\Omega(d^{1/4}))$ for large $d$, both
$$
 |\nabla E_u^\top v|\le d^{-1/3},\qquad
 v^\top H_u v\le\operatorname{tr}(M^\top H_u M)+d^{-1/3}.
$$
Also require $|G_p^\top v|\le L^9$ for each shift. By the individual $O(\sqrt L)$ norm bound in the joint proof, failure costs at most $2d\exp(-\Omega(L^{17}))$ per grid point. Union over $\exp(O(L^3))$ grid points and $O(L^{203})$ steps. With exception probability at most $\exp(-\Omega(L^{10}))$, the displayed estimates and the row caps hold for every grid point at every step before an abort. Conditioning on the past suffices since the bounds are uniform at any surviving point. The separate direction caps are enforced by the abort tests.

In the Taylor proof of joint equation (6), retain the first-order term for the positive move instead of averaging two orientations. The quadratic upper bound and the remainder estimates are unchanged. On a passing trial this gives
$$
 E_u(z+\gamma v)\le E_u(z)+\gamma\nabla E_u^\top v+
 \gamma^2 v^\top H_u v+O(\gamma^3 L^{75}) E_u(z).
$$
The trace is the expectation over the fresh signs given the past. The trace estimate after joint equation (6) bounds it from above by $O(L^{-15})E_u(z)$, since the marked count is within budget. Thus the additive error per step is at most $(\gamma+\gamma^2)d^{-1/3}$ and the multiplicative increase is at most $1+O(\gamma^2 L^{-15}+\gamma^3 L^{75})$. Across all steps the former sums to $o(1)$ and the latter multiplies to $1+o(1)$. The same initialization as in the joint proof gives $E_u(0)\le1+o(1)$ uniformly. Consequently $E_u$ ends at most $1+o(1)$ for every grid point on the stated event.

Round to nearest signs and perform [the exact orthogonal output calculation](phase.md#exact-orthogonal-output). The discarded corrections in $P$ are nonnegative, and the sign rounding changes $z$ by at most $d^{-10}$ in $\ell_1$. The squared relative entries of the output differ from the unrounded $q_l^2$ by $O(d^{-9})$, using the chirp and Cayley errors in the joint proof. This costs $O(Ld^{-9})$ in the exponents. Therefore $T_b(u)\le1+o(1)<1.12$ simultaneously. The entry and operator estimates follow from the entry tests and the phase construction. In particular $\|b\|_\infty=o(1)$ as required.

Run at most $L^2$ independent trials and use the first to pass the explicit tests. Report failure if none passes. One trial passes with probability at least $1/2$ eventually. The probability of no pass is at most $2^{-L^2}$. The probability that some passing trial lacks the simultaneous conclusion is at most $L^2\exp(-\Omega(L^{10}))$ by the preceding proof. The total charge is still $\widetilde O(d)$, including all directions and retries. Once $Q$ is frozen, each new bank uses the deterministic selector. Different banks may receive different masks.

This separates three choices. The supplied sign word is a premise. Random Fourier endpoint signs prepare a single orthogonal transform. Deterministic input signs then control each bank. The original [HS criterion](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) supplies an arbitrary sign Hadamard. Its transform cannot be replaced in that question.
