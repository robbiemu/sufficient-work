# The discrepancy estimate needs no bound on individual entries

[The exponential tilt argument](bias.md#a-discrepancy-lemma) allows a small fixed excess in the row variances. Here we remove its entry bound, keeping the operator norm hypothesis. This is an existence theorem with a use in the scalar-probe model. The proof does not search the sign cube efficiently.

For sufficiently large $M$, let $\lambda=\sqrt{2\ln(4M)}$, $\epsilon=10^{-4}$ and $\kappa=1+\epsilon$. Suppose a real matrix $A$ of any finite width has $M$ rows with
$$
             \max_j\|a_j\|^2\le\kappa,\qquad \|A\|_{\rm op}^2\le M^{3/4}.
$$
Then there exists a signing with $\|AX\|_\infty<\lambda$.

Use the same induction, notation and equations (4)–(8) of [the proof](bias.md), which need no small entries. Keep the sharper bound
$$
      Z_S\ge (1-4M^{-.99955})^{|S|}\ge\exp(-8 M^{.00045}),
      \qquad \|u\|^2=O(M^{.00045}),
$$
since $(1-\epsilon)^2/\kappa^2>.99955$. The smaller power will pay for exceptional tests.

## Cap the positive argument of the moment bound

Apply (7) with coefficient $\min(b_i,(1-u_i)/\kappa)$ at each site. The remaining nonnegative coefficient can use the deterministic bound $X_i-u_i\le1-u_i$. Thus (8) holds with $H_s$ replaced by the sum over coordinates of
$$
   f(t)=-t+(1+u)b(t)+\tfrac{\kappa}2 b(t)^2
           -\tfrac{\kappa}2\left(b(t)-(1-u)/\kappa\right)_+^2 ,
 \qquad b(t)=\tfrac12\ln\frac{e^{2t}+u}{1+u},
$$
where $0\le u\le1$ denotes a single coordinate. Write $p=b'(t)$, so $b''=2p(1-p)$. The function $f$ is continuously differentiable and piecewise twice differentiable, with $f(0)=f'(0)=0$.

* For $t\le0$ no cap is needed. Then $f''\le\kappa p^2+2(1+u)p(1-p)$. This upper bound increases for $0\le p\le1/(1+u)$, since its derivative at the right endpoint is nonnegative and the quadratic is concave. Hence $f''\le\kappa+u^2/(1+u)^2\le1.2501$.
* Above the cap $f''=2b''\le1$. For $t>0$ below it,
$$
     f''=\kappa p^2+2(1+u+\kappa b)p(1-p)
             \le\kappa p^2+4p(1-p)\le 4/(4-\kappa)<1.334 .
$$
  On that interval $p\ge1/2$, so $b'''\le0$. Consequently $f'''\le 3\kappa p b''\le8\kappa/9$. Starting at $f''(0-)\le1.2501$ this gives $f''\le1.304$ on $[0,.06]$ wherever defined.
* The cap is reached by $t=1.4$ since $b(t)\ge t-(\ln 2)/2$. For $.06<t\le1.6$ the average of $f''$ with density $2(t-x)/t^2$ on $[0,t]$ is at most
$$
        1.334-.030\left(2(.06/1.6)-(.06/1.6)^2\right)<1.332 .
$$
  At $t\ge1.6$, the mass beyond $1.4$ is at least $(1-1.4/1.6)^2$, giving a saving of at least $.334/64>.002$ from $1.334$.

Thus $f(t)\le1.332t^2/2$ for all $t$.

## Pay for the changes

Declare test $j$ exceptional when $\sum_i a_{ji}^2 u_i^2>10^{-6}$. There are $O(M^{.75045})$ such tests by the column norms. On them use the capped version of (8) at $s=\ell/(1.332\kappa)$ for both test orientations, with $\ell=(1-\epsilon)\lambda$. The normalized loss per test is at most
$$
         6 e^{-\ell^2/(2\cdot1.332\kappa)}
              \le 6 M^{-.7505}.
$$
Indeed $(1-\epsilon)^2/(1.332\kappa)>.7505$. Thus their combined cost tends to zero.

On the remaining tests keep **the original uncapped** $b,H_s$. For nonpositive $t$ use the earlier derivative estimate. For $t\ge0$, $b''\le2u$ and $b(t)\le t$. So $-t+(1+u)b(t)\le2u t^2$ by integration from zero. Combining both signs gives
$$
 H_s\le s^2\left(\kappa\|a\|^2+4\sum_i a_i^2u_i\right)/2\le1.01 s^2/2
$$
by Cauchy–Schwarz. The cost estimate (10) still holds up to a factor $M^{o(1)}$. Indeed $|t_i|\le\sqrt\kappa\lambda$ and the conditional flip probabilities satisfy
$$
     p_i\le u_i e^{2|t_i|},\qquad
     |(1+u_i)p_i-u_i|\le 2u_i |t_i|e^{2|t_i|}.
$$
Thus the variance, mean error and norm of $(a_i p_i)_i$ used in that proof each lose at most a constant times $e^{2\sqrt\kappa\lambda}=M^{o(1)}$. The bound on $\|b\|_2$ is unchanged. At $s=\ell/1.01$ the same summation as in [the loss calculation](bias.md#summing-the-losses) gives $O(M^{-.04+o(1)})$. This closes the induction.

## A uniform margin for diffuse banks and an obstruction to a universal margin

For sufficiently large $M=md$, let $P$ be any raw order-$d$ sign Hadamard and let $x_i$ be real inputs of norm one or zero. Stack the matrices $\sqrt\kappa P\operatorname{diag}(x_i)$. Its row norm squares are at most $\kappa$, and its column Gram is diagonal. Thus
$$
       \kappa d\max_j\sum_i x_{ij}^2\le (md)^{3/4}
       \quad\Longrightarrow\quad
       \min_s\max_i\|P\operatorname{diag}(x_i)s\|_\infty
                       <\sqrt{2\ln(4md)/\kappa}.                       \tag{1}
$$
For example this gives a fixed factor of slack for a single normalized indicator on at least $\kappa d^{1/4}$ sites. The small gain is independent of $d$. This is a statement about the optimum, with no charged selection bound.

Even on Walsh, no such **fixed** gain holds for all inputs. Here is an elementary comparison. Put $d=2^r$, $k=r^3$ for large $r$, $\delta=r^{-1/3}$. In the sign cube of length $k$, take the cap
$$
                 \sum_j s_j\ \ge\ (1-\delta)\sqrt{2k\ln(4d)} .
$$
Its uniform mass $\alpha$ satisfies $\ln\alpha\ge-(1-\delta)^2\ln(4d)-O(\ln k)$. To see this, take the first sum value $h$ meeting the threshold with parity $k$. The probability of that sum alone is at least $(k+1)^{-1}\exp(-kD)$ where $D$ is the divergence of a coin of mean sign $h/k$ from a fair one. Indeed the count is a mode for the biased coin. Expansion gives $kD=h^2/(2k)+O(h^4/k^3)$ and the remainder tends to zero.

Choose $r$ sign words of length $k$ as generators of translates of the cap under pointwise multiplication. The first $r_0=\lceil\log_2 k\rceil$ words just give different binary addresses to the $k$ sites. For each further word double the set of translates by including their products with it. If the uncovered fraction was $u$, a uniform word leaves mean uncovered fraction $u^2$, so some word does at least that well. The final fraction is at most
$$
      (1-\alpha)^{2^{r-r_0}}\le e^{-\alpha 2^{r-r_0}}<2^{-k}
$$
eventually, since $\delta r\gg\ln k$. Every word is covered. Read the $k$ distinct columns of generator signs as binary labels for columns of the raw Walsh matrix $W_d$. Its restricted rows are exactly the products of subsets of the $r$ generators, allowing multiplicities. The normalized indicator of those columns therefore forces peak at least $(1-\delta)\sqrt{2\ln(4d)}$ for every signing. This explains why the dispersion condition in (1) cannot simply be omitted.
