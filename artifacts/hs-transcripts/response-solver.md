# Evaluating a filtered response with bounded products

In the [large request](linear-response.md#one-large-request-and-one-small-repair), separate choosing the common signs from evaluating the responses. Suppose both $A$ and $A^\top$ admit exact products on polynomially bounded integer vectors in $\widetilde O(d)$ deterministic scalar probes including setup. Write $H=A/\sqrt d$.

For **any polylogarithmic bank** on $[d]$, a cap on the weights makes the evaluation step cost $\widetilde O(d)$ probes. This uses tighter linear tests on the capped rows. For larger banks we give a variant where the selector can also specify a short sequence of input labels. A different method retains the original form of the linear tests for one weighted input or two classes of larger banks.

For these solvers, the weighted inputs $f_i$ have norm at most one and $\sqrt d\,|f_{ij}|\le K$ for polylogarithmic $K$. Zero-weight tests are allowed. Use the parameters $B,\eta,\xi$ of the large request, and take $n\le 2d$ inputs. A [separate rounding argument](#a-small-alphabet-on-arbitrary-supports) drops the entry bound when the selector reports a coarse response. Computation between probes is unrestricted. Finding the signs and justifying the count in the [sharp reduction](linear-response.md) remain separate problems.

## Capping before solving

Write $a_{ip}=f_i\odot A[p,:]$. Given subprobability weights $w_{ip}$, set
$$
 \gamma=(B/\eta)^2,\quad \tau=\xi d/\gamma,\quad
 c_{ip}=\min(1,\tau w_{ip}),\quad
 J=\sum_{ip} c_{ip}a_{ip}a_{ip}^\top,\qquad P=(I+\gamma J)^{-1}.
$$
Call a row heavy if $c_{ip}=1$. Give the selector the prescribed diagonal sign modulations $D_l$ from the large request, choosing their list as below. Ask only for signs $s$ such that the exact vectors $v_l=P D_l s$ satisfy
$$
 |v_{lj}|\le B,\qquad |a_{ip}^\top v_l|\le B\|f_i\|_2,\qquad
 |a_{ip}^\top v_l|\le \eta/2\quad\text{on heavy rows}.
$$
These are still loose linear tests in $s$. Indeed $\|P\|\le1$ and
$$
 \|P a_{ip}\|_2^2\le \|PJP\|\le 1/(4\gamma)
                 \qquad\text{on heavy rows},
$$
by positive semidefinite order and $x/(1+x)^2\le1/4$. Thus the last bound allows at least $B$ times the coefficient norm too. For a known table fair signs pass all tests with positive probability for $B\ge10\ln(2d)$ and a polylogarithmic list at large widths.

Let $G_0$ be the original weighted quadratic on the light rows and $G$ that on all rows. The two matrices
$$
         P G_0 P,\qquad (I-P)^2/(\xi d)
$$
have operator norm at most $1/(\xi d)$. For the first use $G_0\preceq J/\tau$. Their traces are at most $\operatorname{tr}G$ and one, respectively, since $\operatorname{tr}(I-P)^2\le\gamma\operatorname{tr}J\le\gamma\tau$. With $E$ the log count of the remaining tables, the [same modulation estimate](linear-response.md#a-uniform-estimate-even-when-the-signs-depend-on-the-list) with list length $\lceil32(E+d+2)/(\eta^2\xi d)\rceil$ therefore gives
$$
 \overline{v_l^\top G v_l}\le\operatorname{tr}G+\eta+\eta^2/4,\qquad
 \overline{\|v_l-D_l s\|_2^2}\le2\xi d .
$$
The heavy rows cost at most $\eta^2/4$ by the extra tests. Thus the same coordinate repair and walk apply. Even replacing $4\eta$ by $5\eta$ in the average excess before the repair costs at most $27\eta$ after mixing.

For each $i$, the matrix of rows $a_{ip}^\top$ is $H\operatorname{diag}(\sqrt d f_i)$, of norm at most $K$. Hence $0\preceq J\preceq nK^2 I$. For $n$ polylogarithmic use the [iteration below](#precision-and-probe-count) with identity preconditioner. Every application needs only $n$ products each way. This also works for larger $n$ whenever a polylogarithmic upper bound on $\|J\|$ is available.

## One sequence for a larger bank

Here is an alternative signing request for arbitrary $n$. In addition to the signs ask for a sequence of $\widetilde O(n)$ labels in $[n]$. The sequence may depend on the table. The tests for each fixed sequence are linear in $s$ and can be evaluated in $\widetilde O(nd)$ probes. We do not know how to find such a sequence deterministically at that cost from products alone.

Stack the blocks $R_i$ with rows $\sqrt{\gamma c_{ip}}a_{ip}^\top$ into $R$, so $R^\top R=\gamma J$. For each right hand side $b=D_l s$ start with $z=0$, $x=b$. On label $i$ set
$$
  h=(R_i x-z_i)/L_0,\qquad z_i\leftarrow z_i+h,\qquad
  x\leftarrow x-R_i^\top h,\qquad L_0=1+\gamma K^2.
$$
Use the same sequence of $\lceil100 nL_0\ln d\rceil$ labels for all right hand sides. Require the final $x$ to satisfy the loose tests above with $B$ and $\eta/2$ doubled, and all coordinates of $(I+\gamma J)x-b$ to have magnitude at most $d^{-10}$. These residual tests imply $\|x-Pb\|_2\le d^{-9}$, enough for the reduction. More precisely use the estimate on $P G_0 P$ for $Pb$ and the heavy bound on $x$. The two vectors change any unit projection by at most $d^{-9}$, hence change its square by $O(Bd^{-9})$ here. Use $2B$ for the loose bounds in the walk and keep the original small repair. The weight error is then at most $8\eta/100$, within the $5\eta$ budget.

To see existence, the iteration maintains $x=b-R^\top z$ and takes a block gradient step on
$$
           \Phi(z)=\tfrac12\|z\|_2^2+\tfrac12\|b-R^\top z\|_2^2 .
$$
At its minimizer $z_*$ we have $b-R^\top z_*=Pb$. Each diagonal Hessian block is bounded above by $L_0 I$, so label $i$ decreases the objective by at least $\|\nabla_i\Phi\|_2^2/(2L_0)$. The full Hessian dominates the identity, giving $\|\nabla\Phi\|_2^2\ge 2(\Phi-\min\Phi)$ by diagonalization. A uniform independent label therefore contracts the expected gap by a factor at most $1-1/(nL_0)$. For every unit $b$, the initial gap is at most $1/2$ and the final squared response error is at most twice the final gap. Sum over coordinate right hand sides. Some single sequence has squared Frobenius error at most $d^{-99}$ as a linear map from $b$ to $x$ compared with $P$. Since $\|I+\gamma J\|\le 1+n\gamma K^2$, it passes the residual tests for every signed $b$ at large widths. For this sequence choose fair signs as above. The projection error also scales with $\|f_i\|_2$, so the doubled loose bounds suffice even for tiny inputs. The uniform estimate uses the exact $P$ and already holds for every $s$, with no union over sequences.

Each label uses one product each way. For clarity, implement both block applications with Euclidean error at most $d^{-40}$. For large widths there are at most $d^2$ labels and $\|R\|\le d$. The defect in $x=b-R^\top z$ accumulates only the transpose application errors, hence is at most $d^{-38}$. Each update of $z$ differs from the ideal block step at its current point by at most $2d^{-37}$ in Euclidean norm. The ideal step is nonexpansive in the norm of $I+RR^\top$ by the objective decrease applied to differences. Converting into that norm costs at most $2d$, and converting back costs at most one. Thus $z$ stays within $4d^{-34}$ of the exact iterate, giving error below $d^{-30}$ in $x$. Exact iterates are polynomially bounded by the initial objective. This proves the evaluation bound, including the final residual check by all $n$ blocks. If comparing computed values one can allow a further $d^{-15}$ tolerance in residuals and coordinates and $d^{-15}\|f_i\|_2$ in projections, evaluating nonzero projections after normalization.

Only $O(\log d)$ bits are needed to specify the sequence. For a fixed public request, Markov's inequality gives probability at most $d^{-39}$ of Frobenius error above $d^{-30}$ for each table. Some list of $d^3$ sequences covers every table by a union bound over at most $2^{d^2}$ tables. Choose one such list by exhaustive search. Its index can even be the first $\lceil3\log_2 d\rceil$ bits of $s$. Matching one good index has inverse-polynomial probability, while the loose tests on the exact inverse fail with superpolynomially small probability for $B\ge10\ln(2d)$. This last formulation uses linear tests conditional on the prefix. It leaves the choice of a successful index to the selector.

## One chosen index without a count assumption

Here is a corollary of the [small-witness argument](small-witness.md#it-suffices-to-return-one-response-selected-by-correlation). Use only **full-coordinate** capped requests, $g\le d^4$, with the parameters of the large request and $K\ge\sqrt2$. Ask for $s$ and one index $l$ satisfying the loose tests only at that index, with
$$
 \langle D_l s,P D_l s\rangle\ge
       \frac1g\sum_{j=1}^g \langle D_j s,P D_j s\rangle-\eta\xi d .
$$
For polylogarithmic $n$ use the exact loose tests. For general $n\le 2d$ also ask for the sequence index above and use its doubled tests and residual bound at $l$. The correlation comparison always uses the exact $P$. No responses have to be reported. On a known table choose signs passing all loose tests and then a maximizing $l$. The same existence estimates hold for polynomially many modulations.

Suppose this costs $\widetilde O(nd+(nd)^\delta(gd)^{1-\delta})$ deterministic probes for some fixed $0<\delta\le1$ on all dyadic widths. Then sharp HS costs $\widetilde O(md)$ probes for normalized banks with $\sqrt d\,|u_{ij}|\le K$. The polylogarithmic version needs the primitive for $n\le 2m$ and gives this conclusion for polylogarithmic $m$. The general version covers all bank sizes. At $g=1,w=0$ the normalized half-indicator gives the [product implication](list.md) in both orientations.

Indeed write $G_c=J/\tau\preceq G$. Then $P=(I+\xi d G_c)^{-1}$. On a hard promise of depth $Q$ and log size $E\le d\ln 2+2Q\ln d$, apply the modulation estimate to $G_cP$, with trace at most $t=\operatorname{tr}G$ and norm at most $1/(\xi d)$. The list length above gives $gd=\widetilde O(d+Q)$. The comparison yields, for $b=D_l s$ and $v=Pb$,
$$
 v^\top G_c v+\|v-b\|_2^2/(\xi d)
   =(d-\langle b,v\rangle)/(\xi d)=b^\top G_c P b\le t+2\eta .
$$
Hence the squared distance is at most $2\xi d$. Restoring $G$ costs at most $\eta^2+o(\eta)$ by the heavy tests and the response precision. The same diagonal estimate gives at most $5\eta$ mean excess before the small repair. Obtain that repair with $g=1,w=0$ by padding the restricted inputs with zeros and keeping signs only on the repair set. Their entry bound is unchanged. This uses no inverse on a proper subset. Only one response per request is evaluated, adding $\widetilde O(nd)$ probes. The [same depth inequality](small-witness.md#sufficient-condition-at-arbitrary-bank-size) now applies. This leaves the correlation comparison open and does not extend the entry bound to arbitrary normalized banks.

## A small alphabet on arbitrary supports

Here return to the **uncapped** [small-witness requests](small-witness.md#sufficient-condition-at-arbitrary-bank-size) on $k$ positions with their $\eta,\xi$, $\theta=\xi k$ and $P=(I+\theta G)^{-1}$. No $K$ is assumed. We use only $\operatorname{tr}G\le1$ and $G_{jj}\le2/k$, the latter ensured by choosing the support there. Replace each requested response at $b=D_l s$ by a grid vector $u$ satisfying
$$
 \|u\|_\infty\le 2B,\quad |a_{ip}^\top u|\le 2B\|f_i\|_2,\qquad
 \|r\|_2\le\zeta\sqrt k,\quad
 r=(I+\theta G)u-b,\qquad \zeta=\eta\xi/100 .
$$
The grid can have inverse-polylogarithmic spacing, hence a polylogarithmic alphabet. Keep the separate zero-filter case $u=b$ for product extraction.

If these requests for $1\le k\le d$, $g\le d^4$ cost $\widetilde O(nd+(nd)^\delta(gk)^{1-\delta})$ deterministic probes for fixed $0<\delta\le1$, the same sharp $\widetilde O(md)$ conclusion follows for **all** normalized banks. In the one-index case keep the exact correlation comparison (5) there. In the all-response case choose the largest reported $\langle b,u\rangle$. Since $u-Pb=Pr$, each estimated correlation has error at most $\zeta k$, so this choice satisfies (5) as well. Completing the square gives
$$
 u^\top Gu+\|u-b\|_2^2/\theta
   = b^\top GP b + r^\top P r/\theta .
$$
The uniform modulation bound and (5) put the first term at most $\operatorname{tr}G+2\eta$. The residual adds at most $\zeta^2/\xi\le\eta$. Thus the selected energy is at most $\operatorname{tr}G+3\eta$ and squared distance at most $2\theta$. The same diagonal, coverage and depth estimates apply with $2B$ used for the walk and its weight precision. The selection of an index from a reported list uses no extra product per modulation.

**Why the grid suffices.** Start with exact responses satisfying the original loose tests, which exist by fair signs for $B\ge10\ln(2d)$ at large widths. In the one-index case take a maximizing index before rounding. We show that any fractional $z\in[0,1]^k$ can be rounded to $y\in\{0,1\}^k$ with $e=y-z$ satisfying, for $L=\ln(2d)$ and an absolute $C$,
$$
 \|Ge\|_2\le C L/\sqrt k,\qquad
 |a_{ip}^\top e|\le C L^{3/2}\|a_{ip}\|_2 .
$$
Apply this to the fractional parts of $Pb/h$ for a reciprocal integer $h$ of order $\zeta/L^2$ with sufficiently small constant. Then $u=Pb+h e$ has residual norm at most $h\sqrt k(1+C\xi L)$ and meets all the doubled tests.

At a stage with $m$ active coordinates $J$, put $p=\lfloor m/3\rfloor$. Restrict increments $v$ on $J$ to be perpendicular to the first $p$ right singular vectors of $(G^{1/2})_{:,J}$ and require $G^{1/2}v$ perpendicular to the top $p$ eigenvectors of $G$. Take both orders decreasing. The squared Frobenius norm of the restricted matrix is at most $2m/k$, so
$$
 \|Gv\|_2^2\le \frac{1}{p+1}\frac{2m}{k(p+1)}\|v\|_2^2
                  \le\frac{18}{mk}\|v\|_2^2 .
$$
The first factor uses $\operatorname{tr}G\le1$.

Initially and after each step freeze positions within $a\sqrt k$ of either endpoint, $a=d^{-4}$, leaving them in place. Until at most $5m/6$ positions remain active, take increments $a\Pi\sigma$ for fresh fair signs $\sigma$ and orthogonal projection $\Pi$ onto the restricted space with frozen positions zeroed. The rank is at least $m/6$ before stopping, and every step stays in the cube. Stop also at $N=\lceil48/a^2\rceil$ steps. Expected squared displacement is the sum of expected squared steps by conditional centering. It is at most $m$, while each moving step has conditional second moment at least $a^2m/6$. Thus the probability of missing the target count is at most $1/8$. For each unit test the stopped displacement has moment generating function at most $\exp(Na^2t^2/2)$ by conditioning one step at a time. A union bound over at most $2d^2$ normalized tests gives a successful stage with all test displacements $O(\sqrt L)$. Its total displacement lies in the initial restricted space and has norm at most $\sqrt m$, so its image under $G$ has norm at most $\sqrt{18/k}$. Summing over $O(L)$ stages and moving frozen positions to their endpoints at the end, at additional norm cost at most $ak$, proves both bounds. This is an existence argument for the responses on a given table.

## An alternative retaining the original linear tests

The next method uses the original filter with small changes to its inputs. There are no tighter tests on heavy rows and no label sequence.

### Giving the amplitudes a floor

Set $\alpha=\eta/(1000 B^2)$ and replace each weighted input by
$$
 \widetilde f_{ij}
  =\operatorname{sgn}(f_{ij})\frac{\max(|f_{ij}|,\alpha/\sqrt d)}{1+\alpha}.
$$
Signs at zeros are free. Each new vector has norm at most one by the triangle inequality, the same upper envelope, and distance at most $2\alpha$ from $f_i$. Include $f_i$ and $f_i-\widetilde f_i$ with zero weights in the same request, keeping the other zero-weight tests. Use the new weighted vectors both for choosing the modulations and for the inverse. The number of inputs grows by a constant factor. If this takes the bank above $2d$, the original bank had size $\Omega(d)$ and can pay for a full scan.

For $a(f)=f\odot A[p,:]$ and $\Delta(a,v)=(a^\top v)^2-\sum_j a_j^2v_j^2$, the exact loose tests imply
$$
 \left|\Delta(a(f_i),v)-\Delta(a(\widetilde f_i),v)\right|
 \le 2 B^2\|f_i-\widetilde f_i\|_2
               (\|f_i\|_2+\|\widetilde f_i\|_2)
 \le 8B^2\alpha .
$$
Factor the difference of squares for the projections and apply Cauchy–Schwarz to the diagonal difference. Thus the original average excess bound $4\eta$ in the large request can be replaced by $5\eta$, even allowing the same $d^{-6}$ response errors at sufficiently large widths. The coordinate estimate uses the new filter throughout. Use the original inputs for the small repair, whose inverse is the identity. The final mixture costs at most $27\eta$ in mean excess, within the budget there. This argument never approximates the inverse for the original inputs by the modified one.

### The linear system

Use $\tau=\xi d$ as in the original request. Factor $\sqrt d\,\widetilde f_{ij}=F_{jj}r_{ij}$ with $F$ diagonal,
$\alpha/2\le |F_{jj}|\le K$ and $|r_{ij}|\le1$. One choice uses the largest absolute amplitude at each coordinate for $F_{jj}$. Put
$$
 Z_i=H\operatorname{diag}(r_i),\quad D_i=\tau\operatorname{diag}(w_{ip})_{p=1}^d,
 \quad T=\sum_i Z_i^\top D_i Z_i,\quad L=F^{-2}+T .
$$
For any signed right hand side $b$ the desired response is
$$
              (I+FTF)^{-1}b=F^{-1}L^{-1}F^{-1}b .                   \tag{1}
$$
In particular $0\preceq T\preceq d I$ since $\tau\le d$ and the weights sum to at most one. A product by $L$ needs at most $n$ transforms each way, with rounding as below.

With one weighted input take $F_{jj}=\sqrt d\,\widetilde f_{1j}$ and $r_1=\mathbf1$. For the preconditioner $M=I+T$,
$$
 M^{-1}=H^\top (I+D_1)^{-1}H,\qquad
                  K^{-2} M\preceq L\preceq 4\alpha^{-2} M .          \tag{2}
$$
Thus a polylogarithmic number of products suffices. For instance at $d=4$, take $f_1=((1+\alpha)/2,0,0,0)$, positive signs at zeros and uniform weights $1/4$. Take $K\ge2$. Then $F=\operatorname{diag}(1,\delta,\delta,\delta)$ for $\delta=\alpha/(1+\alpha)$ and $D_1=\xi I$. The eigenvalues of $M^{-1}L$ are $1$ and $(\xi+\delta^{-2})/(1+\xi)$. The floor avoids the loss at tiny $\delta$ in this method.

### Two extensions

**Small blocks.** Suppose $H T H^\top$ is block diagonal on a known partition of the outputs with largest block size $b_0=\mathrm{polylog}(2d)$. The entries can be unknown. For instance it suffices that every positively weighted row of $Z_i H^\top$ be supported in one block. For inputs with common absolute amplitudes choose the signs at zeros consistently with their sign modulations and take $F$ positive. Then $r_i$ are signs. If each modulation permutes the rows of $H$ up to signs, singletons work. On Walsh tables these include all character modulations.

Keep (2)'s comparison with $M=I+T$. Obtain $H T H^\top$ to any inverse-polynomial accuracy in $b_0$ applications. For slot $h$ send the indicator of the $h$th positions of all blocks having that slot. Each block returns its own column. Symmetrize the reconstructed blocks. Application errors at most $\delta$ in Euclidean norm give operator error at most $\sqrt{b_0}\delta$ by the Frobenius bound. Below error $1/2$ the inverse after adding the identity has norm at most two and differs from the true inverse by at most twice the operator error, by the inverse difference identity. Conjugate by $H$ to apply $M^{-1}$.

**Well-conditioned heavy rows.** Alternatively choose a known index set $R$ with $\lambda_{ip}=\tau w_{ip}\ge1$ there and
$$
      \sum_i\max_{p:(i,p)\notin R}\lambda_{ip}\le C_0
$$
using zero for empty maxima. Stack the corresponding rows of $Z_i$ into $Z$, and suppose $c I\preceq ZZ^\top\preceq C I$ with $1/c,C,C_0$ bounded by known polylogarithms. For sign modulations each row is unit, so absolute inner products at most $1/(2|R|)$ between distinct selected rows suffice by the row sum bound. For example with two sign modulations having cross inner products of magnitude $1/\sqrt d$, any $\lfloor\sqrt d/2\rfloor$ rows meet the Gram condition. The selected weights must still satisfy $\lambda_{ip}\ge1$ and the omitted weights must meet the cost bound.

Write $D$ for the selected diagonal weights $\lambda_{ip}$ and use
$$
 M=I+Z^\top D Z,\qquad M^{-1}=I-Z^\top(D^{-1}+ZZ^\top)^{-1}Z .
$$
The identity follows by multiplication. The middle system has spectrum in $[c,1+C]$ and needs only products by $Z,Z^\top$ and a diagonal, so it can be solved with identity preconditioner. For empty $R$ use $M=I$. The omitted terms in $T$ have norm at most $C_0$, giving
$K^{-2}M\preceq L\preceq(4\alpha^{-2}+C_0)M$. This condition can fail even with two identical weighted rows. The small-block method can still apply in that case.

## Precision and probe count

We detail the iteration to account for errors in the preconditioner. For a vector of polynomial norm round after multiplying by an integer $N$, use an exact bounded-integer product and divide by $N\sqrt d$. Orthogonality bounds the Euclidean error by $\sqrt d/N$ in either orientation. This gives any fixed inverse-polynomial precision with polynomial $N$. All individual linear maps above have polynomial norm, so a fixed number of compositions and polynomially many summands can use a larger fixed exponent. The block reconstruction has the explicit perturbation bound above.

In general suppose $a M\preceq L\preceq b_* M$ for positive definite systems with $b_*/a$ polylogarithmic. Start at zero and iterate
$$
      x\ \longleftarrow\ x+b_*^{-1}M^{-1}(q-Lx)
$$
to solve $Lx=q$. The exact step contracts error by $1-a/b_*$ in the $M$ norm by diagonalizing $M^{-1/2} L M^{-1/2}$. Choose fixed $k\ge1$ with $d^k$ bounding $b_*^{-1},b_*/a,\|q\|_2$ and the operator norms of $L,M$ and their inverses. For Euclidean target $d^{-r}$ take
$$
    \left\lceil (b_*/a)(r+4k+3)\ln d\right\rceil
$$
steps with Euclidean update errors at most $d^{-(r+3k+3)}$. The initial $M$ norm error is at most $d^{3k}$. The accumulated $M$ norm error from rounding is at most $(b_*/a)d^k d^{-(r+3k+3)}$. Converting back costs at most $d^k$, giving the target for $d\ge2$. The same bounds keep all iterates polynomial, so applications of $L$ and $M^{-1}$ to precision $d^{-(r+6k+5)}$ suffice by the triangle inequality.

Apply this estimate first to any inner system and then to $L$. The fixed nesting depth keeps all precision exponents constant and the number of iterations polylogarithmic. Precision $d^{-8}$ in the solve in (1) suffices for $d^{-6}$ after the last diagonal at large widths. A polylogarithmic list of right hand sides therefore costs $\widetilde O(nd)$ probes. These estimates concern the full-coordinate request. Restricting an arbitrary transform to a smaller support can destroy the diagonalization in (2).
