# A variance-aware 5% stopping certificate

Fix one query head, deterministic positive weights \(w_i\), values \(v_i\) in finite-dimensional Euclidean space, an exact window, and one independent ideal uniform \(U_i\) per pool row. Write \(D=\sum w_i\), \(N=\sum w_iv_i\), \(Q=\sum w_i\|v_i\|^2\), \(o=N/D\), and \(M=\sqrt{Q/D}\). Both new rules use Li's original threshold, sample and ratio estimator at each level. Each rule individually guarantees

\[
\Pr\{\|\widehat o-o\|>0.05M\}\le 0.05
\]

when it returns its first certified estimate or falls back to exact attention at the end of the grid. The probability is per head per call, conditional on the query and cache. Six heads may share the row uniforms. No independence across heads or levels enters the proof. A simultaneous six-head 95% statement would require a different failure allocation and replay. [Li, §§4.2–4.3 and Appendix A.1](https://arxiv.org/html/2610.24991v1#S4.SS3)

## Fixed threshold

Let \(H\) be the union of the entire window and the pool rows satisfying \(w_i\ge\tau\), and \(A\) the remaining pool rows. Use \(D_H,N_H,Q_H\) for the exact sums on \(H\), and \(c=N_H/D_H\). For \(i\in A\), let \(p_i=w_i/\tau\) and \(X_i=\mathbf1\{U_i\le p_i\}\). Write \(k=\sum_A X_i\), \(\widehat D=D_H+\tau k\) and \(\widehat o=(N_H+\tau\sum_A X_iv_i)/\widehat D\). The pool summary \(V=\max_{\rm pool}\|v_i\|\) bounds the light norms. Set \(R=V+\|c\|\).

For a budget logarithm \(L\), let \(C_-(x,L)\le x\le C_+(x,L)\) be the endpoints of the nonnegative means \(\mu\) satisfying

\[
 x\log(x/\mu)+\mu-x\le L .
\]

Use the continuous conventions at zero, including \(C_-(0,L)=0\) and \(C_+(0,L)=L\). If \(x=\sum_i X_i a_i\), with fixed \(0\le a_i\le1\), each one-sided endpoint fails with probability at most \(e^{-L}\) for \(\mu=\sum_i p_i a_i\). Indeed, the log moment-generating function is bounded by \(\mu(e^\lambda-1)\) for either sign of \(\lambda\). This follows from \(\log(1+z)\le z\) and \(e^{\lambda a}-1\le a(e^\lambda-1)\).

At a level with allocated budget \(\eta\), put \(L=\log(6/\eta)\). Build the following intervals from the observed light sample and \(H\).

1. Let \(\mu_\pm=C_\pm(k,L+\log 2)\). The two-sided event for \(\sum_Ap_i\) costs \(\eta/6\). Use any valid lower weights \(0\le l_i\le w_i\) on observed light rows and set
   \[
   d_-=D_H+\max\{\tau\mu_-,\sum_A X_i l_i\},\qquad d_+=D_H+\tau\mu_+ .
   \]
2. The lower event for \(Q\) costs \(\eta/6\). Set
   \[
   q_-=Q_H+\max\left\{\sum_A X_i l_i\|v_i\|^2,\;\tau V^2 C_-\!\left(\sum_A X_i\|v_i\|^2/V^2,L\right)\right\}.
   \]
   When \(V=0\), the pool contributes exactly zero to \(Q\) and \(q_-=Q_H\).
3. Form \(x=\sum_A X_i(1-l_i/\tau)\|v_i-c\|^2/R^2\). Set
   \[
   \sigma_+^2=\tau^2 R^2\min\{\mu_+,C_+(x,L)\}.
   \]
   The upper event costs \(\eta/6\). To see this, apply the scalar bound to the fixed true coefficients \(a_i=(1-p_i)\|v_i-c\|^2/R^2\). Their observed sum is at most \(x\) row by row and \(C_+\) is increasing. Also \(\sum p_i a_i\le\sum p_i\). Therefore \(\sigma_+^2\) upper-bounds the actual variance \(\sigma^2=\tau^2\sum_Ap_i(1-p_i)\|v_i-c\|^2\) on the count and upper-variance events.
4. The remaining \(\eta/2\) pays for one vector event. Let \(Z=\tau\sum_A(X_i-p_i)(v_i-c)\), \(B=\tau R\), and \(h(y)=(1+y)\log(1+y)-y\). For any fixed \(r>0\),
   \[
   \Pr\{\|Z\|\ge r\}\le2\exp\left[-\frac{\sigma^2}{B^2}h\left(\frac{Br}{\sigma^2}\right)\right].
   \]
   For a proof, use \(f(z)=\cosh(\lambda\|z\|)\). The radial and tangential eigenvalues of its Hessian are at most \(\lambda^2 f(z)\). Taylor expansion on \(z+t y\) and \(f(z+t y)\le f(z)e^{\lambda t B}\) give
   \[
   f(z+y)\le f(z)+\langle\nabla f(z),y\rangle+
       f(z)\frac{\|y\|^2}{B^2}(e^{\lambda B}-1-\lambda B).
   \]
   Take expectations over each independent mean-zero increment in turn and use \(1+t\le e^t\). Markov's inequality, \(\cosh a\ge e^a/2\) and the optimizing \(\lambda=B^{-1}\log(1+Br/\sigma^2)\) give the bound. Thus, except with probability \(\eta/2\), the vector norm is at most the deterministic radius for true \(\sigma^2\) with exponent \(\log(4/\eta)\). That radius increases with the variance, so the upper confidence limit from step 3 can replace the true variance on the intersection of the events. This justifies using the same sample in both steps.

The identity \(D(\widehat o-o)=Z-(\widehat o-c)(\widehat D-D)\) gives an observable test. Set

\[
r=\min_{d\in\{d_-,d_+\}}\{0.05\sqrt{d q_-}-\|\widehat o-c\|\,|\widehat D-d|\}.
\]

The minimized function is concave on the whole interval, so this \(r\) is at most its value at the true \(D\) on the events above. Certify if \(r>0\) and the vector exponent at \(r,\sigma_+^2,B\) is at least \(\log(4/\eta)\). Then \(\|Z\|+\|\widehat o-c\|\,|\widehat D-D|\le0.05\sqrt{DQ}\), as required. When \(R=0\), all pool values and the known numerator vanish, so the output is exactly zero. If the population variance vanishes, \(Z=0\) almost surely. A positive pool mass can still affect the denominator when \(V=0\) and the window numerator is nonzero.

The arm named \(\texttt{bennett}\) uses \(l_i=w_i\). The arm named \(\texttt{bennett_blind}\) uses \(l_i=0\). A certified lower score endpoint on each sampled light row would also meet the proof assumptions and would need its own stopping replay.

## Spending over thresholds

Keep \(j=0,\ldots,160\) and \(\tau_j=2^{-j/4}\). Let \(j_0\) be the first level at which \(D_{H_j}/\tau_j\ge1/0.05\). Each \(H_j\) and \(D_{H_j}\) depend only on the fixed weights and window. Exact candidate recovery finds every heavy row since its inclusion probability is one. Compute the anchor in ascending level order and use

\[
\eta_j=0.05\left(\frac{0.1}{161}+
            \frac{0.9}{32}\mathbf1\{j_0\le j<j_0+32\}\right).
\]

If no anchor exists, the bonus is zero. At most 32 bonuses apply, so the sum of budgets is at most 0.05 for every fixed input. Union over levels proves the stated per-head guarantee for the first certified level. Dense truth, current sample counts, future samples and the other heads' observations play no role in allocating the budgets. The dyadic Li control tests \(j=0,4,\ldots,160\) with four equal event allocations at each of its 41 tests. Comparisons between methods report separate fixed procedures.

## Example and boundary

With one known row \(w=1,v=1\), one light row \(w=1/2,v=-1\), and \(\tau=1\), the center is \(c=1\). The centered light contribution is \(Z=-2(X-1/2)\), with variance 1. Dropping \(1-p\) yields the proxy 2. As \(p\) approaches one from below, the actual variance tends to zero, while that proxy approaches 4.

With known window \(w=1,v=1\) and light row \(w=1/2,v=0\), a missed row gives \(\widehat o=1\), \(o=2/3\), and \(M=\sqrt{2/3}\). The error exceeds 5% despite the zero maximum pool value norm. The count and ratio terms must remain active for this case.

## Arithmetic and costs

The theorem concerns exact real weights, exact heavy/sample decisions and fresh independent ideal row uniforms. The replay uses BF16 operands, Float64 arithmetic, NumPy PCG64 and shared row uniforms. The receipt reports the observed RMS errors on the frozen panel. A finite-precision production guarantee would require accounting for the row randomness and rounding of dot products, exponentials, confidence inversions and comparisons.

Paid inputs include a score shift or pivot, exact scores and values for every window and heavy row, true sample membership, sampled values, a conservative pool value-norm maximum maintained at append time, and exact light scores for the variance-aware arm. The score-blind arm can accept proven light hits using their values alone. Producing these classifications, including all ambiguous rows and pivot search, belongs in the reader ledger. Sorting dense scores in this offline stopping replay supplies the exact member stream for comparisons. The charged end-to-end comparison uses a separate reader ledger.
