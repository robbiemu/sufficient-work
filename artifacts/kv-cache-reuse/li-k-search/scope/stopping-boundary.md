# Dense cases of Li's published stopping rule

Fix one head with \(N>0\) pool rows, a nonempty retained window, and \(q=0\). Then \(c^*=0\) and every original row has weight 1. The source uses exogenous keys, values and queries, with a fresh independent uniform per pool row shared over all levels. [Li, Sections 3 and 4.1](https://arxiv.org/html/2610.24991v1#S4.SS1)

**Default grid.** Li uses \(\tau_j=2^{-j/4}\), \(j=0,\ldots,160\). At its first level \(\tau_0=1\), every pool row is heavy and every tape must report all \(N\) identities. This lower bound applies even if values or an output estimate can be aggregated cheaply. Li discusses this example and a raised first threshold \(\max(1,D_4/s)\), where \(D_4\) is a sum of query-dependent upper weights computed from the linear scan. [Li, Section 4.3](https://arxiv.org/html/2610.24991v1#S4.SS3) · [Appendix B.5](https://arxiv.org/html/2610.24991v1#A2.SS5) · [Appendix F.3](https://arxiv.org/html/2610.24991v1#A6.SS3)

**Raised grid with one nonzero value.** Give one pool row a unit vector \(e\), and set every other pool and window value to zero. Consider any finite grid selected before the marks, including a grid started at an exact or approximate multiple of \(D\). Keep Li's value-scale empirical stopping formula and ordinary dense fallback. Suppose every testing level has \(\delta_j\le e^{-3}\), as on the reported 161-level grid. Then on every tape the reader acquires all \(N\) pool identities at a heavy level or takes the dense fallback.

To verify this, fix any \(\tau>1\). Every pool row is light. The known set consists of the nonempty zero-valued window, so \(c=0\), \(Q_R=Q_B=0\), and \(V_{\max}=1\). The estimate of the light second moment is \(\widehat Q_A=\tau X_*\), where \(X_*\in\{0,1\}\) indicates whether the unit row entered. In Lemma A.2(i) Li computes \(Q_A^{\rm lo}=y^2\) from

\[
 y^2+\sqrt{2bL}\,y=\max(0,\widehat Q_A-bL/3),\qquad
 b=\tau V_{\max}^2=\tau,\quad L=\log(1/\delta_j).
\]

Since \(L\ge3\) and \(\widehat Q_A\le\tau\), the right side is zero, including on tapes that sampled the unit row. Thus \(Q_A^{\rm lo}=0\) and the stopping scale \(M_{\rm lo}=0\). Meanwhile the positive range term \((2/3)\tau(V_{\max}+\|c\|_2)\log(2/\delta_j)\) forces the numerator of the error bound \(\beta\) to be positive. When its denominator lower bound is nonpositive the certificate is unavailable; a positive denominator yields \(\beta>0\). No such level passes \(\beta\le\varepsilon M_{\rm lo}\). At the first \(\tau\le1\), every row is heavy and sampled. If every threshold exceeds 1, Li's fallback reads the full pool. [Li, Section 4.3](https://arxiv.org/html/2610.24991v1#S4.SS3) · [Appendix A.1, Lemma A.2 and the \(b,L\) used for \(Q_A^{\rm lo}\)](https://arxiv.org/html/2610.24991v1#A1.SS1)

For any other valid \(\delta_j\in(0,1)\), this example still costs at least \((N-1)/4\) pool rows in expectation. The rare row has \(U_*>1/2\) with probability \(1/2\). Until a level with \(p=\min(1,1/\tau)\ge1/2\) is reached, no unit value has been seen and the same argument gives \(Q_A^{\rm lo}=0\), since \(\widehat Q_A=0\), with \(\beta>0\). If a level with \(p\ge1/2\) exists, each other row has probability at least \(1/2\) of being in this deterministic level's sample, independently of \(U_*\). Otherwise the exact fallback reads them all on that event.

In this instance \(D=n\), \(o=e/n\) and \(M=1/\sqrt n\). The zero vector has error \(M/\sqrt n\). This example sets a limit on the published empirical stopping formula and explicit reporting. A different output certificate can handle the very same input with a different cost. [Fixed-threshold HT certificate](one-level.md)
