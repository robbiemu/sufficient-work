# First exact entry supplies a lower light weight

Use a single retained uniform \(U_i\) and a fixed score shift throughout one head's descending grid. Every member satisfies \(w_i\ge\tau_j U_i\) when present at level \(j\). If it first appears at \(e\), store the lower weight \(l_i=\tau_e U_i\). This remains valid throughout the traversal. When \(e>0\), absence at \(e-1\) gives
\[
    \tau_e U_i\le w_i < \tau_{e-1}U_i
       =2^{1/4}\tau_e U_i.
\]
Thus the stored lower weight exceeds \(2^{-1/4}w_i\) for those rows. A level-zero hit still supplies a lower bound with no positive uniform lower factor. With \(U_i=0.4\) and \(w_i=0.35\), the row first enters at \(e=1\), and the lower weight is about \(0.3364\).

In the [variance-aware test](proof.md), a larger valid lower weight increases the observed lower mass and squared-norm terms. It reduces the observable upper proxy for the centered Bernoulli variance. The concentration argument first bounds the statistic using the fixed true coefficients. Pointwise comparison with that statistic then lets the computed lower weight depend on the sample. Keep the original \(\tau_j\) estimator coefficient for light rows. When a row becomes heavy, move it into the exact part with its true weight. [Independent proof audit](stop-audit.md)

A reader with weight interval \([a_i,b_i]\) first tests the earliest potential entry \(e^+\) with \(b_i\ge\tau_{e^+}U_i\). If \(a_i\ge\tau_{e^+}U_i\), the exact entry is \(e^+\) and no earlier level could include the row. Otherwise consult its exact key at that potential entry if the traversal has reached it. An upper bound that reaches the current heavy threshold requires the exact key as well. These tests run per head before taking the union of physical reads. A group-level arrival or a merely possible entry cannot supply this lower weight. Skipping intermediate thresholds weakens the factor to the gap between the last checked absence and first checked inclusion. The ideal lazy clock also knows the row uniform at every true hit and can use this same lower weight. [Exact lazy retrieval](../kv-lazy-tree/proof.md)

The four-row oracle bounds each individual score by the largest score in its leaf. A coordinate box keeps a separate maximum for each coordinate. Two keys \((1,0)\) and \((0,1)\) with query \((1,1)\) both have dot product one, but the box's upper corner has dot product two. This explains why a smaller leaf can help the oracle while its coordinate box still opens many false candidates. [Paired cap receipts](joint.json.gz)
