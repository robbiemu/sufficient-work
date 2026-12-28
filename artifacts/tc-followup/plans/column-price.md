# Can a matching pay at one singular threshold?

Consider the [weighted support problem](weighted-planes.md) when the second spectrum is flat. At a switch, normalize its priced value to one. Find an exact guarantee for a first spectrum with arbitrarily many distinct amplitudes and angles. The [proposed dual estimate](../reviews/dual-price/matching.md) covers the two extreme switches. Try to bound
$$
                  e(M)+D(P)\ge\sum_i\min(a_i,1)w_i ,                       \tag{S}
$$
where $M=U\operatorname{diag}(a)R^\top$, $P=VV^\top$, $V^\top U=\operatorname{diag}(c_i)$ and $w_i=c_i+\sqrt{1-c_i^2}-1$. This stronger bound would suffice for one flat list.

For a column put $z_i=R_{ki}^2$, $L=(\sum z_i a_i^2)^{1/2}$, $A=\sum z_i a_i$. Complete the weights to sum one by adding a zero scale. Projecting the matrix onto $P,I-P$ gives a nuclear dual $G$. Each entry of magnitude above one belongs to a matching, and the sum of its overflows is at most $D(P)$. Assign each overflow to its column. For $L\le1$ this is enough. For $L>1$ the following scalar test would be enough,
$$
           (L-1)(L-A)+\sum_i z_i w_i(a_i-L\min(1,a_i))\ge0.              \tag{T}
$$
Use fixed $L$ to reduce to mixtures of two levels. Test necessity for this particular proof and cases outside it, using separate arguments if fruitful. A possible sharper method accounts for off-diagonal Gram entries between columns at different $L$. Keep claims about the [published question](https://arxiv.org/html/2609.05641v1#S10) tied to the specific coding contract.
