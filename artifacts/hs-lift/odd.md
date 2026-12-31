# One score in odd binary width

The [quadratic guarantee](score.md) holds also for $n=2^{2l+1}$, using the [same seed](bent.md) at $N=2M$ with Walsh peak $\sqrt{2n}$. Intersect this score event with any event of probability $1-o(1)$ under the same law.

Let $e$ be a fixed nonzero displacement and $D_e=n^{-1}\sum_z q_z q_{z+e}$. In split coordinates write $e=(u,v)$. For $v=0$, $D_e=0$ by frequency balance. Otherwise
$$
 D_e=\frac2N\sum_{\{y,y+v\}:\ \pi(y)=\pi(y+v)}
         \epsilon_y\epsilon_{y+v}(-1)^{u\cdot\pi(y)}.
$$
The pairs of common frequency form a uniform perfect matching. The number of edges shared with the fixed matching for $v$ has bounded fourth moment. Indeed the falling factorial moment of order $1\le j\le4$ is
$$
  (N/2)_j/[(N-1)(N-3)\cdots(N-2j+1)].
$$
Averaging the signs and using $\Pr(v\ne0)=M(N-1)/(n-1)$ gives
$$
   \mathbb E D_e^4=O(n^{-2}),\qquad
   \mathbb E D_e^2=\Pr(v\ne0)\frac4{N^2}\frac{N/2}{N-1}
                  =\frac1{n-1}.
$$

As before the law is invariant under affine changes and multiplication by any Walsh character. Remove only the diagonal from the symmetric part of the score, obtaining $A$. Put $m=n/2$. In a displacement class of $m$ pairs the off-diagonal pair moment is $(m\mathbb E D_e^2-1)/(m-1)=-1/(n-1)$. Its second moment matrix thus has smallest eigenvalue $m/(n-1)$. Different classes are uncorrelated. Hence $F=q^\top A q$ has mean zero and second moment at least $2m\|A\|_F^2/(n-1)$.

For the fourth moment use [the same endpoint count](score.md#summing-the-weights). The ordinary bound on short configurations still holds because every normalized Fourier coefficient has magnitude at most $\sqrt{2/n}$. At rank four with eight points the three-flat estimate still holds. In projection rank two the four signs are sampled without replacement from a balanced list of length $N$ with frequencies repeated twice. At rank five the common displacement gives the same four distinct quotient points. Their average product is now $O(n^{-2})$, as follows. For fixed $q$ let $S=mD_e$ be the sum of the $m$ derivative signs. The sum over ordered distinct four-tuples is
$$
      S^4-(6m-8)S^2+3m(m-2)
$$
by Newton's recursion. Its expectation is $O(m^2)$ by the two moment bounds above. Divide by $(m)_4$ and subtract the dependent fraction $1/(m-3)$ times its $O(1/n)$ moment, exactly as at even width. The rank-five estimate follows, and all other terms use just the ordinary bound.

Thus $\mathbb EF^4=O(\|A\|_F^4)$ and the same negative-part argument gives constant probability of meeting the trace. In contrast to the even case a single displacement can have nonzero score. At $n=8$, take $\pi(0)=\pi(1)=0$, $\pi(2)=\pi(3)=1$, all signs positive and $e=(0,1)$. Then $D_e=1$. The seed need not generate an orthogonal basis of shifts.
