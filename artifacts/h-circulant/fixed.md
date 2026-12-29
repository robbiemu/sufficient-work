# A near-flat orthogonal circulant can defeat every sign mask

Assume the [odd-length ultraflat premise](phase.md#what-is-conditional). For every sufficiently large $d$, including powers of two, there exists a real orthogonal circulant $Q$ with all its entry magnitudes $(1+o(1))/\sqrt d$, and a **single** fixed input $x$, such that
$$
 \min_{s\in\{\pm1\}^d}\|Q D_s x\|_\infty
 > (1+\delta/4)\sqrt{2\ln(4d)/d}\,\|x\|_2 .
$$
Here $\delta\to0$ at the rate specified below. The signs of the first column themselves have uniformly flat continuous Fourier modulus, retaining the skew relation in odd dimensions. This shows a limitation of replacing the supplied matrix in [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) by a nearby class. An exact sign Hadamard has an admissible mask by the usual random-sign argument. The bad $Q$ here is a deliberately chosen orthogonal correction of a **weighted** word. There is no claim that the algorithm of [the phase result](phase.md) returns it on the underlying signs.

## Put a small excess on sparse windows

Let $N$ be the largest odd number at most $d$ and take the premise's centered word of length $N$, with normalized Fourier error $\eta=\exp(-c\sqrt{\ln\ln N})$. Use
$$
 \delta=\eta^{1/8},\quad k=\lceil\ln d/\delta^2\rceil,\quad
 \lambda=\sqrt{2\ln(4d)},\quad \pi=d^{-\delta/4}.
$$
Thus $k=(\ln d)^{1+o(1)}$ and $\delta\ln d$ grows faster than $\ln\ln d$. Partition the positive indices into consecutive complete blocks of length $k$, leaving the final short remainder alone. Select each block independently with probability $\pi$. Replace the selected blocks by fresh independent signs, extending them to their negative indices by the same skew relation. Make two versions, $a$ with these signs, and $u$ multiplying the replaced entries on both sides by $1+\delta$. For even $d$ append one sign to both after shifting to nonnegative exponents.

With probability tending to one **both** versions still have continuous normalized Fourier error $O(\eta)$. Here are details to control the many windows. For either version, the expected polynomial change on the original interval is $-\pi$ times the original polynomial restricted to the complete blocks and reflections. After normalization its magnitude is $O(\pi(1+k/\sqrt d))$. For each angle the centered changes are independent by block, with each real or imaginary part bounded by $O(k/\sqrt d)$ and sum of variances $O(k\pi)$. The latter uses the probability $\pi$ of any change before centering. Bernstein's inequality at deviation $\eta$ has exponent at least
$$
 c_0\min\left(\eta^2/(k\pi),\ \eta\sqrt d/k\right)\gg \ln d
$$
for an absolute $c_0>0$. Use both components and a uniform mesh of $d^3$ points. The absolute angular derivative is $O(d^{3/2})$ by summing the individual terms, so the interpolation error is $o(\eta)$. The even extension adds $O(d^{-1/2})$ error. In particular the sign word satisfies the same type of rate bound, with a possibly smaller constant.

## Every orientation meets a large window

For any prescribed $k$ signs the inner product with the reverse of a fresh block has the distribution of a sum $S_k$ of $k$ fair signs. We need a **lower** bound. Take the smallest attainable value $h\ge(1-\delta/2)\lambda\sqrt k$. Then
$$
 \Pr(S_k\ge h)\ \ge\ 2^{-k}\binom{k}{(k+h)/2}
 \ \ge\ \exp\left(-h^2/(2k)-O(h^4/k^3+\ln k)\right)
 \ \ge\ d^{-1+\delta+o(\delta)} .
$$
For the middle inequality use the binomial law with success probability $(k+h)/(2k)$. Its mass at the mean is at least $1/(k+1)$ because that count is a mode. Change to the fair law there and expand $((1+t)\ln(1+t)+(1-t)\ln(1-t))/2=t^2/2+O(t^4)$ with $t=h/k=O(\delta)$. Rounding by at most two and the fourth-order cost $O(\delta^2\ln d)$ are both $o(\delta\ln d)$.

There are $\Theta(d/k)$ independent opportunities, each with the extra selection factor $\pi$. The probability a given orientation is missed is at most $\exp(-d^{3\delta/4+o(\delta)})$. A union bound over $2^k$ orientations tends to zero. Fix a realization with this coverage and the two continuous bounds simultaneously.

## Keep the excess through exact orthogonalization

Apply the endpoint existence argument in [the phase construction](phase.md#put-two-endpoints-on-each-fourier-circle) to $u/\sqrt d$ using an upper bound $e=O(\eta)$ for its sampled radial error. The derivation up to (2) there uses only the sampled error, except that scaling the base column now costs at most $(1+\delta)e/(1+e)$ in relative units. Thus the first column $q$ of an exactly orthogonal circulant satisfies
$$
 \max_j|\sqrt d\,q_j-u_j|=O(\sqrt\eta)=O(\delta^4).
$$
In particular the signs are $a$ and the maximum deviation of the relative magnitudes from one is at most $\delta+O(\delta^4)$.

Take $x$ equal to $1/\sqrt k$ on indices $0,\ldots,k-1$ and zero elsewhere. For any $s$, choose a successful block for those signs and let $p$ be its last index in the generator. Circular convolution at $p$ reads precisely the reversed block. Hence
$$
 \sqrt d\,(QD_s x)_p
 \ge(1+\delta)(1-\delta/2)\lambda-O(\sqrt k\,\delta^4)
 >(1+\delta/4)\lambda
$$
eventually, since $\sqrt k/\lambda=O(1/\delta)$. The same bad input works for every mask. Allowing a shared reordering can separate the active positions, which is why the [permutation result](permutation.md) is consistent with this obstruction.
