# Does the layer separation survive exact orthogonalization?

Yes asymptotically under [the ultraflat premise](phase.md#what-is-conditional), for a designed W1A4 class. It can already fail badly at the tested width. The distinction is whether the entire correction fits inside the rounding margins.

Take $d=2^n$ sufficiently large, $C$ the sign circulant obtained by padding the odd word, and $Q$ any orthogonal matrix with
$$
 \rho=\max_{ij}\sqrt d\,|Q_{ij}-C_{ij}|\le10^{-4}.
$$
In particular [the balanced construction](phase.md) eventually qualifies. There is a family of $\Theta(d^2)$ four-coordinate inputs with $\Theta(d)$ independent labels, using a common weight $e_0$. Apply $Q D_s$ to **both** operands with one shared mask, then use exactly the [one-bit weight and four-bit activation policy](layer.md#a-one-bit-weight-and-a-four-bit-activation). The full-precision dot products are preserved.

* A calibration basis determines a mask with squared relative error below $0.0015$ on every held-out input when labels come from one hidden mask.
* Every mask for Sylvester–Walsh in natural binary order gives squared relative error **one** on every input.
* Let the hidden signs be independent fair signs. For each list of $\exp(o(d))$ masks fixed independently of those signs, with probability $1-e^{-\Omega(d)}$ even its best member has at least $1/8$ of the held-out rows above $3.84$ squared relative error for $Q$. The list can know the matrices and supports. Calibration can score every list member. A method that **generates** new masks from the labels is outside this lower bound.

This strengthens the [large-bank calculation](layer.md#conditional-supply-of-large-banks) by using an exactly orthogonal transform, removing all Walsh-compatible triples and bounding search. It is a mathematical comparison. It gives no measured calibration cost at these asymptotic widths.

## Remove Walsh triples by changing the anchor

Use the notation of the [layer proof](layer.md), now with $q=Ce_0$ since the weight grid reads exactly those signs from $Qe_0$. Thus $\lambda_i=(C^\top C)_{i0}$, $\|\lambda-e_0\|_2=o(1)$ and
$$
 R_{ijk}=d^{-1}\sum_t a_t a_{t-i}a_{t-j}a_{t-k}
          =R_{-i,j-i,k-i}.
$$
Use $G$ comprising the nonzero indices with $|\lambda_i|\le10^{-4}/\sqrt d$. The mass argument there gives, for all but $o(d^2)$ ordered pairs $i,j$, a third distinct index $k$ with $i,j,k\in G$ and $|R_{ijk}|\ge1/(2\sqrt d)$. We can also insist $-i,j-i,(i\mathbin{\rm xor}j)-i\in G$. Each excluded value removes only $O(d)$ pairs, since for fixed $i$ the latter two expressions permute $j$.

Keep the triple if $k\ne i\mathbin{\rm xor}j$. Otherwise translate by $-i$ as in the identity above. This gives a qualifying triple with nonzero XOR except when
$$
 (-i)\mathbin{\rm xor}(j-i)\mathbin{\rm xor}((i\mathbin{\rm xor}j)-i)=0 \pmod d . \tag{1}
$$
All subtractions are reduced modulo $d$ **before** taking XOR.

For clarity, (1) holds for just $2nd$ ordered pairs, counting zeros, when $n\ge1$. For $i\ne0$ let $r$ be the number of its trailing zero bits. Below bit $r$ the low bits of $j$ cancel. Shift those $r$ places away, writing $a$ for the resulting odd $i$, $b$ for the resulting $j$, $c=a\mathbin{\rm xor}b$ and $m=n-r$. At bit $\ell\ge1$ the three borrows into that bit must have even sum because the original digit XOR cancels. The borrow from $0-a$ is one. Hence exactly one of the low $\ell$-bit prefixes of $b,c$ must be strictly less than the prefix of $a$.

At length one the two prefixes are $0$ and the prefix of $a$. If they have this form at length $\ell$, inspect the next bit of the one with zero prefix. A zero keeps that prefix zero and the other equal to the new prefix of $a$. A one makes both prefixes at least the new prefix of $a$ when the new bit of $a$ is zero, and both strictly smaller when it is one. Thus the pattern must persist up to length $m-1$. The top bit is free. For $m\ge2$ this gives four choices of $b$, or $4\cdot2^r$ choices of $j$. When $m=1$ all $j$ work, as for $i=0$. Summing over $i$ gives the count. For example at width eight, $(i,j,k)=(1,2,3)$ becomes $(7,1,2)$ with XOR four.

Fix one extension per surviving ordered pair, using the least eligible $k$ before translation. The new ordered pair is either $(i,j)$ or $(-i,j-i)$, each an invertible rule. Keep only the first triple for each output ordered pair, losing a factor at most two. Sort each triple and deduplicate, losing a factor at most six. There are therefore at least $(1-o(1))d^2/12$ triples, and at most $d^2$. Each retained triple has a **distinct ordered pair of its own indices** as a tag.

## Rounding and search

For each sorted triple take $t=9R_{ijk}/280$ and the activation from the layer proof, with $\tau=h_0h_i h_j h_k$ from hidden signs $h$. The reference is $-t$. In raw units each coordinate changes from the three-term pattern table by at most
$$
 |t|+(1+|t|)\rho < 0.0323 .
$$
The four patterns still occur in the underlying **sign** columns. Hence $|P-1|\le0.0323$ for $P=\sqrt d\|Q D_s x\|_\infty$. Even using $1/30$ in place of $0.0323$ at the endpoints of the rounding intervals leaves the codes $7,2,3,3$ unchanged, including clipping and opposite patterns. Thus [equation (1) of the layer proof](layer.md#a-one-bit-weight-and-a-four-bit-activation) holds with this new $P$. The prediction divided by the reference differs from $P\tau s_0s_is_js_k$ by at most $58P\cdot10^{-4}$. Agreement costs at most $(0.0323+58\cdot1.0323\cdot10^{-4})^2<0.0015$. Disagreement costs at least $(2-0.0323-58\cdot1.0323\cdot10^{-4})^2>3.84$. Walsh has no linear term and the cubic term vanishes by construction.

Fix the global orientation $s_0=1$. Any subfamily of $M$ equations in the remaining signs has binary rank at least $\sqrt M/3$. Indeed the union of the coordinates in a basis of rank $r$ has size at most $3r$, contains the support of every equation in its span and thus accommodates at most $(3r)^2$ different tags. Choose the first independent equations in lexicographic order for calibration. Gaussian elimination on the observed labels gives a mask satisfying the entire family. The calibration size is $\Theta(d)$ and the disjoint remainder still has $\Theta(d^2)$ equations.

For the random-label comparison, fix $h_0=1$ as well by global normalization, which keeps the other hidden signs independent and uniform. Repeatedly remove a basis of the held-out equations until at least half have been removed. Each such block has size $\Omega(d)$ by the subfamily estimate. A fixed mask disagrees on each block like independent fair coin flips because the block equations are linearly independent. The probability of less than $1/4$ disagreement on a block is at most $\exp(-|{\rm block}|/8)$ by the fair-coin tail bound. Sum over the blocks and the candidate list. No independence between blocks or candidates is required. With the stated probability every list member fails on at least $1/8$ of the held-out equations. This argument concerns the severe fraction. Reference energies can vary by row.

## A finite failure of transfer

Retrospectively replace the transform on the [width-128 experiment](bench.md) without changing any operand, support, fit or quantization rule. This reuses the original 5,500 test rows, **including** its 65 XOR rows. It probes stability of that particular finite success. It is separate from the asymptotic class above. Use the polar and the heuristic endpoint multipliers from [the finite Fourier examples](examples.md), using the same orthogonal matrix on both operands. Their respective relative maximum entry errors from the sign word are $0.3434$ and $1.4161$ to four decimals. Both exceed the transfer hypothesis.

| Transform | Fitted mean | Fitted severe | Per-row minimum mean | Unavoidable severe |
| --- | ---: | ---: | ---: | ---: |
| Sign and dual | 0.00001614 | 0 | 0.00001614 | 0 |
| Polar | 1.02131 | 5,297 | 0.04746 | 4,158 |
| Heuristic endpoints | 60.10794 | 5,460 | 7.79895 | 5,206 |

All errors are squared relative errors. Severe means strictly above 1%. Fix $s_0=1$ and exhaust the eight local orientations of the three other coordinates separately on each input. The planted label on the last coordinate can be absorbed into its free sign. This gives the last two columns, even allowing inconsistent signs across inputs. The finite corrected transforms therefore cannot rescue this particular bank by a different mask fit. The asymptotic bound and the finite heuristic use different procedures for choosing endpoint signs.

Run [the replay](transfer.py) with `python3 -B artifacts/h-circulant/transfer.py` and NumPy. It also counts (1) for $1\le n\le10$. At width 128 exactly 1,792 of 16,384 ordered pairs satisfy (1) and remain XOR-zero after re-anchoring. There is no new timing measurement.
