# Logarithmic output fields for rational-value attention

Let $b=b_V\ge1$ be the greatest numerator-magnitude or positive-denominator bit length of any value coordinate in the current nonempty prefix, including unreduced inputs. The fixed-dimensional rational-value issuer provides a pre-round rational vector $y$ with
\[
 \|y-o\|_2<0.009 M\quad(M>0),\qquad y=0\quad(M=0).
\]
Here $p_i$ are the exact normalized softmax weights of the original keys and query, $o=\sum_i p_i v_i$, and $M^2=\sum_i p_i\|v_i\|_2^2$. Its previous packet uses $2b+22$ fixed-point bits per coordinate. [Pre-round bound and input model](../proof.md#from-counts-to-an-unrounded-vector) · [Independent review of the numerical premise](../../review/rational-values/review.md)

**Result.** A deterministic encoder applied to $y$ gives each of its 128 coordinates a fixed-width unsigned field of
\[
                 W(b)=11+\lceil\log_2(2b+11)\rceil \text{ bits}.
\]
A decoder knowing $b$ recovers a vector $x$ with $\|x-o\|_2<0.019M$ when $M>0$, and $x=0$ at zero RMS. A standalone frame includes $b$ in a canonical unsigned LEB128 header. For fixed dimension and head count its complete length is $O(\log(b+1))$ bits. A single-row family with the same known $b$ requires $\Omega(\log b)$ bits in the worst case for any fixed deterministic output decoder that has access only to the message and the specified common parameters. These bounds concern the encoded answer. Exact materialization of a decoded dyadic coordinate can require $\Theta(b)$ bits.

## The grid and its encoding

Put $a=2^{-b}$, $e_0=-b-10$, $s=2^{-b-20}$ and $K=1024$. Include zero, and for each sign use the following positive magnitudes.

| Region | Magnitudes | Count |
| --- | --- | ---: |
| Subnormal | $js,\ 1\le j<K$ | $K-1$ |
| Normal | $2^e(1+j/K),\ e_0\le e<b,\ 0\le j<K$ | $(2b+10)K$ |
| Upper endpoint | $2^b$ | $1$ |

These sets are disjoint. The first normal equals $Ks$ and each new exponent doubles the spacing. The last normal and the upper endpoint are one final spacing apart. The signed grid has $1+2L$ points, for $L=1024(2b+11)$ positive magnitudes. For $k=\lceil\log_2(2b+11)\rceil$, the odd integer $2b+11>1$ lies strictly between $2^{k-1}$ and $2^k$. Hence $2^{10+k}<1+2L\le 2^{11+k}$, yielding the stated field width. This uses conventional binary normal and subnormal spacing with a range chosen from the input width. [Goldberg, floating-point arithmetic and gradual underflow](https://docs.oracle.com/cd/E19957-01/806-3568/ncg_goldberg.html)

Clamp each $y_j$ to $[-2^b,2^b]$. Round its magnitude to the nearest grid point, breaking exact ties toward the even magnitude rank. Number magnitudes in increasing order from rank zero to $L$. Zero has wire code zero. For rank $r>0$ use $2r-1$ for positive and $2r$ for negative. A subnormal has rank $j$, a normal has rank $K(e-e_0+1)+j$, and the upper endpoint has rank $L$. All 128 fields follow the width header, most significant field first. Their total length is exactly $128W(b)$ bits, so this framing needs no field padding.

The encoder locates the exponent of a nonzero rational by comparing numerator and denominator bit lengths and one power of two. Integer quotient, remainder and parity give nearest-even rounding in its bin. At an exponent boundary, rounding the significand to $2K$ gives the rank of the next bin’s first point. The decoder obtains the exponent and significand by integer division of the rank. Both algorithms avoid building a table with entries for all exponents. [Exact encoder and decoder](codec.py)

## Error against original weighted RMS

Write $E_j=\sum_i p_i v_{ij}^2$. Every nonzero rational input coordinate has magnitude at least $a$. Therefore
\[
     o_j^2\le E_j,\qquad
     a|o_j|\le a\sum_i p_i|v_{ij}|\le E_j,\qquad \sum_j E_j=M^2.
\]
Let $P$ be rounding to the finite signed grid. Each $o_j$ lies inside its endpoints since input numerator magnitudes are at most $2^b-1$.

For a normal-sized true coordinate with $2^e\le |o_j|<2^{e+1}$, the nearest-point error is at most $2^e/(2K)\le 2^{-11}|o_j|$. Its squared error is at most $2^{-22}E_j$. The upper endpoint is exact. When $|o_j|<2^{e_0}$, zero and a uniform mesh of spacing $s$ are available. Thus
\[
 |P(o_j)-o_j|^2\le\min(|o_j|,s/2)^2\le(s/2)|o_j|
 \le 2^{-21}E_j.
\]
Each coordinate falls into one of these two cases, hence $\|P(o)-o\|_2\le 2^{-21/2}M$ even when some coordinates have arbitrarily small attention mass or severe cancellation.

Let $z$ be the componentwise clamp of the pre-round $y$. Projection gives $\|z-o\|_2\le\|y-o\|_2$. Coordinatewise nearest-grid optimality gives $\|P(z)-z\|_2\le\|P(o)-z\|_2$. For $x=P(z)$ it follows that
\[
  \|x-o\|_2\le2\|z-o\|_2+\|P(o)-o\|_2
   <(0.018+2^{-21/2})M<0.019M \quad (M>0).
\]
For $M=0$, the pre-round vector is zero and the frame decodes to zero.

The subnormal estimate can be approached by physical inputs. With $b\ge3$, one value $v=1/(2^b-1)$ on one of $n=2^{21}$ equal-score rows and zero elsewhere gives $o=v/n$ just above $s/2$ and $M^2=v^2/n$. Rounding the true output gives $s$. Its squared error divided by $M^2$ is $2^{-21}(1-2^{1-b})^2$. This example tests the rounding-of-truth lemma used in the proof. Rounding the computed $y$ may choose a different neighbor.

## What a decoder has to distinguish

Fix $b$ and one head, one row, and zero key and query. Use the reduced rational value vectors
\[
 v_j=(2^j,\,2^{-(b-1)},\,0,\ldots,0),\qquad -(b-1)\le j\le b-1.
\]
The second coordinate fixes the same width $b$ for every input, even if the decoder receives $b$ for free. Put $t=2^j$ and $c=2^{-(b-1)}$. Then $o=v_j$ and $M=\sqrt{t^2+c^2}\le2t$. Every acceptable decoded first coordinate belongs to $[(1-0.038)t,(1+0.038)t]$. For the next possible first coordinate, the lower endpoint is $2(1-0.038)t>(1+0.038)t$. Consequently all $2b-1$ possible inputs need distinct messages for a common decoder.

A fixed-length answer therefore uses at least $\lceil\log_2(2b-1)\rceil$ bits in total. If arbitrary binary strings of length at most $\ell$ are allowed with their length available separately, there are $2^{\ell+1}-1$ possible messages, which still gives $\ell=\Omega(\log b)$. This is a statement about decoding a supplied approximation when the decoder has no source values or other data-dependent side information. It establishes the order of the whole message for fixed dimension and a fixed number of heads, leaving room for improved constants and other representations. It gives no lower bound on cache probes, on the algorithm’s working precision, or on reconstruction by a decoder given the original values.

## Query cost and examples

The input to the encoder is the paid rational numerator/denominator output **before** its preceding fixed-point rounding. Those numerators and denominators have bit lengths polynomial in $b_K+b_Q+b+\log(n+1)$. Exact exponent tests, shifts, division, packing, and decoding have polynomial bit cost in that same argument. The emitted frame itself pays for the header and all its fields. For a fixed number of heads and fixed $63/64<\beta<1$ the result therefore inherits worst-case query bit work and aligned 128-byte accesses of $O(n^\beta\operatorname{poly}(b_K+b_Q+b+\log(n+1)))$. The index takes $O(n(b_K+b+\log(n+1)))$ bits including retained inputs. Its expected total writer work and accesses through any fixed append history are $O(n\operatorname{poly}(b_K+b+\log(n+1)))$. The partition compiler remains theoretical. The codec and fixtures below execute directly. [Frozen writer and complexity statement](../proof.md#accounting-across-appends-and-queries)

At $b=201$ the full frame has 322 bytes for 128 coordinates, compared with 6,786 for the previous fixed-point frame. One row containing $2^{-200}e_1$ decodes exactly. On flat rare-row examples the issued first coordinate is zero, zero and $s$ immediately below, at and above the first midpoint. A signed nonflat fixture reconstructs the step weights and original-value representatives, uses exact counts on its cuts, and checks the entire decoded vector against directed original softmax enclosures. Its relative error is at most 1,298 parts per million. A frozen approximate-count example reaches both clamp endpoints in alternating coordinates and encodes them in 20-bit fields at $b=137$. [Exact fixtures](check.py) · [Receipt](receipt.json) · [Original endpoint fixture](../../review/rational-values/review.md)

The transfer applies to any pre-round approximation meeting the displayed error premise. The original additive-to-RMS construction already supplies such approximations for sufficiently accurate additive attention on growing-width inputs. This result concerns the wire format and its worst-case message length. It carries no priority claim for fixed-dimensional attention algorithms, floating-point representation, or the general packing argument. [Additive-to-RMS transfer](../proof.md#what-an-additive-attention-result-already-gives) · [Gupta et al., ICLR 2026](https://proceedings.iclr.cc/paper_files/paper/2026/file/8a01099096c85890b1d1aff3c6b4ea56-Paper-Conference.pdf)

Run the following from the checkout root with Python 3 and assertions enabled.

~~~sh
set -o pipefail
C=artifacts/kv-cache-reuse/li-k-search/rational-values/compact-format
python3 -B "$C/check.py" | diff -u "$C/receipt.json" -
sha256sum -c "$C/inputs.sha256"
sha256sum -c "$C/SHA256SUMS"
~~~
