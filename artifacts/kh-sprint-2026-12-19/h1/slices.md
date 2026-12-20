# Shorter exact integer codes for the scan and circuit algorithms

Only one output axis needs [Fourier convolution](powers.md) at a time. The query interface is the same, including the requirement that the same lists apply to the whole output. This variation keeps the [scan](scan.md) and [circuit](circuit.md) operation bounds and reduces the largest generated integer in the power-sum step from $O(md k^4\log^2(4md))$ bits to

* $O(\min(m,d)\,k^3\log^2(4md))$ bits for an explicit sign table,
* $O(d\,k^3\log^2(4md))$ bits with a supplied exact linear transform circuit.

Here $k$ is the number of factors per list, $k\le\mathrm{polylog}(4md)$. The second assertion excludes the circuit's internal arithmetic, which may use arbitrary real constants. These estimates concern integer codes. They put no bit bound on exact real weights, elementary functions or the original bank, and do not give a near-linear bit algorithm.

## One Fourier axis

In the notation of [the power-sum interface](powers.md#interface), the two output sizes are $2m$ and $d$. Choose one axis of length $a_0$ to encode and call the other length $b_0$. Write $C^\ell_{tj}$ for the data on the first axis and $D^\ell_{uj}$ for the other, $\ell=0,1$. Thus $(C,D)$ is either $(X,P)$ or $(P,X)$. The desired cell products use
$$
C^0_{tj} D^0_{uj}+C^1_{tj} D^1_{uj}.
$$
Pad only $a_0$ to the next power of two $a$. Use the phase and recovery bounds in powers.md with $M=a$, $r=\log_2 a$ and the other transform length one. In particular each bound on a product of one transformed column of each kind still holds. One of those two columns is a scalar, and the product of the bounds on their entries is still at most $J$. The integer degree range now has length $D_{\rm len}=k(a-1)+1$, since the other axis has no positive degrees.

For every $j,\ell$ compute the integer code of $C^\ell_{:j}$ once, using the approximate forward transform with numerator denominator $V^r$ and powers $1,Z,\ldots,Z^{a-1}$. Fix one $u$. Multiply the two stored codes for $j$ by $D^0_{uj},D^1_{uj}$ respectively and add. Run the signed lists, coefficient recovery, cyclic folding and inverse transform on those codes. Store all $a_0$ integer answers at that $u$ and reuse the workspace for the next $u$. This gives exactly the integer answers in the [two-axis proof](powers.md#fourier-error-and-integer-grids), by its error bound followed by rounding. The twiddles and intermediates can differ. A sign choice depending only on the recovered integer values and the fixed tie rule is unchanged.

For the base $Z=8H$ in that proof, $\log Z=O(k^2\log^2(4md))$. The powers through $Z^{D_{\rm len}}$, partial products and comparisons therefore have $O(a k^3\log^2(4md))$ bits. The work for the direct construction is
$$
O\left((da+b_0(d+W+nk+a))\,\mathrm{polylog}(4md)\right).
$$
Here $W$ is total list length and $n\le 2d$ counts products. Taking the shorter axis gives $a=O(\min(m,d))$, $b_0=\max(2m,d)$ and the same $\widetilde O(d^2+md)$ budget as the dense algorithm. In particular for $m=1$ the integer codes have polylogarithmic size, while reading the table still costs $d^2$.

With the [circuit interface](circuit.md#the-only-matrix-dependent-codes), always encode $P$. Its column codes are obtained once per query by the transposed rounded Fourier circuit followed by two real transposed applications of the supplied circuit. These replace the $da$ step. The remaining $2m$ slices cost $\widetilde O(md)$ combined, so selection still costs $O(P_{\rm setup}+(S+md)\operatorname{polylog}(4md))$. Repeating the transpose applications separately for every bank label could lose that bound. The degree-one rounded check uses the same schedule.

## Check and boundary

Run `python3 -B slices_check.py` in this directory. It compares two orientations of the single-axis algorithm with direct integer sums in all six cases and with the original two-axis code on the four smaller grids (padded area times degree at most 40). At $m=3,d=5,k=3$ the original two-dimensional coefficient grid has $22^2=484$ slots per real or imaginary part. Either single-axis version has 22, reused over five or six slices. When $m=1$ and $d$ is large, the shorter-axis dense schedule must still process all $d$ output-row slices. It cannot certify the raw H1 time target for small banks.
