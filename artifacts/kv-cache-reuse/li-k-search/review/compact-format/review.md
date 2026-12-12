# Independent review of logarithmic output fields for rational values

**Verdict.** I support the compact-output theorem. Given the parent issuer’s rational result before output rounding, the codec issues a standalone 128-coordinate frame with error below \(0.019M\) for positive original weighted RMS \(M\), and exact zero for \(M=0\). Its worst-case message length has optimal order \(\Theta(\log(b+1))\) for fixed dimension and head count, as \(b\) grows. The lower bound applies to a common deterministic decoder receiving the message and shared parameters. At \(b=201\) the compact frame takes 322 bytes and the parent’s fixed-point frame takes 6,786. [Subject](../../rational-values/compact-format/proof.md) · [Parent numerical premise](../../rational-values/proof.md) · [Parent review](../rational-values/review.md)

I reviewed checkout base `372be20a542843587f94b4f1b0d8e2a36c7dc44a` with the following file identities. The subject manifest covers five files, and its input manifest covers eight dependencies. The review input manifest also pins the two research criteria. All hash paths start at the repository root. [Review inputs](inputs.sha256) · [Review files](SHA256SUMS)

| File | SHA-256 |
| --- | --- |
| Subject manifest | `ead60b3e445622ebdc8e4a10aafe8d894c2b3f2fd1e7a30238ce2541f41ba8a4` |
| Subject proof | `f13510ffa62b697c5d2ccf7f921014a35434a27346b7c540f7fcd9b6fa0936be` |
| Subject input manifest | `e296ebf8bbb31616dd36e2c9fa073fcf298da00076787bd334ff438314f1c110` |
| Parent proof | `9025eea2874443d700d931a141bfa65c577d832207bdffaf20a1f969094ce73c` |
| Parent independent review manifest | `5835c7aca86fc29fcd22726303ed506545bf17ece403cda3bbcea22058a62191` |
| Review input manifest | `a2584b6c61940b7172fb418d2af3e09ccc4994b3635615c7948efc09d2353d96` |

## Rounding and the original attention error

Write \(a=2^{-b}\), \(s=a2^{-20}\), \(K=1024\), and \(E_j=\sum_i p_i v_{ij}^2\) with the original normalized softmax weights. A nonzero source coordinate has magnitude at least \(1/(2^b-1)>a\), even for an unreduced input. All coordinates have magnitude at most \(2^b-1\). Jensen’s inequality gives \(o_j^2\le E_j\), and the source gap gives \(a|o_j|\le a\sum_i p_i|v_{ij}|\le E_j\). The coordinate energies sum to \(M^2\).

Let \(P\) denote nearest-grid rounding. For \(|o_j|\ge2^{-b-10}\), the right edge of every exponent bin is present, including the final \(2^b\). A bin starting at \(2^e\) has gaps of \(2^e/K\), so \(|P(o_j)-o_j|^2\le |o_j|^2/(4K^2)\le 2^{-22}E_j\). Below the first normal, zero and both neighbors on the mesh of size \(s\) give
\[
 |P(o_j)-o_j|^2\le |o_j|s/2\le 2^{-21}E_j .
\]
The two estimates apply coordinate by coordinate, giving \(\|P(o)-o\|_2\le2^{-21/2}M\) for a mixture of normal and subnormal coordinates.

Clipping the parent’s \(y\) to the grid’s endpoints gives \(z\) with \(\|z-o\|\le\|y-o\|\), since \(o\) is in the clipping box. The vector \(P(o)\) is a candidate when choosing a nearest grid vector to \(z\). Thus
\[
 \|P(z)-o\|\le\|P(o)-z\|+\|z-o\|\le\|P(o)-o\|+2\|z-o\|.
\]
With the parent’s strict \(0.009M\) bound this is below \(0.018691M\). At zero RMS the positivity of the physical weights forces all values to vanish, the parent produces zero, and every issued code is zero. The decoder recovers one numerical zero. [Parent pre-round bound](../../rational-values/proof.md#from-counts-to-an-unrounded-vector)

For a boundary case, take \(b=201\), one row of value \(v=1/(2^b-1)\), and \(2^{21}-1\) zero rows with equal scores. The truth \(o=v/2^{21}\) lies just above \(s/2\). Rounding \(o\) issues \(s\) and gives squared relative error \(2^{-21}(1-2^{1-b})^2\). The value representative is \(a\), so the exact-count issuer has \(y=a/2^{21}=s/2\) and issues zero at the even tie. With \(2^{2000}\) equal-score rows, including only one nonzero value, the issued zero has positive RMS and squared relative error \(2^{-2000}\). Both signs give the same errors. [Independent checker](check.py) · [Receipt](receipt.json)

## Codes, bytes and the pre-round input

In units of \(s\), ranks \(0\) through \(K-1\) equal their integer positions. Subsequently, writing \(r=qK+j\) gives position \((K+j)2^{q-1}\). This expression includes the endpoint \(r=L=K(2b+11)\), at position \(2^{2b+20}\). The grid has \(1+2L\) signed points. Since \(2b+11\) is odd and greater than one, the smallest unsigned field covering codes \(0,\ldots,2L\) has \(11+\lceil\log_2(2b+11)\rceil\) bits. The bin transform preserves rank parity for ties, including ties into the next bin and into the upper endpoint. A canonical unsigned LEB128 header uses \(\lceil\mathrm{bitlength}(b)/7\rceil\) bytes. The 128 fields fill exactly \(16W\) bytes. At \(b=1\) there are 26,625 levels and the one-head frame uses 241 bytes.

The independent checker grows a grid from zero by its successive integer spacings. At \(b=2\) it verifies every one of the 30,721 valid words, all 2,047 reserved words, and 92,160 signed interior roundings, including every midpoint. At larger widths it locates the nearest rank by binary search on integer positions and compares exact distances. It also builds the wire payload one bit string at a time. Checks cover all eight field-width residues modulo eight, 76 width transitions, both sides of the 128 and 16,384 header transitions, all-zero fields, endpoint overshoot, overlong or incomplete headers, bad lengths and reserved codes in five field positions. A 2,049-bit value of \(b\) produces a 293-byte header and a 33,269-byte frame carrying the small values \(0,1,-1,3/2\). A separate one-row example has raw width 513 because of an unreduced zero and width 4 after reduction. The issuer must pass the width of the original prefix. [Independent checks](check.py) · [Exact receipt](receipt.json)

I reconstructed the frozen signed, 94-row example starting from its rational dot deficits and source values. Integer square root and rational Taylor bounds enclose the physical weights and the occupied cut coefficients. Search over dyadic exponents gives the value representatives. Exact counts yield the unrounded ratio. The reconstructed frame matches byte for byte, with squared-error enclosures giving at most 1,295 parts per million before rounding and 1,298 after decoding.

Another nonflat example distinguishes two possible encoder inputs. Give three rows the vector \((2^{1-b},-2^{1-b})\) and 3,067 rows the zero vector, padding the remaining coordinates with zero. Use physical dot deficits \(0\) and \(1/64\) respectively. The two scores enter the same first closed cut, so its coefficient cancels in the exact-count ratio. At \(b=201\),
\[
 |y_1|/s=3\cdot2^{21}/3070=3145728/1535\in(2049,2049.5).
\]
Direct compact rounding issues magnitude \(2050s\) with error bounded by 33 parts per million of the physical RMS. The parent fixed-point word would first round to \(2049s\). That point lies halfway between \(2048s\) and \(2050s\), and the even compact rank gives \(2048s\). This establishes an observable difference between the two procedures. [Fixture and packet hashes](receipt.json)

I also reconstructed the stratum midpoint counts, 514 and 515, in the parent endpoint example. They push all 128 unrounded coordinates beyond the alternating endpoints and reproduce the frozen compact frame, with relative error \(1/(2^{137}-1)\). Pairing the same top and tail populations at both value signs gives an exact zero mean at positive RMS. For all-\(+1\) and all-\(-1\) value vectors, opposite legal sample choices by sign give \(y_j=1/1028\). Every compact coordinate then decodes to \(255/262144\), also the exact vector error divided by the original RMS. [Parent count construction](../rational-values/review.md) · [Independent checks](check.py)

## Information bound and scope

The single-row family fixes \(c=2^{1-b}\), varies \(t\) over the \(2b-1\) successive powers \(2^{1-b},\ldots,2^{b-1}\), and sets \(v=(t,c,0,\ldots,0)\). Reduced \(c\) pins the same \(b\) in every instance. Since \(c\le t\), \(M=\sqrt{t^2+c^2}\le\sqrt2\,t<1.5t\). All permissible first coordinates lie in \([(1-1.5\delta)t,(1+1.5\delta)t]\) with \(\delta=0.019\). The next interval begins strictly beyond the previous one because \(2(1-1.5\delta)>1+1.5\delta\). A decoder receiving only common parameters and the message therefore needs \(2b-1\) different messages, even with \(b\) supplied for free.

Fixed-length messages need at least \(\lceil\log_2(2b-1)\rceil\) total bits. When arbitrary strings of length at most \(\ell\) have a free external length, counting the empty string gives \(2^{\ell+1}-1\) possibilities and \(\ell\ge\lfloor\log_2(2b-1)\rfloor\). At \(b=201\) these bounds give nine and eight bits respectively. At \(b=1\) the family consists of one point. The asymptotic conclusion concerns the complete message for fixed dimension and head count. Constants, individual field widths and other layouts remain open. A decoder given the original values can copy the one row.

The custom format exactly represents a single \(2^{-200}\) value, whose closest IEEE binary32 value is zero. Emitting the compact packet costs \(O(\log(b+1))\) bits for fixed shape. Materializing its upper endpoint as a rational requires a numerator with \(b+1\) bits, and materializing its smallest subnormal requires a denominator with \(b+21\) bits. Computing the rational source ratio and reading the original fields still carry the parent’s polynomial width costs. The supplement inherits the parent’s theoretical index, expected fixed-history writer bound and worst-case query bound. The parent’s separate additive-attention comparison supplies a qualifying intermediate through its fine-grid conversion with relative error at most \(3\cdot2^{-11}M\). The representation uses conventional binary normal and subnormal spacing. The review establishes the error and communication bounds for this particular choice of range. [Parent accounting and additive conversion](../../rational-values/proof.md#accounting-across-appends-and-queries)

For K this reduces the response size of an existing certified reader. K3 separately asks for disjoint unopened-region mass bounds and measured p95 key-side bytes on pinned decoder traces. Those measurements and the general partition compiler are outside the codec replay. [K criterion](../../../../../records/6ff60e91-f7a4-4257-ba96-5232ea94e392.md) · [K3 criterion](../../../../../records/4a3f1fea-5093-48ff-9bec-50b9d2affce3.md)

## Reproduction

Run from the checkout root with Python 3 and assertions enabled. Both compact-format receipts and both parent rational-value receipts reproduced with Python 3.12.16. [Author manifest](../../rational-values/compact-format/SHA256SUMS) · [Review manifest](SHA256SUMS)

~~~sh
set -o pipefail
S=artifacts/kv-cache-reuse/li-k-search/rational-values/compact-format
R=artifacts/kv-cache-reuse/li-k-search/review/compact-format
sha256sum -c "$S/inputs.sha256"
sha256sum -c "$S/SHA256SUMS"
sha256sum -c "$R/inputs.sha256"
sha256sum -c "$R/SHA256SUMS"
python3 -B "$S/check.py" | diff -u "$S/receipt.json" -
python3 -B "$R/check.py" | diff -u "$R/receipt.json" -
python3 -B "$S/../check.py" | diff -u "$S/../receipt.json" -
python3 -B "$R/../rational-values/check.py" | diff -u "$R/../rational-values/receipt.json" -
~~~
