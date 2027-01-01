# Two failures of the ordinary growth rule

Two twisted Walsh tables send the [growth rule](triples.md#accumulating-generators)
through all $k+1$ trials. One triggers the bias shortcut and the other
reaches simultaneous decoding. Both yield genuinely intermediate triples.
At cutoff $K=2$, removing heavy coefficients improves squared length
from $64/9$ to $1404$ and from $16$ to $255/4$, respectively. Related
triples can have **partly overlapping heavy sets**, even within a single
true group. The experiments give no uniform guarantee on that improvement.

ChatGPT 6.3 Pro proposed the procedure, controls and residual experiment
in the [external guidance](../../records/7725d63d-4908-428d-8d3e-359e672a6b75.md).
The two tables below, the duplicate-label history and the
[integrated replay](triple_checks.py) were developed in this investigation.

## Ordinary trials and the two branches

Use $h=\lceil\sqrt n\rceil$ and $M,D,L$ from [the alternative](triples.md#a-sign-word-or-three-rows).
Indices start at zero. Write $P(j)=(-1)^{j_0j_1+j_2j_3+\cdots}$ with
bits numbered from the low end. In each label class use opposite signs
in successive pairs of columns in physical order. When every label has
a singleton left, use $P$ on those labels, dropping the lowest bit first
if their width in bits is odd. At every step check the $M$ bound against
all old words using one histogram transform. Take the first maximizing
row. No trial mask is supplied in either example.

In [layout (3)](triples.md#feedback-from-a-maximizing-line) set $r=4096$,
index rows by $ar+u$ and columns by $bs+v$, and set every unspecified
$\sigma_{ab}$ to $+1$. All single-bit $a$ have trivial twist. Thus
successive pairings first read the bits of $v$ and then those of $b$,
each with peak $n$. At $t=k$ every column label is unique.

* **Bias, $s=4$.** Put $\sigma_{3b}=1$ for $b<1536$ and $P(b)$ elsewhere.
  The last trial $P(v)P(b)$ has peak $5248>L\approx4461.387$.
  The new generator is row $12288$. Word $n+3$ has anchor bias
  $6144>2D=3840$. The replacement chain stops **before** multiplying by
  that generator. Rows $(0,4096,8192)$ already give peak $6144$.
  The missing word and returned product differ in this case.
* **Decoder, $s=8$.** Put $\sigma_{6b}=P(b)$ and
  $\sigma_{3b}=P(b\bmod16)$, reversing the latter on $8\le b<16$.
  The last trial $P(\lfloor v/2\rfloor)P(b)$ cancels the $b$ factor
  at $a=6$. The remaining order-eight Walsh sum has peak four, giving
  $16384>L\approx6728.251$. Use the twelve $b$ bits for the decoder
  prefix, with its two halves interleaved so $P$ is the bent sign.
  At $B=4096,G=16$ the shifts are $0,\dots,8$. The decoder assigns
  $28688$ distinct labels, including all $7\cdot4096$ exact matches
  outside $a=3$. Sixteen additional assignments at $a=3$ are harmless.
  The first missing label is $3$. The same physical triple now gives
  peak $8192$ and signed distance $12288>D=2912$.

Both peaks are strictly below $n-2h$. For the decoder example, the response
is confined to $a=3$ and equals $8$ times the Walsh transform of
$\sigma_{3,:}$. Before reversing the eight signs its support has size
$16$ and every magnitude there is $8192$. On the reversed interval
$b_3=1$ the sign is $(-1)^{b_0b_1+b_2}$. Its transform there has
magnitude four when frequency bit two is one, zero otherwise.
The reversal changes exactly $2048$ coefficients by magnitude $64$.
The resulting nonzero magnitudes are $8192$ eight times, $8128$ eight
times and $64$ on the other $2040$ coordinates.

## What the full arrays give

For $y=Az$ retain all of $y/n$ as integer numerators. Let $S$ contain
the coordinates with $y_p^2>K^2n$. Measure the mass $m=\|y_S\|^2/n^2$,
$u=z-A^\top y_S/n$ and $C=\max(1,K,\|u\|_\infty)$. Verify
$Au=y_{S^c}$ and $\|u\|^2=n(1-m)$ directly. The boxed residual has
squared length $n(1-m)/C^2$. In the transposed tests exchange the two
operators. The resulting normalized image gives the forward-box point
with identical length. Transposed triples are separate column probes.

| Table and orientation | Triple | Peak | $\#S$ | $m$ | $\|u\|_\infty$ | $C$ | Squared length |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Bias, forward | 0, 4096, 8192 | 6144 | 520 | 673/1024 | 17/16 | 2 | 1404 |
| Bias, transposed | 0, 4, 8 | 16384 | 1 | 1 | 0 | 2 | 0 |
| Decoder, forward | 0, 4096, 8192 | 8192 | 16 | 32513/32768 | 255/128 | 2 | 255/4 |
| Decoder, transposed | 0, 8, 16 | 16384 | 4 | 1 | 0 | 2 | 0 |
| Planted, forward | 0, 64, 128 | 2048 | 4 | 1 | 0 | 2 | 0 |
| Planted, transposed | 0, 1, 2048 | 736 | 193 | 14415/16384 | 165/128 | 2 | 1969/16 |
| Spread, either | 0, 1, 2 | 224 | 160 | 30671/131072 | 595/256 | 595/256 | 4196352/7225 |

The spread example requires the actual input peak. Dividing by $K=2$
would violate the input box. For the square bent control
$r=s=64,\ \sigma_{ab}=(-1)^{[P(a)<0][P(b)<0]}$, triple $(0,64,128)$
reveals exactly group $3$ in either orientation. All $64$ magnitudes
are $512$. At $K=2$ no energy remains, while at $K=8$ the strict test
keeps everything and squared length is $64$.

XOR the last physical index with the offsets below. For each new product
the replay compares the entire absolute array to the corresponding XOR
shift, then counts intersections with the original response. All three
offsets stay within the original physical group.

| Table and orientation | Offsets | Support size | Intersection sizes | Heavy intersection sizes |
| --- | --- | ---: | --- | --- |
| Bias, forward | 1, 512, 1024 | 3076 | 3072, 3076, 2056 | 512, 520, 8 |
| Decoder, forward | 1, 4, 16 | 2056 | 2056, 16, 2048 | 16, 16, 0 |
| Decoder, transposed | 1, 2, 4 | 4 | 0, 4, 0 | 0, 4, 0 |

An intersection strictly between zero and the common size rules out
treating each observed set as a partition class. The underlying tables
still have groups. Can one recover a whole group from a few such arrays
when the within-group shifts are hidden?

## A narrow output half

Apply the [flat lift](lift.md) to the decoder residual with full input
support, $\lambda=-1$, $q=32$ and experimental narrow factor $1/16$.
The twist is constant on $R$ and the high Walsh bit off $R$. Thus the
complementary input $w$ lives on slice $q/2$ and equals
$U^\top P_{R^c}Ux$ there, where $x=u/C$ and $U=A/\sqrt n$.
The replay evaluates both signs of the high bit. In units of the broad
cap $1/\sqrt q$, the output limits are $1$ and $1/16$.

| $R$ | Two peak ratios | Lifted squared length | Original score quotient | Boxes |
| --- | --- | ---: | ---: | --- |
| First half | 1/8, 1/8 | 255/4 | +1 | Fail |
| Second half | 1/4, 0 | 255/2 | −1 | Pass |

The corrected image lies in the first half. For the first choice $w=0$,
and for the second $w$ copies $x$. This tests the same candidate under
two caps. The experimental width and cap do not implement the walk's
shift search or certify its length requirement.

## Reproduction and accounting

From the repository root run `python3 -B artifacts/hs-cube/triple_checks.py`
with assertions enabled and NumPy 2. The recorded run used Python 3.12.16,
NumPy 2.5.5 and `default_rng(49251)`. The order-4096 controls include
signed row and column permutations of Walsh, the
[planted construction](../hs-structure/nonlinear.md#a-common-spike-in-many-columns)
with order-512 Walsh factors and a permutation fixing the first 64 indices,
and a [partial spread](../kh-sprint-2026-12-19/h1/spread.md#a-sign-table-with-small-four-column-sums)
over the field of order 64 with 33 positive lines. The script checks the
spread spectrum and makes no uniform four-row claim for this draw.

One **prescribed** history at order 4096 uses $(r,s)=(256,16)$ and
two bilinear twists defined in `duplicate`. Feed the physical rows
$1,2,4,\dots,1024,768,1280$ as trial signs. Each passes the old-word
bound and gives peak $4096$. One bit of $v$ remains unseen, so each
occupied column label occurs twice. At $B=4,G=2048$ one shift suffices.
The first 2048 physical rows are decoded and the rest get no matches.
Label 768 gives triple $(0,256,512)$ with peak 256, below $L$. This
history exercises repetitions and the successful exit from the chain.

| Input | Growth trials | Last peak | Ordinary forward / transpose | Extra forward / transpose |
| --- | ---: | ---: | ---: | ---: |
| Walsh | 13 | 64 | 18 / 18 | 1 / 2 |
| Signed permuted | 1 | 228 | 6 / 6 | 1 / 2 |
| Planted | 13 | 64 | 18 / 18 | 1 / 2 |
| Spread | 1 | 368 | 6 / 6 | 1 / 2 |
| Square bent | 13 | 512 | 19 / 19 | 2 / 3 |
| Prescribed | 13 | 4096 | 3091 / 17 | 2 / 14 |
| Bias | 15 | 5248 | 24 / 28 | 2 / 1 |
| Decoder | 16 | 16384 | 813 / 34 | 2 / 1 |

Ordinary counts include growth, decoding, replacement, residuals,
additional triples and both lift probes. The lift adds three forward and
two transpose products. Extra calls verify inverse images, missing-word
distance or residual images, and supply the 13 prescribed signs.
There are **zero separate scalar reads**. Oracle setup and multiplication
use known structured fixtures. The counts leave raw-table access unpaid.

Both finite decoder widths exceed the conservative asymptotic prescription.
The script stops shifts after verifying the strict hit fraction, caches
repeated queries within one group and skips bit votes in groups with no
matches. It checks the selected missing word by an extra product against
all rows. These checks do not establish uniform decoding at the experimental
widths. Auxiliary work includes stable sorting, integer histogram transforms
and linear array operations per response. The irregular-singleton fallback
uses floating conditional expectations and can take quadratic work. The
ordinary examples here use only pairs or the full singleton rule.
The experiments leave [unrestricted HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md)
open.
