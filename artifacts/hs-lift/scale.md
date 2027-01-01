# A paired-column control at width 1,024

With public Walsh pair labels and 512 independent hidden swaps, **identification takes 512 reads** for either [learned order](learning.md#transfer-to-paired-columns). For signing, both stop immediately on a constant vector. With one active member per pair, **every successful transcript needs at least 444 reads** by the [paired-column bound](../hs-transcripts/pairs.md#why-442-and-443-fail). We obtain a guarantee of **464 reads for every orientation in binary order**. The learned part chooses the next pair. The certificate supplies the distinction between the two inputs.

These are separate single-input problems. A read in the first odd row reveals one orientation. If pair labels must first be obtained from the nine prefix rows, add $9\cdot1024$ scalar reads to that protocol. We count incremental probes with free public computation and mask search.

Run with standard-library Python (tested on 3.15.2, one process, about one second).

~~~sh
python3 -B artifacts/hs-lift/scale.py
~~~

## The two orders

Use physical order to break ties. On the active input all features tie except fourth. The fitted ID score ignores fourth. For the HS score each unknown label earns two points for at least 25% of the maximum quartet count and one more for at least 50%, with zero points if all counts vanish. A quartet contributes when the three known labels XOR to the candidate. The [replay](scale.py) checks the specialization below on binary order and seed 300 at every step by cubing the Walsh transform of the known-set indicator and transforming back. Divide by $512\cdot6$ since repeated indices cannot give an unknown label.

**HS fills a nested sequence of affine flats.** Start with the first label. After filling a flat $P$ of size $p$, the next read $v$ is the first remaining label as all counts vanish. Write $V=v+(P-P)$. With $s>0$ points of $V$ read and $s<p$, a candidate in the rest of $V$ has $sp/2$ triples with two points in $P$, plus at most $s(s-1)/6$ triples wholly in $V$. Each unordered pair determines its third point. Outside $P\cup V$ the count is zero. Thus every candidate left in $V$ earns all three points and HS fills it in physical order. For instance, after labels $0,1,2$ it takes $3$ even if $4$ is physically earlier. In binary order both policies coincide.

The [448-read example](../hs-transcripts/pairs.md#finite-bounds-at-width-1024) has positive observed orientations. The replay confirms the odd peak $28+64=92$ and a valid even peak. ID can visit that support if it comes first physically. Its 64 omitted labels affinely span all nine dimensions. HS leaves every omission inside a single affine hyperplane once it has read 256 labels, so this particular witness cannot be its prefix.

## What the replay returns

Let $W$ be raw Walsh on nine bits. On the constant vector repeat $q_0(y)=(-1)^{y_0y_1+y_2y_3+y_4y_5+y_6y_7}$ within each pair. Odd rows vanish and the even peak is 64. On the active input, with orientations $\omega$ observed on $R$, free set $U$ and $u=|U|$, accept active signs $z$ exactly when
$$
 \|Wz\|_\infty\le92,\qquad
 u+\|W(1_R\omega z)\|_\infty\le92 .
$$
Unobserved swaps can reinforce any odd row. The logarithm enclosure in [learn.py](learn.py) gives the integer budget for each input.

For each physical order drawn by Python's Random(seed).sample(range(512),512) with seeds 300 through 363, use the same 16 proposals $q$ for both policies. Start with $q_0$, then draw 15 quadratic signs with one stream seeded 111, one getrandbits(1) coefficient per lexicographically ordered pair of distinct bits. For each $q$ schedule just its earliest odd pass up to the guaranteed cap, using $z=\omega q$ on $R$ and $z=q$ on $U$. This schedule uses public data alone. The odd bound never increases as one more term enters the sum and $u$ falls by one. Try in increasing depth, then proposal order. Read only the required prefix and check both peaks before returning.

| Test on 64 layouts | ID min / sum / max | HS min / sum / max |
|---|---:|---:|
| Sufficient cap covering all answers | 472 / 30208 / 472 | 471 / 30144 / 471 |
| All positive | 462 / 29690 / 466 | 462 / 29660 / 465 |
| Shuffled signs | 462 / 29691 / 466 | 462 / 29662 / 465 |
| Aligned to ID | 463 / 29735 / 466 | 462 / 29662 / 465 |
| Aligned to HS | 462 / 29694 / 466 | 463 / 29712 / 466 |

Shuffled signs use the 512 bits of Random(9000+seed).getrandbits(512), low bit for label zero and one for negative. Both policies face both alignments. Set $\omega$ to the targeted policy's first scheduled $q$, making its proposed $z$ positive on $R$. The constant even row then has magnitude at least $512-2u>92$. A good odd proposal can therefore fail. All tested paths found a passing mask in the short list. The caps below allow exhaustive fallback. Neither the caps nor the observed depths establish optimality or a one-read advantage for the exact stop.

## Why a mask exists for every answer at the cap

Fix any $\omega$ on $R$. For the proof take $q=(-1)^Q$ for a uniform binary polynomial of degree at most two, including affine terms. Set $z=\omega q$ on $R$ and choose the signs on $U$ uniformly subject to $\prod_y z_y=1$. We compare two probabilities in this same experiment. A strict gap proves existence and permits deterministic enumeration and exact checking at the cap without more reads. Such a search can be exponential. The proof does not guarantee success of the 16 proposals.

**Even failure.** The evaluations of $Q$ are six-wise independent. A dependence on $m\le6$ distinct points would have even $m$ and make the matrix of rows $(1,y)$ satisfy $A^TA=0$ over the binary field. Its rank would be at most $m/2$, allowing at most $2^{m/2-1}<m$ distinct rows with first coordinate one.

Put $r=512-u$. For one even row let $s$ be its signed sum on $R$. Every full row product is positive, so its sum is a multiple of four. Conditional failure probability equals
$$
 g(s)=2^{1-u}\sum_{\substack{0\le j\le u,\ s+u-2j\equiv0\bmod4\\ |s+u-2j|>92}}\binom uj .
$$
For $a=34+(r\bmod2)$ and $b=a+2$, take $P(s)=s^2(s^2-a^2)(s^2-b^2)$, nonnegative on the allowed parity. The replay verifies $P>0$ wherever $g>0$ and maximizes $g/P$ there by exact fractions. By the second, fourth and sixth independent-sign moments and a union bound, the even failure probability is at most
$$
 E_u=512\max(g/P)\,r[15r^2-30r+16-(a^2+b^2)(3r-2)+a^2b^2].
$$
For $u=30,40,41,48$ these bounds are below $0.404,0.360,0.356,0.332$ respectively.

**Odd success.** A quadratic sign on $k$ bits with polar rank $2j$ has peak $2^{k-j}$ by [squaring the Walsh sum](../hs-transcripts/pairs.md#why-442-and-443-fail). A uniform alternating form in even dimension $2m$ is nonsingular with probability $\prod_{i=1}^m(1-2^{1-2i})$. The first row must be nonzero, then splitting off a paired plane leaves a uniform alternating form on the complement. In odd dimension $k$, count the $2^k-1$ possible radical lines and nonsingular forms on each quotient, dividing by $2^{\binom k2}$. This gives maximal rank probability $p_k=\prod_{j=3,5,\ldots,k}(1-2^{-j})$.

Rank eight gives peak 32 on nine bits. It therefore suffices that $\|W(1_Uq)\|_\infty\le60-u$. For **any** layout at $u=30$ this is automatic and $p_9>0.839>E_{30}$, giving a fallback at 482 reads.

In **binary order** the last 48 labels are two aligned blocks of sizes 32 and 16. Require nonsingularity on the four low bits and maximal rank globally. The five low bits then have rank four. The two block peaks are 8 and 4, so the odd bound is $48+32+8+4=92$. After splitting off the four nonsingular bits the remaining form on five dimensions is uniform, since the untouched alternating block was uniform independently of the cross terms. Thus success probability is at least $(7/16)p_5=1519/4096>E_{48}$.

For **shuffled layouts** the replay tests $u=42,41,\ldots,31$ in that order. Violation of the sufficient restriction bound means $Q|_U$ is within Hamming distance $u-31$ of a restricted affine word. Write $C$ for the restricted quadratic evaluation code, $h$ for the affine code dimension and $B$ for this Hamming ball about zero. Union over affine words bounds violation by
$$
 L_U=2^h\frac{|C\cap B|}{|C|}
 =2^{h-u}\sum_{v\in C^\perp}\sum_{x\in B}(-1)^{v\cdot x}.
$$
The equality follows by character orthogonality. Binary elimination gives the ranks and dual basis. The inner sum counts choices inside and outside the support of $v$ by binomial coefficients. Skip dual dimensions above twelve. Stop at $p_9-L_U>E_u$. At $u=41$ the 64 ID suffixes all have $h=10$ and $L_U>0.742$. All HS suffixes have $h=9$ and $L_U<0.372$. Filling the first half-flat cuts the number of possible affine restrictions here. Can one exploit overlap among the forbidden balls, or the sign of the deleted Walsh sum, to close more of the gap to 444?
