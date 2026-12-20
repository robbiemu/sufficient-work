# Generating all the addresses in near-linear time

[Working draft in TeX](../../../drafts/rank-dispersers-and-hadamard-signing.tex) · [PDF](../../../drafts/rank-dispersers-and-hadamard-signing.pdf) · [H1 criterion](../../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md)

## What changes for H1

At order $d=2^k$, either of these promises now suffices for deterministic selection and all transforms in $d\,\mathrm{poly}(k+1)+O(md(k+1))$ time, even at $m=1$.

* The dephased binary rank is at most $k+1$. This includes [the nonadaptive obstruction](probes.md). The label recovery is adaptive.
* The table is within $ad$ changes of an unknown signed, permuted Walsh table, for each **fixed** $a$. The polynomial degree and constants can depend on $a$. [Finding a center](area_alignment.md) and [bounding the correction rank](trade_rank.md) are separate requirements. The appendix gives a shorter subsequence proof of bounded rank.

Both promises use raw sign access. All setup is charged. The peak uses $\log(2md)$, which suffices for [the requested $\log(4md)$ factor](https://arxiv.org/html/2609.05641v1#S7). The weighted selection proof counts the $d$ actual outputs. Arbitrary supplied Hadamards need satisfy neither promise. These results concern peaks, independently of [low-bit layer error](../h2/README.md).

The [old field construction](hitting.md) generated addresses at a cost above $d$ times every fixed polynomial in $k$ in its displayed bound. Theorem 1 gives a polynomial-time construction of polynomially many integer $r\times n$ matrices. Over **every field** each $r$-space has at least one injective matrix in the list. The winning index may depend on the space and field. The construction uses no dimension-dependent advice. For binary equations with independent rows $B$, some $AB^\top$ is invertible. Enumerate $A^\top w$ for all binary $w$ and all listed $A$. The cost of hitting all consistent systems of rank at most $b$ on $n$ bits is $2^b\,\mathrm{poly}(n+1)$ including generation. The two uses take $n=2k$, $b=k$ or $b\le k+O_a(1)$.

## Why both defects matter

First power an [all-fields dimension expander](https://arxiv.org/pdf/1411.7455#page=19) and average short sums of binary combinations. Joint expansion on large subspaces forces high expected rank. In odd characteristic a fresh binary step can change the rank law. Drawing the length uniformly up to $T-1$ bounds the expected increase by $k/T$ by telescoping. In Lemma 4 the choice $L=\lceil10/\delta\rceil$, $T\ge64/\delta$ makes the total forced drop exceed the initial rank bound.

For a test space $U$, repair a candidate $A$ by adding $P^\top Q$. Watch the kernel on $U$ and the annihilator of $AU$ together. For instance, over the binary field, start with five zeros and nine ones on the diagonal and use the same coordinate projection onto $0,1,5$ for $P,Q$. Nullity drops from five to four, but both defects now contain $e_5$. An old map observing just the first five coordinates misses it. Retaining the update rows fixes that problem. The geometric weights in (6) permit **one common bit string** to refresh all the auxiliary maps. There are only constantly many choices at each of logarithmically many steps. At small nullity the construction enumerates coordinate repairs.

The constants are extremely large. The argument gives an asymptotic existence and generation guarantee. It offers no practical runtime estimate for the full list.

## Published comparisons

* [Goyal and Guruswami, Table 1 and Theorems 16–21](https://drops.dagstuhl.de/storage/00lipics/lipics-vol400-fsttcs2026/LIPIcs.FSTTCS.2026.34/LIPIcs.FSTTCS.2026.34.pdf#page=5) distinguish short lists from uniform generation. Theorem 16 gives $O(nr^2)$ maps with rank- and field-dependent setup. Theorem 20 allows $(qr\log n)^{O(r^2)}\mathrm{poly}(n)$ time. Theorem 21 requires large primes. These statements leave the balanced binary generation target open as an upper-bound comparison.
* [Guo et al., Theorem 5.8](https://arxiv.org/pdf/2604.13431v2#page=30) have an exponential-in-rank factor in their general construction. [Hoza and Lv, Theorem 6](https://drops.dagstuhl.de/storage/00lipics/lipics-vol353-approx-random2025/LIPIcs.APPROX-RANDOM.2025.35/LIPIcs.APPROX-RANDOM.2025.35.pdf#page=4) treat the related problem of hitting consistent equations. Ordinary pointwise hitting permits the successful index to depend on the syndrome too.
* [Cohen, Doron and Goldgraber, Corollary 4.9](https://arxiv.org/pdf/2609.32834v2#page=31) applies over a field larger than the desired rank. Taking an extension of a fixed finite field, expanding output coordinates and composing with Theorem 1 gives $n\,\mathrm{poly}_q(r)$ maps at polynomial cost for that field. The shorter family can depend on the field.

These are comparisons with stated theorems. The search does not establish priority.

## Reproduce the checks

From the repository root, supply Tectonic 0.17.0 and Python 3.11 or later. The PDF was checked using the cached TeX bundle after its first use. Omit `--only-cached` for a fresh cache if downloads are allowed.

```sh
output=$(mktemp -d)
tectonic --untrusted --only-cached --keep-logs -o "$output" drafts/rank-dispersers-and-hadamard-signing.tex
cd artifacts/kh-sprint-2026-12-19/h1
python3 -B disperser_check.py
python3 -B field_check.py
python3 -B probe_checks.py
python3 -B area_check.py
python3 -B pivot_check.py
```

The [binary check](disperser_check.py) covers 335 quotient averages, 18,432 rank updates, a 256-seed correlated refresh with mean weighted loss $65/64$ from six, and 80 width cases. It includes the missing-coordinate regression above. The [independent check](field_check.py) covers 542,451 updates over two fields, short walks over three, the two rational potential bounds, and 70,515 binary matrices with at most four columns. It also checks a diagonal change violating orthogonality and a sample whose decoding reads must be counted separately from panel rows. The [pivot](pivot_check.py), [alignment](area_check.py) and [rank-one](probe_checks.py) checks use finite substitute schedules with full validation. In particular hitting just the initial changes can miss a four-cell later residual. None of these checks run the impractically large full schedule. There is no Lean proof of the new construction.
