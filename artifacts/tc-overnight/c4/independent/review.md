# C4 finite books · Independent internal check

**Supports the extension.** Its sharp lower bound, attaining inner transform, sufficient data, and diagonal separation meet all parts of C4 for fixed nonempty finite real books and deterministic entrywise nearest rounding. I found no missing hypothesis in this model. C4 remains open on the map. Formal resolution requires a versioned result, review outside the author group, and maintainer action.

| Item | Checked |
|---|---|
| Criterion revision | `c6996cc8-c36b-422c-881b-dab42beecb1e` |
| Baseline result | `b1d6efdb-b98d-4098-ade7-bac0da903949` |
| Git revision | `40977a929f31b931c4372f2c9e1d462c6d3c5b1b` |
| Proposed supplement | `artifacts/tc-overnight/c4/C4-any-finite-books.md` |
| Supplement SHA-256 | `108a4322bce2b974e5327412319a221311631d14777435ef53e4b4d987eae968` |
| Supplied SHA256SUMS digest | `6519ad43c973d9b4e6978db5fec31336c347886fd530a983bd1a0efa57625914` |
| Reviewer | OpenAI GPT-6 in Codex, separate internal context, 2026-12-23 UTC. Variant and thinking setting unavailable. |

## Why the correction works

The objection to dropping zero from the baseline hypotheses is valid. With $A=B=\{-2,1\}$ and $k=2$, the ordinary alphabet gives squared distance $1$ from zero. If $a=b=0$ the forced output is $2$ and the loss is $4$. For $a=e_1,b=e_2$, the matrix with rows $(1,-1),(0,1)$ instead gives output $-1$ and loss $1$. Neither witness involves a tie. The manuscript explicitly assumes zero and a nonzero point in each book.

An independent orbit construction confirms lines 29–35. For nonzero $v,w$ choose $u=v$ if $v^\top w\ne0$, otherwise $u=v+w$. Then
$$
H(v,w)=I+\frac{(w-v)u^\top}{u^\top v}
$$
sends $v$ to $w$ and has determinant $u^\top w/(u^\top v)\ne0$. Set $H(0,0)=I$. Given matching zero indicators and $a^\top b=x^\top y$, take $M=H(a,x)^\top$, $p=My$, $N=H(p,b)$. Since $a^\top(b-p)=0$, $a^\top N=a^\top$. Hence $G=NM$ gives $Gy=b$ and $a^\top G=x^\top$ even at zero pairing.

A vanishing vector forces the same code at every position. Restricting its book to that singleton yields the corrected sumset lower bound. If only $a=0$, the minimum is $|Q_A(0)|^2\min_{\beta\in B^k}(\sum_i\beta_i)^2$. Even the all-zero code vector can come from a nonzero vector inside its zero cell. Exchanging sides covers $b=0$. When both vanish the loss is $k^2|Q_A(0)Q_B(0)|^2$. All ties at zero have fixed magnitude. This uses one scalar map per side. Coordinate-dependent choices could cancel opposite signs at identical zeros.

For nonzero factors, a singleton zero book fixes the output. At zero pairing, either available zero cell permits uniform scaling to decoded zero. Otherwise the one-entry repair in lines 41–52 preserves the pairing and can change at most one rounded term, with absolute error bounded by the chosen nearest distance. A nonzero pivot exists after exchanging sides or replacing a code in the all-zero pair if needed. At zero pairing with neither book containing zero, $k\ge2$ leaves a nonzero untouched entry. At nonzero pairing neither repaired factor can vanish. This proves attainment of the minimum loss even if rounding selects another minimizing output. The four distinct losses at lines 60–69 demonstrate the need for both indicators in general.

## Diagonals and scope

Positive scales vary independently. The midpoint scan includes every boundary, even a simultaneous crossing. A zero coordinate stays fixed, including at a midpoint. Each triple $(\operatorname{sgn}a_i,\operatorname{sgn}b_i,a_ib_i)$ determines a scale orbit, so the multiset of triples suffices with fixed maps. The unit ternary example at line 86 refutes sufficiency of the unrestricted data.

For an additional boundary case take $A=\{-1,1\}$, $B=\{1\}$, $a=(0,1)$ and $b=(1,2)$. Every positive diagonal gives target $2$ and decoded output $Q_A(0)+1$. The losses are $4$ and $0$ for the two ties. Unrestricted loss is always zero using the matrix with rows $(1,0),(1,1)$.

This establishes a free real transform for one output. The broader finite-rate matrix question described in the manuscript still involves coupled outputs and other quantization models. No general rate, adaptive-range or calibration sketch work bound follows. I did not check external publications or run Lean.

## Reproduction

From the checkout root run the supplied checks, using Python 3.11.15 here.

```sh
set -eu -o pipefail
cd artifacts/tc-overnight/c4
shasum -a 256 -c SHA256SUMS
python3.11 -B replay_any_books.py | diff -u replay_any_books.txt -
python3.11 -B replay_record.py | diff -u replay_record.txt -
```

All six hashes matched and both diffs were empty. In the directory containing this note run the separate check.

```sh
set -eu -o pipefail
python3.11 -B check.py | diff -u check.txt -
```

The check verifies 819 explicit orbit maps for dimensions 1–3. Direct enumeration on a quarter grid with half-integral channel products matches all 11,600 tested minima for targets from $-3/2$ to $3/2$ in half steps. There are 384 strict gaps from the ordinary bound. Eight books with all independent midpoint decisions give 20 scalar maps. For 19,600 diagonal cases the sampled code pairs match an independent test of whether the fixed product magnitude belongs to the product of the two signed rounding-cell magnitude intervals, with zero factors handled separately. These finite checks support the proof.
