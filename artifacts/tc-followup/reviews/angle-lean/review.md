# Strict positive cosine cutoffs from a visible prefix

**Supports the stated Gram theorem and reproduces the first-query scan.** This is an internal Codex review for [T](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md), criterion revision `b5b93d2d-6e5b-4679-92be-417d295592cf`. The [source manifest](../../cutoff/lean/SHA256SUMS) has SHA-256 `bef0215e7d96bf55e3643e37533dc3850e840398c53b70e85232001fb227bfa9`. The real-vector interpretation below is a written argument. Lean proves sharpness for scaled Gram completions and sound scanning for two input representations.

## Statement and proof audit

**Accuracy.** The no-message case of the [angle rule](../../angle-bits/theorem.md#how-to-use-the-record) for $0<\tau<1$ has exactly the stopping rule below. The source separates the specification from its proof.

| Module in dependency order | What I checked |
|---|---|
| [Challenge](../../cutoff/lean/AngleGate/Challenge.lean) | `SharpChallenge` requires both an always available failing witness and a passing witness whenever the stage cannot reject. The full test checks the sign before squaring. |
| [Bound](../../cutoff/lean/AngleGate/Bound.lean) | `twoBlocks` clears the unknown length. `sound` keeps the sign condition and handles an arbitrary positive denominator. |
| [Witness](../../cutoff/lean/AngleGate/Witness.lean) | `rejectExample`, `acceptExample` and `sharp` prove the opposite decisions and the equivalence. |
| [Coordinates](../../cutoff/lean/AngleGate/Coordinates.lean) | `mixedSquare` gives `cauchy` by induction. `blockAppend` and the residual Gram imply `prefixRejects` and its specialization `quarterRejects` for integer coordinate pairs, query first. |
| [Scan](../../cutoff/lean/AngleGate/Scan.lean) | `scanStops` inducts on requests. `scanCorrect` uses genuine list prefixes via `Origin`. `scanMeasured` takes residual inequalities directly. Both require an exact fallback. |

The [root module](../../cutoff/lean/AngleGate.lean) imports Witness and Scan. Coordinates and Witness depend independently on Bound. **Elegance.** The same bound drives both representations, and one induction accounts for every stopping position. The private nonpositive-dot construction is longer because it supplies a finite integer witness even for an unattained supremum.

**Correctness.** Let $Q>0$ be the full query energy. At any positive rational cutoff $p/b$ use $B=b^2$, $T=p^2 Q$ with positive integers $p,b$. For the quarter, $B=16$ and $T=Q$. All dots and squared norms, including $Q$, must use one common scale. A nonzero full row with dot $A$ and squared norm $D$ passes exactly when $A>0$ and $B A^2>T D$. Zero denominators have no cosine. The abstract scan theorem allows arbitrary integers $B,T$ and proves equality with the specified Boolean test. The cosine interpretation needs the stated inputs.

Let $a,d$ be the visible dot and squared candidate norm with $d>0$, $v\ge0$ the remaining query energy, and $m=\max(a,0)$. Write $z,r$ for the residual dot and squared length. On $a+z>0$, $r\ge0$, $z^2\le vr$,
$$
 d(a+z)^2\le d(m+z)^2\le (m^2+vd)(d+r).
$$
For $r>0$ multiply the second slack by $r$ to obtain $(mr-dz)^2+d(d+r)(vr-z^2)$. For $r=0$ one has $z=0$. Thus $B(m^2+vd)\le Td$ rejects, including contact. This argument applies to arbitrary real tails.

A Lean `Tail` $(k,Z,R)$ represents $(z,r)=(Z/k,R/k^2)$ with $k>0$. The answer uses $(ka+Z,k^2d+R)$, preserving the sign and squared comparison. In Gram units with scale one, fix the actual hidden query $w$ of squared length $v$. At equality $Z^2=vR$ and $v>0$, use hidden candidate $Zw/(kv)$. For $v=0$, $Z=0$ and any hidden direction of squared length $R/k^2$ suffices. With common scale $s$, divide all Gram quantities by $s$ when converting to physical units. One real hidden dimension suffices for these witnesses. General nonsaturated pairs may need two.

* For a failing tail and $v>0$, $(k,Z,R)=(v,-av,a^2v)$ cancels the visible dot. For $v=0$ the triple $(1,0,Ba^2)$ works because integer $T\ge1$. Over unscaled reals, use squared length $Ba^2/T$.
* When the test cannot reject and $a>0$, $(a,dv,d^2v)$ attains the upper bound. For $a\le0$ one has $Bv>T$. The integer proof uses $(1,cv,c^2v)$ for $c=1+Td-2Ba$. The full dot is positive and the squared slack is $Ba^2+cv(2Ba+c(Bv-T))-Td>0$ since $Bv-T\ge1$. Over arbitrary reals, the candidate $cw$ for sufficiently large positive $c$ works by the same quadratic's positive leading coefficient.

The equivalence concerns a fixed realizable visible prefix and unrestricted hidden vectors. Suppose every proper prefix has positive visible squared length and a nonempty real hidden space. Earlier nested prefixes reveal nothing extra once the current visible block is known. Allowing rows to vary independently lets a single ambiguous row change without altering the other replies. Thus no earlier sound decision exists on that row in the ordered model. This optimality argument is external to Lean. Restrictions on future blocks, cross-row information or messages need separate analysis.

## Boundary checks and trust

The [four review proofs](Checks.lean) include query $(2,6,6\mid1)$ and candidate $(1,0,0\mid u)$. For $u=1/2$ the strict quarter passes. Every integer $u$ fails because $61u^2-64u+13>0$ on the integers. This separates existence in the real hidden space from existence on an integer grid. At zero residual query energy, query $(4\mid0)$ against $(1\mid0)$ passes while $(1\mid16)$ fails. If there is no hidden dimension, this alternative disappears.

The comment about malformed reports in Challenge needs a narrow reading. A missing report or $B\le0$, $T\le0$, $d\le0$ or $v<0$ cannot trigger rejection. A plausible but inconsistent stage $(0,1,0)$ can reject a true full answer $(A,D,Q)=(4,1,16)$ if the source hypothesis is dropped. [Replay](../../cutoff/lean/Replay.lean) treats negative remaining energy as missing and validates every present residual, even after a logical stop. My four invalid inputs checked that it aborts on this inconsistency, a late inconsistency, a truncated triple and a zero full norm. The original twelve [fixtures](../../cutoff/lean/cases.py) also exercise missing stages, a zero visible norm, threshold equality, opposite completions, the first of repeated hits, a different positive cutoff and a one-unit change at $2^{192}$.

The scan takes delayed requests and a delayed full test. Its `reaches` predicate counts through the first hit, including missing reports among the visits. With no hit the scan visits the whole list and pays for the full test, even for an empty list. The validity hypothesis covers every request. It requires neither nesting nor any particular access order.

The clean build used Lean 4.36.0 commit `611c117bfaf7b7ae1cfcf246ce6fba31e8f509e9` with `lake --wfail build AngleGate` and warnings as errors for the executable and audits. I matched the staged source bytes, all seven [original axiom reports](../../cutoff/lean/Audit.lean) and four replay summaries. Separate `#print axioms` checks covered all 16 public theorems and the four review proofs. Only `propext`, `Classical.choice` and `Quot.sound` occurred. I found no `sorry`, custom axiom or native evaluation in the proofs. No Mathlib dependency is needed.

## First validation row on 104 panels

I read the [packed upper triangles](../../selection/collect.py) directly and scaled the binary64 entries by $2^{192}$ using a binary exponent shift with an integrality check. For each candidate 0 through 63 and query 64 I checked the two-by-two Gram inequalities in each constituent group, visible sum and residual sum. The [independent reconstruction](check.py) forms the unseen complement by name. Access starts at the head, adds final normalization with the top layer, then descends one attention/MLP pair at a time. Layer zero and embedding are left for full scoring. I compared all panel input integers across all proper suffixes and each row's answer, fallback flag and visit count. This checks the numerical pair data needed for `Measured`. It does not certify every cross-row entry of a joint Gram or identify saved floating-point summaries with ideal gradients.

| Panels | Rows | Full | Above cutoff | Full scores saved | Logical visits | Available reports |
|---|---:|---:|---:|---:|---:|---:|
| Primary, 64 | 4,096 | 745 | 697 | 3,351 | 16,323 | 24,576 |
| Extra, 8 | 512 | 94 | 34 | 418 | 3,558 | 4,608 |
| Paired, 32 | 2,048 | 241 | 181 | 1,807 | 13,891 | 18,432 |
| Total | 6,656 | 1,080 | 912 | 5,576 | 33,772 | 47,616 |

For T this gives a conditional deterministic cutoff certificate and an exact count. Every first rejection saves one full evaluation relative to direct scoring. Every survivor buys one, including all 912 positives. With exactly reusable nested work, the layer count per candidate is `visited - 1 + paidFull`, giving 28,196 against 47,616 direct. Both pay for heads and queries, and the scan adds summary work. The replay itself reads the full dot, full length and all reports for validation. The visits describe the logical policy. I made no timing measurement or checkpoint run. The [broader plan](../../plans/progressive-cutoff.md) also asks about other queries, cutoffs and retained messages. Those remain outside this review. This internal check supplies no external review or adoption decision.

## Reproduction

From the repository root with Python 3.11.15 and the pinned Lean and Lake on `PATH`, run the following. [The check](check.py) invokes [verify.sh](../../cutoff/lean/verify.sh) with one thread, leaves the fresh build under `/private/tmp` and compares the saved evidence against [the pinned inputs](inputs.sha256).

~~~sh
set -e -o pipefail
r=artifacts/tc-followup/reviews/angle-lean
shasum -a 256 -c "$r/inputs.sha256"
(cd "$r" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$r/check.py" | cmp - "$r/check.txt"
~~~
