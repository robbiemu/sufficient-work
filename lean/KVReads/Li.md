# Certified candidate generation for Li’s sparse attention sample

[Paper](../../drafts/certified-candidate-generation-for-li.pdf) · [TeX](../../drafts/certified-candidate-generation-for-li.tex) · [Main theorems](Li.lean) · [Question](../../investigation/def232a0-6d5d-41b4-a0d8-bb09ecb33890.md) · [Enumeration criterion](../../records/fea06cb0-a5cd-4404-8e79-3e1db1107b41.md)

[Li’s Appendix F.2](https://arxiv.org/html/2610.24991v1#A6.SS2) asks how to avoid a linear key scan while certifying sample recall. [Appendix A.9](https://arxiv.org/html/2610.24991v1#A1.SS9) measures the weight of sampled keys missed by the index. Our reader returns **every sampled address** almost surely. It also implements the idea in [Appendix F.3](https://arxiv.org/html/2610.24991v1#A6.SS3) of buying a starting level before drawing the marks.

## Read the top-level proof

Start with [`KVReads.Li`](Li.lean). The input is the original array of rational keys with $B$ blocks of $m$ rows. An address is the block number and its local row, even for duplicate keys. A test is a head at a level. The query input has $H$ tests, a duplicate-free list of window addresses per block and the original finite BF16 values. Keys, queries and values have dimension 128. [`Index.Fits`](Li/Index/Basic.lean) bounds the absolute numerators and positive denominators of key and query coordinates by $2^b$.

| Statement in paper order | What Lean proves |
| --- | --- |
| Theorem 1 · `joint_retrieval` | [`WriterPaid`](Li/Reader/Writer.lean) covers construction. For every writer tape the published source equals the original keys. For every fixed live call with positive rational thresholds, [`Supplied.agreement`](Li/Reader/Supplied.lean) gives the entire coupled list of original IDs and zero missed sample weight almost surely. [`Certified.polynomial`](Li/Reader/Certificate.lean) bounds the expected work of the entire grid. |
| Corollary · `supplied_growth` | If each supplied level is at least the corresponding [paid level](Li/Reader/Raised.lean), a single sublinear bound covers all the replies in the growth family below. The width budget now includes the rational thresholds. |
| Theorem 2 · `paid_start` | The same reader chooses one level per head. [`OneLevel`](Li/Reader/Paid.lean) adds its scale, proposal budget and simultaneous error bound to the retrieval guarantee. The [eight-line example printed in the paper](Li/Example.lean) derives the explicit risk from this theorem. |
| Theorem 2 · `paid_growth` | For $B=m^2$, fixed $H$, bounded window cardinality and polylogarithmic $b$, one uniform bound dominates expected bit work and expected aligned 128-byte line reads. It is $O(n^{1-1/1500000}\operatorname{polylog}(n+1))=o(n)$ on $n=m^3$. |

The order of quantifiers matters. A writer tape is fixed before the live query. For a fixed call, the reader draws fresh independent bits. Earlier calls may inform the current query before this draw. Reusing the call’s marks to choose its own inputs is outside the theorem.

## What the index skips

1. [`publish`](Li/Reader/Publication.lean) stores each original block and an integer directory. [`Index.tagged_strict`](Li/Index/Tag.lean) protects strict score order. [`Index.recovered`](Li/Index/Block.lean) recovers an original row from the winning integer dot product. [`Index.checked_read`](Li/Index/Query.lean) charges the **whole** integer query, including the unused bins, plus the original score of a winner for each block and test. Every block incurs this cost.
2. [`prepare`](Li/Reader/Call.lean) materializes the maxima, summary and thresholds. A [directed exponential](Li/Weight.lean) bounds the largest weight of each block at $p=\operatorname{bits}(n)+24$ fractional bits. Let $V_h$ be the sum of these upper bounds for head $h$, and $D_h$ the exact dense denominator after shifting by the true maximum. With $k=H2^{18}$, the paid level $\tau_h=V_h/k$ lies in $[D_h/(mk),2D_h/k]$. The [rounded caps](Li/Grid/Budget.lean) satisfy $\sum_j c_j\le 1+Hk$.
3. [`query`](Li/Reader/Call.lean) uses [gaps and local tests](Li/Marks.lean) to jump over runs of unproposed rows. [Right-closed dyadic cells](SharedMarks/ChargedBits.lean) give dyadic draws their expansion ending in ones. The [coupling](Li/Reader/Tape.lean) produces the independent continuous mark law on all addresses. One mark per row is shared across every test. Auxiliary marks used only to complete the proof tape are never requested. [`Certified.skips`](Li/Reader/Certificate.lean) gives probability $(1-c_j)^m$ of no proposals in block $j$. On that event [`Completed.no_tests`](Li/Reader/Skips.lean) rules out local tests on **every** attempt. [`OneLevel.blocks`](Li/Reader/Blocks.lean) bounds the expected number of blocks with any proposed address by $m(1+Hk)$.
4. Let $F$ contain the winners, $P$ the proposed rows, $R$ the window and $S_h$ the reported non-window hits. After the integer search, [`Access.unchanged`](Li/Reader/Access.lean) allows arbitrary changes to original scores **outside** $F\cup R\cup P$ and values **outside** $R\cup\bigcup_h S_h$ without affecting any observation. [Expected counts](Li/Reader/Counts.lean) concern distinct original addresses. The claim holds with the integer search results fixed. The index can inspect encoded copies even when the corresponding original keys stay unread.

## What is guaranteed

[`Completed`](Li/Reader/Completion.lean) connects a single return value to the [full scan](Li/Reader/Recall.lean), the [FP32 emission](Li/Reader/Emit.lean), the original addresses and the [charges](Li/Reader/Debits.lean). A completed list is a `Finset` built from the [explicit local lists](Li/Reader/Lists.lean) by disjoint concatenation. Sorting is only for replay. With a flat query and threshold one, [`ExactLists.all_hit`](Li/Reader/Recall.lean) gives $n-|R|$ IDs. This output alone can be linear.

- **Both policies.** Joint equality permits a controller to inspect any sequence of the supplied replies. The program pays for the full grid up front. Exact sample recall places no small bound on ordinary attention weight behind unopened keys. That is [K3](../../investigation/4a3f1fea-5093-48ff-9bec-50b9d2affce3.md).
- **Only the paid policy.** The [failure event](Li/Reader/Result.lean) includes nonreturn and any decoded FP32 vector with Euclidean error greater than 5% of its head’s original attention-weighted value RMS. The reference uses the original dense exponential weights. For every finite input the probability of this event is at most $401/8192<0.05$ **for the entire call**. [Second moments](Li/Accuracy/Moments.lean), [tail inequalities](Li/Accuracy/Risk.lean), [coefficient and rounding bounds](Li/Accuracy/Ratio.lean) and the [actual integer computation](Li/Accuracy/Integer.lean) give [`Accuracy.oneHead`](Li/Accuracy.lean). [`Certified.simultaneous`](Li/Reader/Paid.lean) uses a union bound across heads. No independence across heads is assumed. [`Ready.zero_words`](Li/Reader/Completion.lean) proves exact `+0` words at zero RMS for either policy on **any** stream yielding a receipt. [Integer rounding](SharedMarks/ChargedPayloadWork.lean) chooses the nearest finite FP32 word, ties to even, and normalizes every zero to `0x00000000`.
- **Limits.** The error control is probabilistic. A particular tape can fail. The reader has no adaptive accuracy test or dense fallback. Its fresh ideal marks and rational thresholds do not reproduce Li’s hashed kernel or all levels of the exact grid $2^{-j/4}$. The earlier [geometric construction](../../artifacts/kv-cache-reuse/li-k-search/shallow-sampling/proof.md) has its own bound in terms of distinct hits at reached levels. That argument and the [finite-mark extension](../../artifacts/kv-cache-reuse/li-k-search/rational-inputs/finite-marks.md) have written proofs. They are outside this Lean theorem.

## How the charges reach the theorem

The [writer](Li/Reader/Writer.lean) processes a fixed append history with the block size declared in advance. The [slot proof](Li/Reader/Writer/Slots.lean) gives disjoint aligned locations, including the original keys. The published index uses $O(n(b+\operatorname{bits}(n)+1))$ bits. The expected work over the writer’s tapes for $n$ appends is $O(n(b+\operatorname{bits}(n)+1)^8)$. Query guarantees hold for every construction outcome. The growth family compares full-block boundaries and makes no claim about resizing an existing cache.

[`result_iff`](Li/Reader/Result.lean) characterizes an unbounded run by its finite observations. Fuel counts how many attempts of one continuing execution to observe per block. There is no prescribed timeout. Restarting the whole query repeatedly would require paying for those restarts. Every successful observation agrees. [`Marks.bad_mass`](Li/Marks/Tails.lean) bounds the probability of an inconclusive pass. [`Marks.paid_run`](Li/Marks.lean) accounts for addressed fair bits, gap inversion, refinement and all retries. [`Cost.oracle_paid`](Li/Cost/Oracle.lean) supplies the actual score and directed exponential cost to the local test.

[`Cost.work` and `Cost.lines`](Li/Cost/Ledger.lean) are functions of the purchased records and the receipt. [`Cost.expected`](Li/Cost/Expectation.lean) and [`Certified.polynomial`](Li/Reader/Certificate.lean) bound the expected charge, with infinite cost assigned on divergence. For fixed $H$, the length terms are $Bm^{1-1/500000}+B+|R|+m^2\sum_j c_j$. The remaining factor has degree 20 in the combined widths. [`Cost.paid_sublinear`](Li/Cost/Asymptotic.lean) proves the limit. Constants and the exponent make this a theoretical result.

The tariffs assume indexed input records and bit streams, a retained cache and local addressing inside each block after setup. Backing records are charged again on repeated visits. Internal arithmetic and scratch operations are counted as bit work. The bound gives no physical cache-miss, memory-allocation, peak workspace or serving-time guarantee. The model excludes hidden work inside a user-supplied lookup.

The [integer reader](Halfspace.md) supplies the range search, construction and tariffs. Its output theorem does not imply sample recall or this reader’s error bound. The [fixed-BF16 reader](SharedMarks/ChargedFixedBF16-v3.md) supplies sampling and rounding lemmas. Here the proofs establish the joint law for the new caps, purchase of the maxima and thresholds, exact list recovery, receipts and simultaneous error for this particular computation.

## Reproduce the checks

Use the pinned [Lean toolchain](../lean-toolchain) and [Lake dependencies](../lake-manifest.json). From the repository root with Bash, Git, Python 3 and the Mathlib cache available, run the following commands. The manuscript inventory also checks the Li manifest on platforms without `sha256sum`.

```sh
set -eo pipefail
python3 -B scripts/check_manuscript_coverage.py
cd lean
lake --wfail build KVReads.VerifyLi KVReads.AxiomAudit KVReads.Li.Index.Replay \
  KVReads.Li.Marks.Replay KVReads.Li.Cost.Oracle.Replay \
  KVReads.Li.Accuracy.Replay KVReads.Li.Replay
lake env lean -DwarningAsError=true KVReads/VerifyLiAxioms.lean
lake env lean -DwarningAsError=true --run KVReads/Li/Index/Replay.lean --full
lake env lean -DwarningAsError=true --run KVReads/Li/Marks/Replay.lean
lake env lean -DwarningAsError=true --run KVReads/Li/Cost/Oracle/Replay.lean
lake env lean -DwarningAsError=true --run KVReads/Li/Accuracy/Replay.lean
lake env lean -DwarningAsError=true --run KVReads/Li/Replay.lean --emit \
  | python3 -B KVReads/Li/reference.py --check
```

[Named checks](VerifyLi.lean) cover 102 declarations in paper order. The [strict audit](VerifyLiAxioms.lean) checks every loaded project declaration under `KVReads.Li`, `KVReads.Halfspace`, `KVReads.SharedMarks` and `KVReads.Moments` for dependencies beyond `propext`, `Classical.choice` and `Quot.sound`. The five replays are tests and supply no premises to the proofs.

| Program | Check |
| --- | --- |
| [Index](Li/Index/Replay.lean) | Tagged scores, ties, a negative fractional maximum and the line charge. The optional `--full` switch adds the wider integer search. |
| [Marks](Li/Marks/Replay.lean) | Joint hits, equality after four local retries, a terminal gap retry with forbidden mark and test callbacks, full and empty inputs. |
| [Local tests](Li/Cost/Oracle/Replay.lean) | Substitution of the actual weight charge into the per-pass allowance on a retry and a skipped block. |
| [Accuracy](Li/Accuracy/Replay.lean) | Empty output, zero denominator, BF16 extremes, cancellation, signed zero, heavy and light rows, and both signs of two FP32 midpoints. In particular $-2^{-150}$ produces `0x00000000`, and $-3\cdot2^{-150}$ produces `0x80000002`. |
| [Published reader](Li/Replay.lean) and [independent reference](Li/reference.py) | Six block receipts, seven thresholds and ID lists, and all 896 FP32 words in Section 9. The reference decides membership on the full tape with rational inequalities, cross-checks it with 160-digit decimal exponentials and compares adjacent FP32 candidates as exact rationals. |

A separate exact check in the Python reference compares all 64 joint list probabilities for four flat rows with window row 2 and thresholds $3/2,2,4$. It integrates the conditional marks and the geometric gaps as rational probabilities, including the outward rounding of the proposal cap.

In the supplied-grid call, row 2 needs no original key or value. The paid rule on the same data reports the entire pool. In the shifted paid call, the reader still buys both maxima, uses only row 1’s original key in block 0 and needs no value in that block. The executable guards against skipped mark and value requests. Replaying after the same integer batches also guards the unused original scores. Remove the pipeline and `--emit` to see the individual replies. Run `python3 -B KVReads/Li/reference.py` for the independent ratios, first words and errors relative to RMS.
