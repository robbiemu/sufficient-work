# Certified attention from integer halfspace sums

[Current paper (PDF)](../../drafts/certified-attention-from-integer-halfspace-sums-v2.pdf) · [Lean companion to v2](../../drafts/certified-attention-from-integer-halfspace-sums-v2.md) · [TeX](../../drafts/certified-attention-from-integer-halfspace-sums-v2.tex) · [Main theorems](Halfspace/Theorem.lean) · [Named checks](VerifyHalfspace.lean) · [Research question K](../../investigation/6ff60e91-f7a4-4257-ba96-5232ea94e392.md)

## What the theorem guarantees

For a nonempty append-only history of 128-coordinate keys and finite BF16 values, the reader returns one FP32 vector per query head. Write $o$ for real softmax attention on the original inputs with logits $q^\top k_i/\sqrt{128}$, $w_i$ for its unnormalized weights and $M^2=\sum_i w_i\|v_i\|_2^2/\sum_i w_i$. If $x$ is the vector decoded from the returned words, then

$$
\|x-o\|_2\le \frac{1439}{100000}M.
$$

At zero RMS every output word has all bits zero. The statement holds simultaneously on every head. The writer may choose different trees on different tapes. **Every tape gives a valid publication for every future batch**, so the probability of a tape admitting even one failing query is zero. This covers a query chosen after seeing earlier outputs. The reader draws no random bits.

In `native_attention` the keys and queries are finite BF16. In `lattice_attention` their coordinates are signed integers in units of $2^{-133}$, with no bound on the alphabet. The value restriction remains in force. Both theorems construct the index from the original words. The [call](Halfspace/Call.lean) materializes one vector of receipts. `Certified.head`, `Certified.output` and `Certified.bill` refer to those same receipts. The original arrays appearing in the proof of a query specify its target. The running reader uses the published directory and the query.

Let $L$ be the bit length of $n$, $b_K$ the largest magnitude bit length of any key so far and $b$ the maximum of 1, $b_K$ and the query bit lengths. Set $\alpha=1-1/500000$.

| Quantity | Bound for fixed head count |
| --- | --- |
| Worst-case query bit work and aligned 128-byte backing lines | $O(n^\alpha(b+L+1)^6)$ |
| Published index, excluding the original backing | At most $2n$ tree pages and $O(n(b_K+L+1))$ bits including the directory |
| Expected work of **all** appends and rebuilds through this prefix | $O(n(b_K+L+1)^8)$ for a fixed history |
| Saved diagnostics per head | $O((b+L+1)^2)$ bits, excluding arithmetic scratch and optional line staging |

Native magnitudes fit 261 bits. The [growth proof](Halfspace/Growth.lean) allows any schedule eventually bounded by $C(1+\log(n+1))^c$ for fixed real $C\ge0,c$. On that schedule `uniform_lattice` gives one $o(n)$ query bound for all permitted inputs and tapes, and a polylogarithmic expected amortized append bound. `native_growth` uses the constant schedule. One binary carry can still rebuild the full prefix. An arbitrarily wide query pays for its own precision.

## Where the paper enters Lean

Names are relative to `KVReads.Halfspace`. The [verification entry point](VerifyHalfspace.lean) prints the axiom dependencies of the named steps.

| Step | Executable and declarations to inspect |
| --- | --- |
| Remove common columns and turn equality into a strict sign | [Mask](Halfspace/Geometry/Mask.lean) and [dual point](Halfspace/Geometry/Dual.lean) · `Geometry.Mask.build_valid`, `Geometry.Mask.Valid.iff`, `Geometry.query_pos_iff`, `Geometry.query_ne_zero` |
| Build the arrangement and bound the chance of a rejected sample | [Pair check](Halfspace/Geometry/Existence.lean) and [fanout](Halfspace/Geometry/Fanout.lean) · `Geometry.reject_lt_half`, `Geometry.exists_sample`, `Geometry.fanout` |
| Buy bounded draws and pay every fallback test | [Sampler](Halfspace/Sampling.lean), [cursor](Halfspace/Sampling/Cursor.lean) and [exhaustive search](Halfspace/Sampling/Search.lean) · `Sampling.chance_candidate_event`, `Sampling.trials_eq`, `Sampling.unpack_eq`, `Sampling.chance_draw_fallback`, `Sampling.expected_fallback_tests`, `Sampling.checked_sampling` |
| Prepare the partition, copy keys and install the chronological forest | [Page](Halfspace/Tree/Sample.lean), [interval](Halfspace/Tree/Install.lean) and [history](Halfspace/History.lean) · `Tree.liveRows_eq`, `Tree.live_sample_ids`, `History.bits_eq`, `construct_published` |
| Account for preparation, carried blocks, storage and long addresses | [Writer meter](Halfspace/Tree/Audit.lean), [maintenance](Halfspace/Maintenance.lean) and [layout](Halfspace/Layout.lean) · `Geometry.charged_writer`, `Tree.measured_build_spec`, `Tree.writer_certificate`, `Directory.address_lt`, `maintained` |
| Find a positive simplex in the closed sample cell and recurse only on mixed children | [Support](Halfspace/Geometry.lean), [routing](Halfspace/Geometry/Routing.lean) and [contraction](Halfspace/Tree/Contraction.lean) · `Geometry.charged_support`, `Geometry.Checked.accept`, `Geometry.Checked.reject`, `Geometry.Checked.mixed`, `contraction_lt_one` |
| Sum counts and signed original values at inclusive thresholds | [Forest](Halfspace/Tree/Forest.lean) and [range bill](Halfspace/Tree/RangeCost.lean) · `Plan.Checked.read_exact`, `Forest.exact`, `Forest.visits`, `Forest.range_certificate` |
| Search for a maximum, subtract successive cumulative replies and charge all cutoffs | [Search](Halfspace/Reader/Search.lean), [stream](Halfspace/Reader/Scan.lean) and [bill](Halfspace/Reader/Bill.lean) · `findPeak_exact`, `Scan.scan_agrees`, `issue_exact`, `issue_trace`, `forest_bill` |
| Compute the downward weights and bound the omitted tail | [Integer routine](Halfspace/Coefficient/Run.lean) and [weight bounds](Halfspace/Coefficient.lean) · `Coefficient.run_result`, `Coefficient.run_work`, `tail_edge`, `coefficient_bounds` |
| Round the computed mean and compare with original weighted RMS | [Rounding](Halfspace/Reader/Encoding.lean), [accuracy](Halfspace/Accuracy.lean) and [output](Halfspace/Reader/Guarantee.lean) · `total_retained`, `perturbed_mean_bound`, `rounded_unitValues_bound`, `emitSums_accuracy`, `issue_rounded`, `issue_output` |
| Charge full 128-byte lines for the same decision path | [Stored and transferred bits](Halfspace/Transfers.lean) · `Transfer.directory`, `Transfer.all_cuts`, `Transfer.head_le`, `Certified.transfers` |
| Cross-check transfers against visits and published storage | [Accounting bounds](Halfspace/TransferBounds.lean) · `Transfer.head_ge`, `Certified.transfer_floor`, `Transfer.single_cut_le_storage` |
| Join all heads, including their measured probes and costs | [Checked head](Halfspace/Reader/Checked.lean), [call](Halfspace/Call.lean) and [theorem](Halfspace/Theorem.lean) · `checked_head`, `call_bound`, `native_attention`, `lattice_attention`, `native_growth`, `uniform_lattice` |

## How the construction pays for the answer

**A six-row check.** For keys $(-1,-1,0,1,1,1)$, query 1 and threshold 0, the sampled endpoints certify exclusion of the two negative keys and inclusion of the three positive keys. The middle class needs a recursive visit. Equality includes the zero, giving four hits. Assign value $2^i$ to zero-based row $i$. The signed sum is $4+8+16+32=60$, which identifies every selected row in this fixture. The [replay](Halfspace/Replay.lean) checks that sum both in a single tree and after six chronological appends. The tree takes two visits and the forest takes five including directory slots. Both inspect three child entries. Changing one positive key to zero breaks the endpoint pair check, as the [geometry replay](Halfspace/Geometry/Replay.lean) verifies.

**Publication.** A constant-key block becomes one aggregate. Otherwise the writer tries the original endpoints, then the first eight positions or fewer. Each attempt must pass the full pair test. The general sampler uses $s=2^{27}$ draws with replacement. A round fails if a draw is missing or the completed tuple fails the pair check. Each round has acceptance probability at least $1/4$. After $4(s+1)\lceil\log_2 m\rceil$ failed rounds at a node of $m$ rows, the writer streams the $m^s$ possible tuples until the first witness. The probability of reaching that search is at most $m^{-(s+1)}$. Hence its **unconditional** expected number of tests is at most $1/m$, including the zero tests on other tapes. Each test still pays its geometric cost.

The product tape represents independent fair bits by address. The writer reserves even the unused capped positions at a reached sampler. It sorts the node's source IDs once for that sampler, resolves the node's tape address once, and gathers the proposed keys before testing them. [Cursor equivalence](Halfspace/Sampling/Cursor.lean) and [tuple decoding](Halfspace/Sampling/Search.lean) connect these operations to the simpler finite probability calculation. The address bound uses the live prefix. A small node can contain a large original row ID. The [writer meter](Halfspace/Tree/Measured.lean) follows the same branch decisions. The [expected bound](Halfspace/Tree/ExpectedBuild.lean) averages over tapes after fixing the input history.

**Query.** Lean puts the threshold coordinate first in the dual point. The odd coordinate $2T-1$ makes the inclusive integer predicate tie-free. The [support search](Halfspace/Geometry/Simplex.lean) tests candidate tuples inside the closed sample cell and uses the first positive solution. Every mixed child gets the original query and threshold, allowing its own common-coordinate shift. A constant leaf tests its stored key. The fanout bound and at most half of the rows continuing give a contraction at exponent $\alpha$. The reader uses the stored sample and leaf copies. It receives neither the original key array nor a precomputed maximum or simplex.

For each head, the reader pays exactly 530 native maximum probes or $8+b_K+b_{Q,h}$ lattice probes. It then issues at most $96p$ cumulative queries with $p=L+24$. The one-unit correction in $A-(j+1)2^{263}+1$ excludes equality at the next deficit edge. The loop stops querying when it has counted all rows. Empty bins cost a probe when reached. Only occupied bins need a coefficient. The receipt keeps cutoffs in issue order and prepends occupied bins, which the replay reverses for comparison.

**Conversion.** The [coefficient proof](Halfspace/Coefficient.lean) reuses the [integer exponential arithmetic](SharedMarks/ChargedExpTaylor.lean). It combines an upper square-root grid point, an odd Taylor polynomial and downward squaring. A row in the omitted tail can carry the only nonzero value. The proof compares to the original weighted second moment even when the approximate second moment is zero. The mean error costs at most $0.01159M$ and direct rounding costs at most $0.0028M$. Lean reuses the [finite FP32 word search](SharedMarks/ChargedFP32.lean) and proves the winning magnitude rank is at most `0x7f7f0000`, where the [Python routine](../../artifacts/kv-cache-reuse/rolling-pilots/length-scaled-regions/dyadic/terminal.py) caps its search. The [rounding theorem](Halfspace/Reader/Encoding.lean) identifies both the rational and real results, the nearest finite word and the even midpoint choice.

## What the cost model counts

- The [record tariff](Halfspace/Tree/Wire.lean) rounds packet sizes up to multiples of 1,024 bits. A fixed record reserves 512 signed slots of $2(w+4096)$ bits each. Geometry packets have [separate sizes and arithmetic charges](Halfspace/Geometry/Cost.lean). The [global offset proof](Halfspace/Layout.lean) covers every bit position through the end sentinel. Even a narrow block can share a directory with an arbitrarily wide one. The common width is an upper charge on immutable records. A new wide key does not force rewriting every older block.
- [Query charges](Halfspace/Reader/Bill.lean) include every repeated cutoff, visited page and inspected child before any benefit from staging. The [local allowance](Halfspace/Reader/Local.lean) covers the query words, header, control, trace copying, scratch, coefficients, conversion and output. `Certified.transfers` shows that 1,024 times `Transfer.lines` equals the full backing bit count and is bounded by `callWork`. The [transfer counter](Halfspace/Transfers.lean) includes a width header per head, even if the header can be shared. It prices the same decisions at stored widths. Arithmetic can cost more when query operands are wider. The proof allows counting every visit again, which upper-bounds distinct lines after staging. Running this separate counter at query time is unnecessary.
- [Writer charges](Halfspace/Tree/StructuralWork.lean) include the original input, rereads during carries, preparation, directory operations and publication. The formal space bound concerns the published index. The model treats source rows, queries, tape components and stored records as indexed data, with prices depending on operand and address widths. A row ID is a logical address. A flat variable-length file would need its own paid offsets or local staging. The structural bill uses the global prefix width for source rereads, while [local preparation](Halfspace/Tree/LocalWork.lean) uses the current interval and its end position. The development leaves physical serialization, peak working memory, compiler instruction counts and serving latency unverified. Dimension-dependent constants are extremely large.

### Cross-checking the transfer count

The [independent review](../../records/c897d6f7-5758-4b34-837c-68e7ec259327.md) checked the transfer counter against two quantities computed elsewhere. The [regression lemmas](Halfspace/TransferBounds.lean) preserve both checks.

- **Minimum for a call.** `Transfer.head_ge` uses the receipt’s actual trace. Each visit and child inspection costs at least one fixed record at the forest’s backing width. Each head also pays for its width header. `Certified.transfer_floor` sums this lower bound over the certified batch and compares it with 1,024 times the unstaged line count. Separately padded geometry packets can increase that count.
- **Maximum for one cutoff.** `Transfer.single_cut_le_storage` shows that one traversal plus its header fits within published storage. A traversal can skip a subtree whose records still occupy space. Repeated probes can revisit those records.

For example, the [midpoint replay](Halfspace/Replay.lean#L46-L54) visits two slots and one leaf per probe. Each uses 4,097 lines, and the width header uses 4,098. One probe plus the header fits in 16,389 lines. The full head pays the header once and buys the three records 531 times, for $4{,}098 + 531 \times 3 \times 4{,}097 = 6{,}530{,}619$ lines before staging.

## Reproduce the checks

The 159-entry [manifest](../HALFSPACE-SHA256SUMS) pins the original proof and replay inputs, including the manuscript, Python reference and Lake configuration. The later transfer checks import that proof and build separately. Use the pinned Lean 4.36.0 toolchain, its locked Mathlib revision and an assertion-enabled Python 3. From the repository root with Bash or Zsh, run

```sh
set -o pipefail
shasum -a 256 --check --quiet lean/HALFSPACE-SHA256SUMS
cd lean
lake --wfail build KVReads.VerifyHalfspace KVReads.AxiomAudit KVReads.Halfspace.Replay \
  KVReads.Halfspace.Geometry.Replay KVReads.Halfspace.Sampling.Replay
lake env lean -DwarningAsError=true KVReads/VerifyHalfspaceAxioms.lean
lake env lean -DwarningAsError=true --run KVReads/Halfspace/Geometry/Replay.lean
lake env lean -DwarningAsError=true --run KVReads/Halfspace/Sampling/Replay.lean
lake env lean -DwarningAsError=true --run KVReads/Halfspace/Replay.lean | python3 -B KVReads/Halfspace/reference.py
lake --wfail build KVReads.Halfspace.TransferBounds KVReads.AxiomAudit
lake env lean -DwarningAsError=true KVReads/VerifyHalfspaceTransfers.lean
```

The [strict audit](VerifyHalfspaceAxioms.lean) checks the loaded project declarations in `KVReads.Halfspace`, `KVReads.SharedMarks` and `KVReads.Moments`. The [transfer audit](VerifyHalfspaceTransfers.lean) reports the three new lemmas by name and audits every declaration in the added module. Both audits allow only `propext`, `Classical.choice` and `Quot.sound`. The three executables run separately. The [workflow](../../.github/workflows/lean.yml) runs the same checks.

| Executable | What should pass |
| --- | --- |
| [Geometry](Halfspace/Geometry/Replay.lean) | 36 attempted systems, five vertices, three in the cell, ten candidates tried, the extra-zero rejection and 120 signed threshold comparisons |
| [Sampling](Halfspace/Sampling/Replay.lean) | 12 of 36 ordered pairs pass. Ordinary success, a last-word success, full fallback, its bills and the singleton zero-bit case agree. This runs with two sample slots. The $2^{27}$ case is proved symbolically. |
| [End to end](Halfspace/Replay.lean) and [standard-library reference](Halfspace/reference.py) | Seven heads, 7,146 ordered cutoffs, 896 FP32 words and six subnormal ties. Direct row sums, rational coefficients and significand rounding check the output along with the writer, probe and arithmetic counters. |

The last executable also checks a second coordinate mask on 32 rows and a late 10,001-bit key with guarded spare capacity. It checks whole-line charges on a mixed tree, a two-root directory and a 531-probe head with repeated accesses. The wide seven-row case leaves the only nonzero value exactly at the omitted edge. A separate 2,048-row mean must emit `0x00000020`. The executable cases use deterministic tapes.

## Scope of the formalization

This proof covers the current reader in the [1.439% manuscript](../../drafts/certified-attention-from-integer-halfspace-sums-v2.pdf). The same bound implies the [earlier 3.6% estimate](../../drafts/certified-attention-from-integer-halfspace-sums.pdf) for that reader. The archive, dictionary shortcut, illustrative alternatives and comparison with additive guarantees have their own provenance. They supply no premises to the main theorems.

Two other claims use a different geometric construction. A Lean formalization of [Li’s supplied-grid result](../../records/70de6069-78be-4940-b330-5423a47c2ecb.md) would need a proof of coordinated marks, exact reported IDs, adaptive stops and enumeration cost. [Relative counts](../../artifacts/kv-cache-reuse/li-k-search/shallow-sampling/relative-issuer.md) would need relative-count bounds for rational inputs and a separate rounding argument. They remain written research results. The [native dyadic guarantee](../../artifacts/kv-cache-reuse/rolling-pilots/length-scaled-regions/dyadic/proof.md) is conditional and uses a different reader. The [evidence guide](../../artifacts/kv-cache-reuse/paid-comparisons/README.md#proof-status) distinguishes fixed-history replays, ordinary unopened mass and measured traffic. A signed aggregate need never enumerate hits or certify the mass outside opened pages.
