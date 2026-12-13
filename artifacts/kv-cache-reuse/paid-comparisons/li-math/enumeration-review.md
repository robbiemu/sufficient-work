# Independent K5 criterion review, 12 December 2026

**Supports** result `70de6069-78be-4940-b330-5423a47c2ecb` against criterion `fea06cb0-a5cd-4404-8e79-3e1db1107b41` on node `def232a0-6d5d-41b4-a0d8-bb09ecb33890`. I checked the corrected final text against base `acf6d88ad0b03c28367b5d9efd1720ab37185064` in a fresh review. The earlier review concerns different record IDs. I found no remaining material defect in the exact-enumeration answer.

## Scope and attempted refutations

The inputs, explicitly addressed window and per-head grid precede fresh independent row uniforms. A mark persists across heads and levels. Raising a cap from $s$ to $t$ selects each survivor with probability $(t-s)/(1-s)$ and leaves independent residual uniforms. Previously proposed rows retain the same comparisons. This realizes the full joint tape at every adaptive request, so [Li, Appendix A.9](https://arxiv.org/html/2610.24991v1#A1.SS9) has zero missed sampled weight. Partial lists still require a bound on omitted hits and caller recall. Expected loss alone cannot justify high-probability recall.

I checked [Matoušek, Theorem 3.1, pp. 8–9](https://kam.mff.cuni.cz/~matousek/hlf.ps) against the author file. Relative openness, degeneracy and the inclusive shallow count on an open side permit the dimension-129 ID lift. I checked the transfer and capacity inequalities, contraction, true maximum witness, span sweep, geometric gaps including empty suffixes, precision tails and fixed-history binary carries. Pool cap mass is at most $1+16r(\mu+|R|)$. The maximum excess over preassigned tests controls proposals at a selected stop without assuming the conditional cost of an atypical test equals its unconditional mean. Repeated outputs cost at most $HG$ reports per distinct reached ID. The stated polynomial saving in $|R|+\mathbb E Z$ suffices under the width, logarithm and grid hypotheses.

For $k_i=e_1/i$, $n=65{,}536$, no window and $q=1824e_1$, I obtained a strict upper bound of $1+65535/2^{30}$ expected IDs on the entire default grid. Negating the query forces over 96.025% expected reporting with 2.5% expected missed weight. At zero query and threshold one, each omitted hit costs one. An expected allowance $\eta(n-|R|)$ forces $(1-\eta)(n-|R|)$ expected IDs. With $|R|=n-1$ only one ID remains, yet the explicit window costs linear work. Symbolic sets have another interface.

I checked all 393,217 possible hit counts in the cross-row counterexample and the positive-denominator extension with window sizes 1–191. Common-mark failure is $1/2$. Perfect retrieval can still yield stopped denominator bias $w(1-w)$ in the two-row example. The result covers retrieval. Grid search, controller evaluation, dense fallback, prescribed seeds, parent K’s output guarantee, K3’s ordinary mass and practical performance require separate evidence.

## Verification

These SHA-256 digests identify the two records, the main proofs and the author’s copy of the cited paper. I also checked all five result references and the seven-file historical manifest.

```text
d9ee276f6117be5123eea30158711d030212fb7d5b58f6e7d8eabf42f29b2286  fea06cb0
9e32b5a443d43f5449c94e9001c4cf863cce71d1cab3ff488068f6cc5e29a796  70de6069
e9e7cddb8180c4bb0e678fc48fe1a016cb51e51ab25a7c2fc957da5dc9a805de  shallow-sampling/proof.md
a81c421163936eda7440bb2d09171a8c6b9ab157d8648222945d7f4a19e8844e  shallow-sampling/geometry.md
4bf9941267dc642062f33757243d46150ad4e1d4c2ae19349b934afef5d8fd50  hlf.ps
```

CPython 3.12.10 and NumPy 2.5.5 verified 74 historical references and matched 13 JSON receipts byte for byte. The stopped-law check includes 1,544 continuous transcripts and 65,536 finite tapes. I also compared the two witness functions in `review/round-integration/check.py` with their JSON entries. I did not run the general geometric compiler, native serving, GPU or Lean.

```bash
shasum -a 256 records/fea06cb0-*.md records/70de6069-*.md
shasum -a 256 -c artifacts/kv-cache-reuse/paid-comparisons/li-math/revision.sha256
shasum -a 256 -c artifacts/kv-cache-reuse/li-k-search/{shallow-sampling,rational-inputs}/SHA256SUMS
bash -euo pipefail -c '
p=python3
d=artifacts/kv-cache-reuse/li-k-search
"$p" -B artifacts/kv-cache-reuse/paid-comparisons/li-math/independent.py
check_receipt () {
    "$p" -B "$d/$1.py" | diff -u "$d/$2.json" -
    printf "OK %s\n" "$1"
}
for part in rational-inputs shallow-sampling review/shallow-lemma review/shallow-issuer review/rational-values review/compact-format review/adaptive-history review/rational-finite; do check_receipt "$part/check" "$part/receipt"; done
for part in review/shallow-core/stopped review/shallow-core/physical review/root-integration/orientation; do check_receipt "$part" "$part"; done
check_receipt rational-inputs/check_finite rational-inputs/finite-receipt
check_receipt shallow-sampling/check_issuer shallow-sampling/issuer-receipt
'
```
