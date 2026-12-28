# One-bit product decoders

**Supports and reproduces the four-state claim.** This independent Codex review checked [the Lean project](../../shared/word/README.md) against the one-bit specialization of [the budget calculation](../../shared/theory/exact-faces.md). The checkout base was `40977a929f31b931c4372f2c9e1d462c6d3c5b1b`. The reviewed [source manifest](../../shared/word/SHA256SUMS) has SHA-256 `36e317e454e8e4e4df4aab9c801752b2a0b91beec2da2fc4a949ec7281b36610`. [Input hashes](inputs.sha256) identify the files including the uncommitted evidence.

## Findings

**Accuracy passes.** At $p=h=q=2$ the formula gives $N=4$, $a_0=4$, $b_0=2$, $c=4$ and $T=16$. The [formal model](../../shared/word/WordBudget/Challenge.lean) uses equiprobable draws, one bit per field and one shared weight in both products. Each private field has its own two-word book. The public books are fixed before the draw and have no magnitude cap. With one loss exactly zero, the proof reduces the available words and bounds the remaining sum of squares. Lean checks the possible assignments directly, which also covers ties and repeated words. The [witnesses](../../shared/word/WordBudget/Witness.lean) attain all four endpoints.

| Sender access | Minimum first loss at zero second budget | Least second budget attaining zero first loss |
|---|---:|---:|
| Separate | $4$ | $2$ |
| Joint | $10/3$ | $4/3$ |

**Correctness passes.** [`WordBudget.solution` and `WordBudget.no_minimum`](../../shared/word/WordBudget/Proof.lean) exclude negative budgets, give the sharp zero-budget value, and imply first infimum zero for every positive budget. Strictly between zero and the cutoff, each feasible first loss can be lowered under the same budget. The new second loss may increase. The cutoff itself is included in the attaining range.

The additional [Lean checks](Correspondence.lean) prove that the allowed rows coincide with the images of joint functions or three local functions on the source inputs. They derive both squared-error sums from the source products. `WordReview.expand` flattens any mixture while preserving the books, mass and both sums. Together with [`WordBudget.from_table`](../../shared/word/WordBudget/Probability.lean) this gives `WordReview.finite_iff`, an equivalence with normalized finite tables of legal assignments.

The reduction from random tapes remains a written step. For a joint kernel, independently sample a packet for each of the four possible inputs before the draw. Each observed input retains its packet distribution. For separate senders, fixing all sample-independent random tapes gives local maps, with only finitely many restrictions to these inputs. Allowing common coins covers private randomization. All required upper bounds use deterministic codes.

**Elegance passes.** The two face proofs share the Boolean pigeonhole and zero-sum lemmas. Separate modules handle mixtures, witnesses and the final assembly. Some square completions rely on `grind`, with the decisive nonnegative squares given explicitly.

## Independent checks

[Direct enumeration](check.py) generated all 256 separate and 4,096 joint deterministic tables. On either exact face pick rows with targets 4 and 8. They must share exactly one of the two relevant bits. Sharing both would equate unequal targets. Sharing neither would make every word in both relevant books nonzero, preventing the zero target. Scale the weight at 4 to one and compensate in both private books. A shared weight forces the other weight to zero. A shared private bit forces the other weight to two. For each private cell, projection onto its weights gives the exact minimum residual, with zero weights handled separately. [The results](check.txt) recover all four values above.

At $B=4/3$ the joint cutoff code predicts second products $(4/3,4/3,8/3,8)$ and gets every first product right. It uses different first-private bits at repeated input 2. Under separate access the code at $t=1/2$ gives $(1/4,1/8)$ and halving $t$ quarters both losses. The private word $4/t$ grows without bound. This explains why the limit fails to give a separate code at that budget.

The original [transcript](../../shared/word/verification.txt) replayed byte for byte, including eight kernel replays, 35 public axiom reports and 13 rational fixtures. A clean Lake build with warnings as errors reproduced the report and fixture lines. All public theorem names matched the queries. The [additional kernel replay](correspondence.txt) also passed. The reported dependencies are subsets of `propext`, `Classical.choice` and `Quot.sound`. I found no admitted proof, custom axiom or native evaluation shortcut.

## Limits and replay

Lean proves the result for the stated ordered fields. The executable instantiates `Rat`. Applying the field argument to real words uses the usual mathematical interpretation, with no separate Mathlib real instance checked here. The broader alphabet formulas, bounded words and arbitrary decoder postprocessing lie outside this audit. The example gives a restricted nonattainment result toward [the full settlement criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md). That criterion remains open.

Run from the project root with Python 3.11 and the pinned Lean 4.36.0 executables on the path. This run used Python 3.11.15 and Lean commit `611c117bfaf7b7ae1cfcf246ce6fba31e8f509e9` on arm64 macOS. The full transcript includes that platform string.

```sh
set -eo pipefail
export LEAN_NUM_THREADS=1
w=artifacts/tc-overnight/shared/word
r=artifacts/tc-overnight/reviews/word
shasum -a 256 -c "$r/inputs.sha256"
(cd "$r" && shasum -a 256 -c SHA256SUMS)
(cd "$w" && python3.11 -B verify.py | diff -u verification.txt -)
python3.11 -B "$r/check.py" | diff -u "$r/check.txt" -
t=$(mktemp -d)
cp -R "$w/WordBudget" "$w/lean-toolchain" "$w/lakefile.toml" \
  "$w/ReplayWordBudget.lean" "$r/Correspondence.lean" "$t/"
(
  cd "$t"
  lake --wfail build WordBudget
  lake env lean -j1 -M512 -DautoImplicit=false -DwarningAsError=true \
    --run ReplayWordBudget.lean > replay.txt
  export LEAN_PATH="$PWD/.lake/build/lib/lean:$PWD"
  {
    lean -j1 -M512 -DautoImplicit=false -DwarningAsError=true \
      -o Correspondence.olean Correspondence.lean
    leanchecker --verbose Correspondence
  } > audit.txt
)
awk 'NR > 9 && !/^Checked /' "$w/verification.txt" | diff -u - "$t/replay.txt"
diff -u "$r/correspondence.txt" "$t/audit.txt"
```
