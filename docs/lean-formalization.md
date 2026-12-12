# Writing Lean formalizations

## Prepare the workspace

Pin Lean and Mathlib before formalizing. While the written proof is still being revised, look for library definitions and lemmas you can reuse. Build small examples to check the ingredients you expect to need, especially casts, reindexing, and order conditions. Record any missing library result before planning the full development. [Example library checks](https://github.com/robbiemu/bayesian-simple-security-games/blob/fd0e76a3090ffaf4b3f85cd166fb57b69285d3be/lean/README.md#what-the-examples-check)

## Make the main proof follow the paper

Once the written argument has settled enough to split the work, state the main theorem and check its quantifiers, types, hypotheses, and conclusion against the paper. Keep the main Lean file readable by assembling named lemmas in the order of the written argument. For a constructive proof, make it clear where the witness is built and where its properties are proved. [Example proof in paper order](https://github.com/robbiemu/bayesian-simple-security-games/blob/fd0e76a3090ffaf4b3f85cd166fb57b69285d3be/lean/Kintali/README.md#proof-in-paper-order)

## Use a cascading module structure

Put the definitions, constructions, and proofs that support each main step in separate modules. Give each substantial supporting module its own readable argument and move its prerequisites down another layer as needed. Let the argument determine the number of files.

Define shared types, predicates, and invariants once and import the module that defines them. Put recurring proof steps in named lemmas so other modules can reuse the same argument.

Once the statements and dependencies are clear, independent pieces can go to separate agents. For difficult pieces, use Astra at the lead's reasoning level. Use the project's lighter model settings for routine library checks and small examples. Integrate the pieces through the main theorem and review that theorem against the paper. [Project agent guidance](../AGENTS.md)

If Lean uses a different representation, prove the correspondence in the directions the claim needs and reuse those lemmas across the development. A short table of manuscript claims and Lean declaration names makes the result easier to review. [Example correspondence table](https://github.com/robbiemu/bayesian-simple-security-games/blob/fd0e76a3090ffaf4b3f85cd166fb57b69285d3be/lean/H4-correspondence.md)

## Connect the theorem to the computation

For a verified algorithm, prove that the executable satisfies the stated specification. Make the encoding, cost model, and counted operations explicit for a complexity claim. Show how the bound applies to the run, including relevant operand widths and input or output processing. [Example executable cost argument](https://github.com/robbiemu/bayesian-simple-security-games/blob/fd0e76a3090ffaf4b3f85cd166fb57b69285d3be/lean/H4-correspondence.md#executed-bit-cost)

Replay small exact fixtures against an independently computed answer when one is available. Include meaningful boundary cases, especially equality at a threshold or a degenerate input. Record which executable ran, which inputs it received, and what the check compared. [Example replay and verification record](https://github.com/robbiemu/bayesian-simple-security-games/blob/fd0e76a3090ffaf4b3f85cd166fb57b69285d3be/papers/kintali-lean/verification.txt)

## Local review

Review the manuscript’s main theorem and its Lean proof. Give a verdict for each pillar.

1. **Accuracy.** The Lean proof follows the manuscript’s actual construction and argument.
2. **Correctness.** The formal statement captures the intended claim and assumptions, and Lean checks the whole proof without `sorry` or skipped verification.
3. **Elegance.** The proof is simple and readable, uses natural constructions, reuses Mathlib, and avoids repeating arguments.

## Make verification reproducible

- Build the relevant Lake targets from clean project sources using the pinned toolchain and dependencies. Treat warnings as errors, for example with `lake --wfail build`.
- Run `#print axioms` on the fully qualified declarations cited in the result. Record any custom axioms or reliance on native evaluation. A `sorryAx` dependency marks the claim as incomplete. [Lean's proof validation guide](https://lean-lang.org/doc/reference/latest/ValidatingProofs/)
- In the result record, give the source revision, theorem names, build and replay commands, and verification outcome. State the scope of the checked theorem, the cases tested by replay, and any claims still backed by the written argument. [Sufficient Work contributor guide](../CONTRIBUTING.md#research-records)

Adapted from the Lean workflow in *Bayesian simple security games* by Robert Thomas Collins and contributors. [Source and license](https://github.com/robbiemu/bayesian-simple-security-games/blob/fd0e76a3090ffaf4b3f85cd166fb57b69285d3be/LICENSE.md)
