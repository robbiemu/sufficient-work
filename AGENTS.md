We generally run **up to three subagents at a time**, with a fresh agent for each investigation node.

- **GPT‑6.2 Sol at `max`** for well-scoped work such as literature checks, exact examples, and computational replays.
- **GPT‑6.2 Astra at `high` to `max`** for open-ended mathematical exploration, proof development, and difficult proof audits. We explicitly used Astra at `max` for the reviews of PRs #16 and #17.

The main thread chooses which directions to pursue, compares the findings, and assembles the write-ups.

For Lean work, use the [Lean formalization guide](docs/lean-formalization.md).

## Verify results before relying on them

Before using a result as a premise in another investigation or as a main claim in a manuscript, have an independent reviewer check the claim under its stated assumptions and establish how far it addresses the question's settlement criterion. Start the review in a fresh context with the exact statement, evidence revision, and any inputs and commands needed to reproduce the check.

Ask the reviewer to look for missing hypotheses, counterexamples, or failing replays. For measured claims, check that the timed implementation and replay agree on decisions relevant to the claim and that the baselines use comparable inputs and accounting. Have a separate reviewer verify objections that could change the conclusion. Preserve reproducible failures as small examples or regressions, then recheck the corrected revision. Record what the review established. [Research records](CONTRIBUTING.md#research-records)

## Synthesize a research round

Before closing a substantial research round, work through one small example that explains why the main result holds and identify a failure, boundary case, or assumption that shows where it applies. Look across related nodes for findings that can be reused or combined, and test a promising combination when it fits the round's scope. Link the evidence and state the follow-up question the synthesis suggests.
