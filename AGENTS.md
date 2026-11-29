We generally run **up to three subagents at a time**, with a fresh agent for each investigation node.

- **GPT‑6.2 Sol at `max`** for well-scoped work such as literature checks, exact examples, and computational replays.
- **GPT‑6.2 Astra at `high` to `max`** for open-ended mathematical exploration, proof development, and difficult proof audits. We explicitly used Astra at `max` for the reviews of PRs #16 and #17.

The main thread chooses which directions to pursue, compares the findings, and assembles the write-ups.
