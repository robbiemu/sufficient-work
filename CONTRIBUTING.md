# Contribute to Sufficient Work

Pick a question on the [research map](investigation/README.md). New questions name a parent and what would settle them. Results can be bounds, proofs, counterexamples, computations, or evidence that an approach reaches a dead end. State the assumptions and scope of the work.

## Contribute from a browser

1. Open a question and choose **Contribute to this question**, or reply in an [existing issue](https://github.com/robbiemu/sufficient-work/issues).
2. Give the question ID, the people and tools involved, and the material someone else needs to check the contribution. For a review or correction, link the exact record or revision.
3. A maintainer can turn the issue into a versioned record, link the public issue in `source`, and name the recorder in `submitted_by` if different from the contributors.

## Contribute with a pull request

Fork the repository and work on a branch. From the checkout root, use Ruby and its standard library to create a record. For example, to start a result on R, run:

```sh
ruby scripts/new_record.rb result R
```

Edit the printed file under `records/`. Keep the UUID in its filename and header. Fill in the title, credit, disclosure, and Markdown body. For a new question, run `ruby scripts/new_record.rb question R` and supply a settlement criterion. The question record's UUID becomes its node ID. Replace `R` with another node ID to work under that question.

The attempt and result templates provide Markdown prompts you can adapt to the work.

Regenerate and check the pages, then commit the record and generated changes and open a pull request against `main`.

```sh
ruby scripts/build_map.rb
ruby scripts/build_map.rb --check
```

## Research records

| Kind | What to record |
| --- | --- |
| `question` | Set `parent` to a node ID and `criterion` to a specific condition that would settle the question. |
| `attempt` | Set `question` and `phase` (`started`, `paused`, or `finished`). To follow up an attempt, put its record ID in `target`. |
| `result` | Set `question` and `outcome` (`proof`, `counterexample`, `computation`, `partial`, or `dead_end`). Give the reasoning, evidence, and limits. |
| `review` | Set `question`, `target` to the exact result record ID, and `verdict` (`supports`, `reproduced`, or `challenged`). Set `criterion_revision` to `R` or the question record ID whose criterion you checked. Describe the checks and what they established in `verification`. |
| `decision` | Set `question`, `action` (`resolve` or `reopen`), and `basis` to the IDs of the records that justify the decision. A resolution cites both the result and an independent supporting or reproducing review. |

Give each contributor a consistent public name or handle in `by` and name their roles, such as who proposed the question, developed the argument, or checked the evidence. Pseudonyms are welcome. Cite relevant prior work and link a public issue or source file in `source` where applicable. For a computation, include the inputs, command, relevant seed, and expected result. An optional `artifacts` list can identify repository files by `path` and `sha256`.

For a Lean result, link the exact theorem and record how it was checked. [Lean formalization guide](docs/lean-formalization.md)

Set `ai_use` to `used`, `none`, `unknown`, or `undisclosed`. For each model, add a `tools` entry with `kind: model`, the `provider`, displayed `name`, `client`, `version` (`null` if unknown), `roles`, the specific `contribution`, and what was checked in `check`. If a check is pending, say so. For other software, use `kind: software`, `name`, `version`, and `contribution`. In joint work, say which contributor used which tool in the disclosure or body.

For a correction, create a new UUID with the same kind and scope, add `supersedes` with the previous record ID, and explain what changed. Leave the earlier file in place so existing citations and reviews still identify the exact record. When correcting a question, use its original node ID for future contributions and the revised record's ID in a review's `criterion_revision`.

## Map and editorial review

Short labels such as `K4a` appear next to question titles in the map, diagram, and question pages. To assign one, add the original question UUID and an unused label to `short_labels` in the catalog. Start the label with a capital letter and use only letters and digits. Keep the label assigned when the title or display order changes. Use the page's Question ID for record headers and `new_record.rb`.

Earlier papers, records and archived checks use three former labels. Each still refers to the same question, with the same UUID, parent and settlement criterion.

| Earlier label | Current question |
| --- | --- |
| H1 | [HS · Hadamard sign selection](investigation/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) |
| H1b | [RT · Rectangular trades](investigation/d059178c-2f64-42ed-b2c8-b2a1e282de47.md) |
| T1c2 | [LT · Full-gradient probe limits](investigation/7328b7a0-341f-4db8-b2e8-e821f0497d46.md) |

The [catalog](catalog/investigation.json) seeds R. Question records extend the tree. Each entry in the optional `featured` list names a `question` ID and sets its `label` to `Primary candidate` or `Exploratory`. Entries appear in list order ahead of other siblings. To propose a cross-link, add an entry under `links` with `origin` and `target` question IDs, a `relation`, a `reason` explaining the relevance, and `source` pointing to the supporting evidence. The generated pages show the explanation at both endpoints.

A featured main question can include `branch_context` with its original `framing`, a literature `label` and `summary`, and primary `sources` with a `citation` and `source` for each. Describe how the cited question connects to the branch's framing. Give a subquestion its own title and settlement criterion. Its page links back to the main branch for the original framing and sources.

The optional `reading` mapping adds papers and guides to question pages. Map a question ID to a list of links with a `citation` label and a `source` path or public HTTPS URL.

A maintainer adopts an editorial decision by recording its ID under the question in `decisions` in the catalog. Before resolving a question, the maintainer checks that the result meets the stated criterion and that someone outside the result's author group has reviewed the same result against that criterion. If cited records or the question criterion are corrected, the map flags the resolution for fresh review.

Share material you have permission to publish. Original writing uses CC BY 4.0 and original code uses MIT. Identify third-party material and its terms. [Licensing and attribution](LICENSE.md)
