# Secondary analysis decisions during primary acquisition

25 December 2026 at 21:43 UTC. No ranking or update measurements from the new panels have been inspected. The first direct-gradient checks and preparation metadata are visible. Across the 2,176 final inputs there are 1,436 truncated prefixes and 143 prefixes in which at least two displayed choices coincide after cropping. Every HellaSwag prefix is truncated. Include these inputs per the frozen design.

## Explanatory contrasts

Report changes in the ranking and membership as whole blocks enter the trainable set, always keeping embeddings, final normalization and readout in the 64-subset factorial. Also compute the exact Shapley averages for the six blocks by averaging their effects on head agreement across all orders of addition. These are descriptions of changes in the training rule at a fixed checkpoint. They do not identify the origin of learned features. Compare new membership with both the head and the intact full selection. Flag any undefined direction in a factorial cell. In the backward-path check report changes in full-gradient agreement with the head, and changes of the new winners relative to intact winners at identical prompts.

## Length sensitivity, after primary outcomes

If feasible after primary work, repeat the two loss types at index zero for all four final corpora, retaining the original selected IDs and choice rotations, and raising the prefix cap from 48 to 128. Keep up to six teacher-forced answer tokens and the same two query definitions. No replacement on new collisions, no new priorities, no selection by accuracy. This specifically examines truncation as a confound. Record the changed truncation counts and changes to membership, ranking, direction and fixed gates, including changes away from the target. Reference acquisition only. Do not pool these observations into the primary test. A partial run only covers the completed paired comparisons.

## Clocks

Within each of the 16 timed requests fix the method order to a cyclic rotation of direct full, direct head, Kendall, recall and direction by the zero-based request index, then its reverse in a second pass, with the same draw on both. Use one warm-up on development data. Always replay decisions at row level and reject timings on any discrepancy including secondary tie differences. Expose both a one-shot request total and its setup boundary. Only a pre-existing shared loaded model, verified prompts and the presaved draw are outside the resident request timer. Measure random-priority construction separately and add the incurred cost per policy. No re-randomization is part of the measured decision.
