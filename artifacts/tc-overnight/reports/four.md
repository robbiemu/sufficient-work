# Changing the validation query changes the answer

On the same 26 held-out subjects, all **26** head orders met the Kendall target against the mean of four validation gradients. Only **25** reached the centered update target. This is an explanatory control. The original [bank authorization](selection.md) concerned a single validation example.

[Prespecified controls](../plans/diagnostics.md) · [Acquisition and reuse](../plans/reuse.md) · [Results](four.json) · [Independent reconstruction](../reviews/four-data/review.md) · [Numerical objection and checks](../reviews/dyadic-object/review.md)

## One checkpoint, several outcomes

Keep the original 64 candidates, their order for ties and the first four development questions of each subject. The score is cosine against the **mean gradient**, with normalization after combining the queries. Averaging separately normalized cosines changed 12 head and 18 full top sets in a sensitivity check. For the label control sort candidates by the frequency of their label in the queries and then by index. The update uses full parameter gradients on each selection, subtracting the full candidate pool mean. In the table each count is out of 26.

| Proposal | ≥12 common top 16 | Kendall ≥0.50 | Centered cosine ≥0.80 | Same set | Same order |
|---|---:|---:|---:|---:|---:|
| One query, head | 25 | 26 | 26 | 9 | 0 |
| One query, label | 19 | 3 | 24 | 3 | 0 |
| Four queries, head | 25 | 26 | 25 | 6 | 1 |
| Four queries, label | 18 | 20 | 21 | 3 | 0 |

On [computer_security](../t/four/four-16.json) the four-query head retained only 10 winners. Its 326 pair disagreements gave Kendall 0.67659, yet centered cosine was 0.642831 and raw cosine 0.609254. The single request on this same bank gave 13 hits and centered cosine 0.94731. Four distinct query labels here leave a frequency tie among every candidate. Choosing the first 16 gives only four hits and centered cosine −0.44336. An assurance about one of these requests or metrics cannot simply be reused for the others.

## Where exact arithmetic starts

The [path](paths.md) and [simplex](simplex.md) calculations rank the stored coefficients. Divide each of four recorded dot products by the binary64 square root of its recorded squared candidate norm in binary64, then treat the results as exact dyadics. The common query norm is positive throughout the simplex in each mode. Every center order agreed with the separate four-query scoring implementation. These facts suffice for the ranking comparisons.

A separate objection matters for interpretation. On [moral_scenarios](../t/four/four-14.json) shortening prompts collapsed distinct questions. In the full data for candidate 2, a principal matrix scaled by $2^{40}$ has the form
$$
\begin{pmatrix} A&A&B\\A&A&B-1\\B&B-1&C\end{pmatrix},\qquad A>0 .
$$
Its determinant is $-A$. Two vectors at squared distance zero would give identical products with the third. The [audit](../reviews/dyadic-object/check.txt) found 35 failures among 3,328 raw augmented blocks and 34 per mode among normalized blocks, all on this subject. The 52 query matrices themselves and the separately checked aggregate updates pass their tests.

As a sensitivity exercise, adding $\delta ss^\top$ to each query matrix with $s=(1,1,-1,-1)$ and $\delta$ twice the unit in the last place of its largest diagonal restored all tested block conditions. It preserves the center and increases other squared norms by at most $\delta$. It leaves every comparison of the fixed keys intact. Changing **keys** by one adjacent step can change which ID owns a boundary tie. No correction was applied to the saved data. Even the sensitivity check supplies no joint exact-gradient or implementation error guarantee. Membership transfers use the same underlying candidate updates and pool.

## Cost of obtaining the evidence

The primary final-panel dependency is 4,942.692 seconds of completed and carried work and 31.605 seconds of setup groups. The supplementary comparison adds 4,919.435 seconds, including 1,257.050 seconds of carried pieces, plus 75.299 seconds of setup groups. It included 26 singleton controls and 26 batches of four, totaling 130 query examples. Query evaluation, Gram work and writes took 151.180 seconds, candidate checks in completing invocations 47.421 seconds, and reading, recovering and computing dots and means 1,501.116 and 3,174.055 seconds. The combined time already includes these components.

Retention required 59,460,481,365 temporary bytes. The two arithmetic passes read 115,158,810,624 logical candidate factor bytes. The [review](../reviews/four-data/review.md) identifies at least another 95,227,478,016 logical factor bytes in verification. Caches can change physical traffic. [Worker spans](resources.md) include stopped jobs separately. The temporary factors were removed with the isolated measurement directory. Downstream replays start from the saved summaries. No partial-selection runtime saving follows from this acquisition.
