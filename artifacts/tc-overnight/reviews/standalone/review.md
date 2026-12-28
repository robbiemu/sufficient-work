# Selection driver and timing review

24 December 2026 UTC. An independent OpenAI Codex agent in the GPT-6 family checked the execution logic. The exact model variant and client version were unavailable. [The 47 input digests](manifest.sha256) identify the plans, scripts and receipts used in this review.

**Verdict.** The revised deployment driver passed the two failure regressions below and the control-flow checks. The stored development panels, development round trip and first ten audit receipts agree with the timing model once the resumed trial is split across invocations. The mixture driver agreed with explicit dense computations on small inputs. Standalone timings and measured mixture results were pending. This review establishes neither held-out success rates nor runtime savings.

## One interruption, two charges

I reproduced the failure at line 96 of [the previous replay](../gradient/panel.py) on [audit 06](../../t/panels/audit-06.json). Scoring, direction, encoding and verdict add to 186.494438787 seconds. The recorded wall time is 99.413950057 seconds. The score passes were already complete when the successful process started this panel.

The [restart code](../../t/night_resume.py) stores both score passes in one snapshot. The snapshot key depends on the encoded rows, score order, source digests and restart code. Restore checks the key and file digests, then runs the direction calculation. A successful process creates a snapshot only when no marker exists. The recorded pair time includes both elapsed passes. The elapsed full pass already includes tape writing and the folded head check. The save timer covers additional serialization and hashing. Metadata and marker creation fall outside it.

[The portable replay](costs.py) uses the previous independent score, rank and direction routines and checks the pilot decisions, four endpoints, label control, input pins, batch grouping and nested timers. On successful uninterrupted trials it checks encoding, verdict, both score passes, save and restore when present, and direction against the current wall clock. On resumption it checks only encoding, verdict, restore and direction against that clock. It adds the stopped pair and save exactly once.

For audit 06 the stopped pair took 88.125215074 seconds and the save took 1.042929030. The new wall includes 1.040701596 seconds of restore and leaves 0.003718778 seconds after its nonoverlapping timers. The tracked total is **188.582094161 seconds** before setup. Charging both elapsed scores again would duplicate most of the stopped work.

| Receipts | Current walls (s) | Reused stopped work (s) | Setup (s) | Tracked sum incl. setup (s) |
| --- | ---: | ---: | ---: | ---: |
| Five development | 906.749526 | 0 | 7.960612 | 914.710138 |
| Separate development round trip | 188.797105 | 0 | 3.835914 | 192.633019 |
| Audit 00–09 | 1767.018795 | 89.168144 | 7.681990 | 1863.868929 |

[Exact output](costs.out) gives the totals before display rounding. Setup is counted once per distinct run metadata object within each group. Partial run ranges can share setup with later panels. Deduplicate globally when extending the calculation. Failed processes with no completed panel, any aborted direction work, previous encoding, process startup, cleanup, unrecorded guard time and other overhead require job logs. When combining with a whole stopped job, count the pair and save only once. The receipts alone give a lower bound on the experimental cost. I did not have the private staging files or raw model and prompt inputs.

## Standalone decisions

I checked [the schedule](../../plans/execution.md) against [the revised driver](../../t/night_deploy.py) and [the added tests](../../t/night_extra.py). All six methods use the same task and draws per rotation. The second turn reverses the first and the third shifts the first by three. Compare within subject and rotation. Replicates share data and draws. The first eight audit subjects fix eligibility regardless of completion.

The canonical reference is read after the timed fresh decision. Checking the digest of a prior receipt on restart does not supply scores to the policy. Inside the decision the rectangle and weighted gates score all heads before sampling 10 insiders and 22 outsiders. The rectangle uses cross inversions. The weighted gate uses 646, 905 and 764 for inside, outside and cross inversions respectively. The pair and uniform gates use only the disclosed pilot keys. The former scores distinct IDs once and counts every sampled pair with multiplicity. The latter uses the first 32 saved IDs. Both recover pilot head scores and the query readout from full factors, then complete the remaining head scores on acceptance. Every refusal completes only missing full candidates.

[The fixture](policies.py) keeps the real query and batching logic and replaces model evaluation with a synthetic vector oracle. It reconstructs gates independently from rank positions and checks the actual sequence of calls, padded group membership, folded values, complete rankings and physical candidate counts. Each query has one row. Candidate groups have four rows, repeating the last ID at a partial tail. For example, 16 copies of one pair need only two distinct IDs. The first call processes four rows. The remaining 62 rows need 64 physical slots in the chosen mode. On refusal that totals 68 full slots, plus the singleton query. Direct full scoring uses 64 plus its query.

[The initial version](../initial/t/night_deploy.py.txt) saved failed comparisons before raising and skipped them after a restart. It also left a finite-value check to an order routine that iterates dictionary keys. I injected a zero or infinite folded query norm, a NaN folded score and an infinite full score. I separately supplied failures of the method, gate, final order and each of the two restricted orders in saved validation records. The original call accepted all four injected errors and the restart loop ignored all five validation failures. Revision `9ee2b760` rejects all nine and permits a valid restart. [The output](policies.out) includes 24 rotation checks and 78 decisions on five development and eight constructed panels. The latter include 1 and 2 cross inversions, weighted statistics 26000 and 26003, uniform counts 48 and 49 and repeated pairs. The independent tests here check implementation of the fixed rules. Their sampling bounds require the assumptions of the corresponding proofs.

Use elapsed time per policy, including tokenization, score acquisition, actual gate work and any completion. The block field `audit` includes folded scores required for prior gates and stays inside the decision time. Query and check times are nested. The post-decision validation timer excludes reference I/O, digesting and some input checks. Keep overall experimental time separate from the time to return an order, including startup, sampling and any failed attempts. Validate method, evidence, full returned order and both restricted orders on the measured receipts. Exact equality of the original and regrouped floating scores is a separate diagnostic.

## Two endpoint batches

[The measurement code](../../t/night_mixture.py) encodes the original singleton and 64 candidates. It sorts candidates by original length before truncation, then ID, and uses the first and last four in that order. There are nine full evaluations per subject, in calls of sizes 1, 4 and 4. Query-to-batch entries average four dots. A batch-to-batch entry averages all 16 dots, including repeated indices on the diagonal blocks. By bilinearity this gives the Gram of the query and the two **means**. It requires fixed weights on the underlying losses. The tied full gradient includes the input contribution to the readout weight. The head uses only the readout factors.

[The dense replay](endpoints.py) uses integer factors, repeated token IDs, two linear blocks and small parameters. I built each tied gradient explicitly, averaged the vectors and compared to the production block contractions. All 24 matrices matched exactly in 12 synthetic calls to the subject driver. Signed-square cosine keys from explicitly mixed vectors gave the same 24 grid permutations, offsets and centered signs. The tests include all equal lengths and ties among original lengths above the cap. [The output](endpoints.out) also records refusals for zero query, dependent endpoints and an indefinite Gram in either map. A valid full map supplies the fallback order if only the head is invalid.

The stored binary64 Gram entries define exact dyadics for [the algebra](../../t/mixture.py). The factory checks symmetry, positive query norm, a positive definite endpoint block and a nonnegative full determinant. Exactness applies to this numerical model. Rounded gradients and contractions provide no error bound for ideal real derivatives. The uniform grid has mean weight one half. Both centered updates use the same full difference vector multiplied by the selected mean offset. A zero offset in either selection gives an undefined direction. Keep the continuum weak order, the tie-broken grid permutation and the direction check distinct.

Both methods pay for encoding, endpoint choice, full probes, full Gram and full validity checks. Direct full scoring also pays for the full order. A diagnostic policy adds the head Gram, head validity check and precheck, followed by the chosen order. The actual run always sorts full first, then head, and independently recomputes outcomes. These components support a reconstructed schedule. The driver combines release of full factors with head contraction time and returns no detailed decision timers on invalid inputs. Use inclusive wall time for invalid trials and mark any missing breakdown. Comparing separate deployments would require matching release costs and measuring each policy independently.

## Reproduction

I used CPython 3.11.15, PyTorch 2.12.1 and NumPy 2.3.5 locally, single-threaded. No checkpoint was loaded and no measurement host was contacted. The receipt replay uses only the standard library. Set `review` to this directory's absolute path and run from `artifacts/tc-overnight`. The restart unit test prints a variable checkpoint digest, so its transcript keeps its stable final line. The other unit-test transcripts matched the saved files byte for byte.

```sh
set -e -o pipefail
shasum -a 256 -c "$review/manifest.sha256"
python3.11 -B "$review/costs.py" . | diff -u "$review/costs.out" -
export PYTHONPATH="$PWD/t:$PWD/checks${PYTHONPATH:+:$PYTHONPATH}"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3.11 -B "$review/policies.py" . | diff -u "$review/policies.out" -
python3.11 -B "$review/endpoints.py" . | diff -u "$review/endpoints.out" -
python3.11 -B t/test_deploy.py | diff -u "$review/deploy.out" -
python3.11 -B t/test_resume.py | tail -n 1 | diff -u "$review/resume.out" -
python3.11 -B t/test_gram.py | diff -u "$review/gram.out" -
python3.11 -B t/test_mixture.py | diff -u "$review/mixture.out" -
(cd "$review" && shasum -a 256 -c SHA256SUMS)
```
