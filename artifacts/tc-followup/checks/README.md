# Reproduce the PR 22 follow-up

The [handoff](../README.md) and [proposed PR opening and T correction](../reports/pr-text.md) form a local follow-up to draft commit `8e0069e1566e73d77940a5c363b619a09b0ceaa7`. The [initial review plan](../plans/scope.md) describes the original eight hours. The subsequent extension through 07:00 Eastern on December 26 permitted further mathematical work, local analysis and checking. The [separate worker limits](../plans/worker.md) remained in force. [Worker accounting and interrupted attempts](../worker/README.md)

## Which copy do you have?

* **Reading copy.** If the unpacked root contains `REVIEW.sha256` and `START.md`, use the [portable instructions](start.md). The reading copy includes the narrative, exact controls and optimized W4A8 tables. It omits the large numerical corpus. Use a separate directory for this copy.
* **Full overlay.** The large ZIP adds only `artifacts/tc-followup/`. Start in a disposable copy of the draft commit without an existing follow-up directory. Unpack the overlay there. If you are already in the original research worktree, everything is in place. Keep the archives and generated files outside the evidence directory.

From the repository root, use Python 3.11 with assertions enabled. Run one selected command or the overall replay. No service, remote access, checkpoint, GPU or fresh input capture is required.

~~~sh
x=artifacts/tc-followup
python3.11 -B "$x/checks/verify.py" --index-only
python3.11 -B "$x/checks/verify.py" --section T
python3.11 -B "$x/checks/verify.py" --section C
python3.11 -B "$x/checks/verify.py" --section OP4
python3.11 -B "$x/checks/verify.py"
~~~

Each invocation checks the exact follow-up inventory against [SHA256SUMS](../SHA256SUMS), nested digest lists, relative Markdown file targets and both earlier snapshots. Their [pinned lists](base.sha256) contain 346 entries in the first sprint and 3,773 on the overnight draft. The earlier CLI intake list refers to a different checkout and is preserved as evidence. Some archived manifests still use the original logical filename for an earlier revision. [The checker](verify.py) names the four saved files explicitly. Fragment anchors and external links are outside this check.

With no section, the runner checks the worker ledger, 1,601 numerical receipts, original decision-sprint summaries, the following selected comparisons and their independent controls. Expect `Verification passed.` at the end. This is a reproducible selection of replays. Every source and result is pinned even where a full experiment is too expensive or needs additional materials. A digest verifies consistency against a receipt, without independently proving its origin.

| Review target | Evidence to inspect | Main boundary |
|---|---|---|
| T and LESSER | [Sharp caps](../reviews/known-lower/review.md), [implementation](../reviews/rank-policy/review.md), [measured decisions](../reports/measurements.md), [first-query costs](../reviews/selection-cost/review.md) | A refusal can use all rows. Perfect-order and perfect-set obligations differ. |
| C and C4 | [Information](../reviews/value-bit-recheck/review.md), [choice-only bound](../reviews/gap-count/review.md), [cell access](../reviews/cell-price/review.md), [scalar extension audit](../../tc-overnight/c4/independent/review.md), [vector boundary](../reviews/vector/review.md) | Distinguish retained state, paid replies, actual kernels and cost of applying the transform. |
| GaugeFloors | [Geometry](../reviews/weighted-global/review.md), [independence](../reviews/dependence-article/review.md), [library](../reviews/fixed-menu/review.md), [one address bit](../reviews/address-bit/review.md) | Fixed factors, free real axes and a known pair of requests matter. A table retuned for each ceiling defines a different contract. |
| Review and map | [Response to PR comments](../reports/review-response.md), [front-page audit](../reviews/front-page/review.md), [opening and correction audit](../reviews/pr-opening/review.md), [settlement requirements](../reports/closure.md) | Internal AI checks do not supply the outside-author review or maintainer decision. |

### Extended checks

The NumPy option also runs the full-coset lattice control and the earlier sprint's stored extensions. The recorded environment was CPython 3.11.15 with NumPy 2.3.5. The optional Ruby check validates the unchanged research map. The Lean command needs the pinned Lean 4.36.0, Lake, `leanchecker`, Python 3.11 and `shasum`. Have the distribution available locally before starting.

~~~sh
python3.11 -B artifacts/tc-followup/checks/verify.py --numpy
ruby scripts/build_map.rb --check
bash artifacts/tc-followup/checks/lean.sh
~~~

[The Lean helper](lean.sh) builds the original decision library in fresh scratch space using the distribution alone. It compares the declaration and axiom audit to the saved report, omitting build clocks. It then runs the six isolated proof packages on the draft and the new [strict cosine gate](../cutoff/README.md). On a host with writable `/private/tmp` the independent audit additionally reconstructs the packed data and tests four malformed inputs. Otherwise the helper runs the gate's own build and comparison. See the [formal scope](../reviews/angle-lean/review.md). Lean checks the named statements and executable replays. The general probe lower bounds, dependence theorems, library optimality and complete arbitrary-codebook result are written proofs.

### One small query or one local package

For one saved ceiling in aggregate squared-error units, read the [hard contract](../frontier/README.md) and the [restricted table contract](../fixed-menu/README.md). A mass on an address chooses one complete configuration. In the mean version the second budget applies in expectation.

~~~sh
python3.11 -B artifacts/tc-followup/frontier/lookup.py 102700
python3.11 -B artifacts/tc-followup/fixed-menu/query.py separate 1 mean 102700
~~~

To reproduce the ZIPs locally from a verified full overlay, choose new filenames outside the evidence directory. For example, from the repository root run

~~~sh
out=$(mktemp -d)
python3.11 -B artifacts/tc-followup/checks/packet.py "$out/reading.zip"
python3.11 -B artifacts/tc-followup/checks/packet.py --full "$out/full.zip"
~~~

[The packer](packet.py) refuses existing ZIPs, checks the original inventory, writes fixed-time entries and reads them all back to verify each digest. ZIP compression can differ across platforms. The file digests are the authoritative comparison. No external upload is performed.
