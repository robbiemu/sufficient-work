# Local checkpoint

Resumed from the 12:15 ET CLI launch. The original worktree and Spark files remain separate. Intake matched 17 SHA-256 entries in the event log. The unfinished directional replay was captured before completion. [Original intake digests](intake.sha256) identify the recovered versions, including files since revised. [Verification](lean-intake.log) covered 93 declarations at intake. The passing-only condition and cap example now bring that count to 97.

The independent C integer audit matched all six measured banks. See [verification guide](../../drafts/tc-rounding-audit.md), [holdout freeze](freeze.md) and [capture pins](c-capture.json). The FP64 comparison uses heuristic guards even on runs with matching digests. Direct K=115 reaches its cap on all 16 weight rows and all six panels but costs more time than blocked sample rounding. A separate exploratory packed summary will use one signed int32 coefficient per ordered predecessor, one uint64 error per step and a 16-byte header. At the FD16 cap, K=230 fits. Use fixed scale 2^27 and test on development panels first. Any additional layer 4/20 work is a reuse of previously inspected layers.

The independent shifted-head comparator accepted 169/2 in the new run and in the [saved CLI interval](cli-witness.json). The guarded BF16 candidate route rejected 59/2 after repair. The public runs use Q4 cutoffs from the historical Spark data. For exploratory T sign timing after the primary precision comparison, compare the cold and cached tests at caps 8,64,512, paying the resident partition build separately and again in cold totals. Use the same FP32 guarded fallback, wide repair and validation charge.

## Continuation, 21:29 UTC

The earlier counts above are historical. The [clean build and audit](lean-audit.log) now cover 1,626 declarations across 58 source modules. The [bounded construction](../../drafts/tc-bounded-head.md) found strict opposite completions for all 8,384 disputed flags. Spark deferred the first bounded run at 21:09:56 UTC with 18,916,032 KiB available and GPU utilization 83%. Neither panel ran until the headroom check passed. The two later adaptive shift calculations passed their gates as well. At 21:29:25 UTC the separate dimension check deferred before running any workload with 19,114,384 KiB available and GPU utilization 91%. No experiment moved onto the coordinator.

## Final runs and checks

At 21:35:53 UTC the dimension calculation could resume. The available memory checks for code and prose were 29,929,676 and 29,895,984 KiB. GPU utilization was 0% and one-minute loads were 1.34 and 1.32 respectively. The [corrected driver](../../scripts/audit_tc_t2_distances.py) (`527967857e08`) rejects nonintegral radii. The [code](t-distances-code.json) and [prose](t-distances-prose.json) receipts give positive-cutoff lower bounds of 82 and 323 extra products and zero-cutoff lower bounds of 482 and 537 under the [adaptive probe assumptions](../../drafts/tc-adaptive-products.md). A [separate check](t-distance-review.md) reproduced all 23 subset certificates from the stored scalars. The 94 files in the continuation's Spark scratch matched the local copies before cleanup. No production inference change or additional headroom was needed. The initial CLI directory and original input tree were left in place.

The [handoff](README.md) links the six result records. A final review of their 99 artifact references and the underlying samples confirmed the reported crossover on all four panels. The [projection table](../../drafts/tc-projected-keys.md) now rounds the first full-cache call to 17.345 ms. A second check upheld the [ordinary-label restriction](../../records/44d59b50-1bef-4736-b2f1-ac2135e88c8a.md). With the special label $t$ the two public logits alone force a score greater than $49/64$ at unit feature pairing. No free-column measurements are needed in that example.

The [replay guide](replay.md) creates its build directory even if the historical reconstruction is skipped. Its [offline regression](replay-guard.py) simulates the valid boundary, both late launches and 16 deferrals including missing load data and an unavailable GPU reading. It exercises only the documented wrapper. No replay of a large input is part of the handoff checks.

## Local verification at handoff

The four local blocks in [the replay guide](replay.md) passed in the worktree and again in a directory without a build cache. For that second check the base supplied `scripts/`, the tracked `artifacts/tc_*` files, `lean/lean-toolchain`, `lean/lake-manifest.json` and `lean/ManuscriptAudit.lean`. The [manifest](SHA256SUMS) supplied the new and modified files. The local Python package directories and Lean toolchain were already available. Both runs reproduced the [offline results](offline-checks.log), the [audit from the declaration count onward](lean-audit.log), [restarts](lean-restarts.log) and [arithmetic checks](lean-arithmetic.log). The remaining local controls differed between the two runs only in a compiled library digest. No wide inputs or model files are needed for these local checks.

The independent handoff review matched 99 references in the six records and 70 references across the two main reviews. It checked the nine directed witnesses against the three measured runs and recomputed reported times from the stored samples. The review covered the recorded evidence. It did not regenerate the model outputs or validate a compiled kernel by formal proof.

Map generation, seven graph tests, manuscript coverage and the whitespace check passed. The coverage check lists two older growing-KV manuscripts without adjacent PDFs, as on the base. It uses `git ls-files`, so the following local check makes the new files visible in a temporary index. The worktree index and object store are left alone.

~~~bash
set -euo pipefail
ruby scripts/build_map.rb --check
python3.11 -B scripts/test_research_coverings.py
python3.11 -B scripts/render_research_coverings.py --check
(
    scratch=$(mktemp -d)
    objects=$(git rev-parse --path-format=absolute --git-path objects)
    mkdir "$scratch/objects"
    export GIT_INDEX_FILE="$scratch/index"
    export GIT_OBJECT_DIRECTORY="$scratch/objects" GIT_ALTERNATE_OBJECT_DIRECTORIES="$objects"
    git read-tree HEAD
    git add --intent-to-add -- artifacts/tc-decision-sprint drafts lean records scripts
    python3.11 -B scripts/check_manuscript_coverage.py
    git diff --check
)
~~~

All sprint workers have finished. The CLI copies still match all 18 intake digests. No commit, push, merge or editorial decision was made.
