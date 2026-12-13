# Publication handoff

The repaired PR18 branch and the expanded research branch are committed locally. The connected GitHub tool returned HTTP 403, `Resource not accessible by integration`, for a Git-data blob write and for the requested PR conversation comment. It did so again after the user explicitly requested that tool. The account's repository metadata reports push permission, but the connection's actual writes failed. No push, comment, merge or editorial resolution succeeded.

The last observed remote PR18 head is `270138c483359d419b4f6c293ce26c0d62b91a5b`, on `codex/k-paid-bf16-queries`. The repair branch contains two reviewed commits:

| Commit | Purpose |
| --- | --- |
| `e0c0c0d72ff12721ba72744eae3bac4cd69611b0` | Growing key/query precision, dictionary and distinct-key controls, corrected fixture metadata, and independently packed split comparison |
| `b3a6ba60f6f811e4a20c93291d3d989868f46d88` | Direct prior-work attribution and the independently checked additive-to-native-RMS conversion |

The expanded research branch, `codex/li-k-expanded-search`, builds on that repair. It contains separate result/review records, preserved failures, native operands, proofs and reproduction guides. It is intended for a separate draft research PR stacked on the repaired branch, so that PR18's requested corrections remain reviewable on their own.

## Files in the delivery packet

- `sufficient-work-li-k.bundle`: both local branch tips and all objects added since the original remote PR18 head. This is an incremental bundle; a clone containing that prerequisite is required.
- `pr18-review-repairs.patch`: the two repair commits as a binary-capable Git format patch.
- `pr18-review-response-comment.md`: the prepared, unposted response to the review.
- `pr18-review-repairs-description.md`: the revised PR18 description, with immutable links to the repaired commit; apply it after the repair push succeeds.
- `li-k-research-pr.md`: the prepared draft research PR description.
- `li-k-delivery.json`: exact exported branch tips, file hashes, clock times and publication status.

Use the bundle for the complete research history. The small patch covers only the PR18 repairs. The model checkpoint is an external, hash-pinned input; archived BF16 arrays suffice for reader-only reproduction.

## Import without replacing an existing branch

In a clean clone of `robbiemu/sufficient-work`, set the task-specific path below to the downloaded bundle. Use unused local review-branch names. The block checks both names, imports both refs atomically and stops on a failed check without changing the parent shell's options.

```sh
(
  set -eu
  sufficient_work_bundle=/absolute/path/to/sufficient-work-li-k.bundle
  git bundle verify "$sufficient_work_bundle"
  git bundle list-heads "$sufficient_work_bundle"
  for sufficient_work_ref in refs/heads/review/pr18-repair-20261212 refs/heads/review/li-k-expanded-20261212; do
    if git show-ref --verify --quiet "$sufficient_work_ref"; then
      printf 'Choose an unused local review branch: %s\n' "$sufficient_work_ref" >&2
      exit 1
    fi
  done
  git fetch --atomic "$sufficient_work_bundle" refs/heads/codex/k-paid-bf16-queries:refs/heads/review/pr18-repair-20261212 refs/heads/codex/li-k-expanded-search:refs/heads/review/li-k-expanded-20261212
  git switch review/li-k-expanded-20261212
  python3 -B artifacts/kv-cache-reuse/li-k-search/verify_deposit.py
  ruby scripts/build_map.rb --check
)
```

The manifest check validates byte identity; the [reproduction guide](REPRODUCE.md) identifies the independent arithmetic, source-port and native-forward checks. The [scientific synthesis](README.md) states the scope of the theorems and measurements.

## Publish through a write-authorized connection

Refresh the remote branch before publishing. Inspect any new remote commits and integrate them deliberately. The following block stops if the ancestor check or repair push fails, before attempting the research push. Both ordinary pushes reject a conflicting remote history.

```sh
(
  set -eu
  git fetch origin
  git merge-base --is-ancestor origin/codex/k-paid-bf16-queries review/pr18-repair-20261212
  git log --oneline origin/codex/k-paid-bf16-queries..review/pr18-repair-20261212
  git push origin review/pr18-repair-20261212:codex/k-paid-bf16-queries
  git push origin review/li-k-expanded-20261212:codex/li-k-expanded-search
)
```

The prepared comment accurately describes the local work and failed publication. Once the repair push succeeds, update its first paragraph to give the observed published commit before posting it. Replace PR18's earlier description with `pr18-review-repairs-description.md` so its claims and immutable links identify the repaired revision. That description is prepared for the published repair; its new commit links become available after the push. The research PR can then use base `codex/k-paid-bf16-queries` and head `codex/li-k-expanded-search`, with `li-k-research-pr.md` as its body. If using an authenticated `gh` CLI, pass the exact files with `--body-file`; preserve the intentional newlines.

The original SmolLM3 Metal/CUDA packed-versus-packed comparison still requires its authenticated source captures. None of the new Qwen experiments replaces those inputs. The research records include no maintainer decision resolving K or K3.
