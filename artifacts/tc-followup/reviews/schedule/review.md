# Checking the two running sums and checkpoint costs

**Reproduced under the [planned charges](../../plans/contractions.md).** This internal Codex review checks [the result](../../information/contractions.md) at the [pinned revisions](inputs.sha256). It uses the [earliest signs](../common-replay/review.md) and [initial cases](../order-law/review.md) for fixed masks with unrestricted compatible completions.

## What each reduction supplies

On switched IDs the difference weights are $\pm4$ and the sum weights are 2. Hence $D/16$ is the original squared difference. On a common ID only the sum changes. Orthogonal projection gives hidden purchased sums $v_h=a+b$ and $w_h=a-b$. Inverting these two equations yields the stated three moments, including $a^\top b=(R_h-D_h)/4$. The visible contributions use every ID, even an unpurchased row with zero residual. The public scale and query projection use no hidden entries. The full Gram supplies the offline simulator with bilinear forms restricted to purchased rows.

The submitted replay matched all 35,073 prefix outcomes, including every prefix after each recorded stop. Geometric determination persists under further observations. A capped numerical verifier can still abstain, so this second check matters for the batched counts.

The [independent calculation](check.py) retests the scalar cutoffs and sums charges from both saved tables. All four baselines, seven batches and four priced schedules agree with [the tables](check.txt). The 11,116 changed rows cost 1,242 norms. Of 648 prefix-zero tests, 645 need further rows. At batch size one the total is $1242+2(648+21924)=46386$ reductions. On panel 11, $G_{8,8}+G_{67,67}=2G_{8,67}$ proves candidate 8 equals query 67. This request needs 53 of 55 active common rows after eight switches. A batch of 64 stops at 63 total returns.

## Scope of the optimum

Let $F(n)$ be the least worst excess after prefix zero. A first check at $k$ wastes at most $k-1$ rows on a hit, attained at index 1. A miss costs one extra check and leaves the same problem on $n-k$ rows. Thus
$$
 F(n)=\min\left(\{n-1\}\cup\{\max(k-1,2p+F(n-k)):1\le k<n\}\right).
$$
The checker takes the longest feasible next step at the remaining allowance and evaluates every first index. All 256 paths for $1\le n\le64$ agree. The lower bound requires every index to be possible with only abstentions as feedback. At $n=2,p=1$ the deterministic value is 1. Against a fixed hidden index, choosing checks $(1,2)$ with probability $1/3$ and $(2)$ otherwise has expected excess $2/3$ for either index.

The shared 8,580 readings, cutoff construction, scalar proofs, vector additions, storage and update execution are separate. Each dot or squared norm counts once even if a kernel can fuse them. These fresh per-request counts leave runtime, floating-point implementation and the [T criterion](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md) on savings in initial cutoff scoring open.

## Replay

Both transcripts matched from the repository root with Python 3.11.15.

~~~sh
set -e -o pipefail
x=artifacts/tc-followup
r="$x/reviews/schedule"
shasum -a 256 -c "$r/inputs.sha256"
(cd "$r" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$x/information/contractions.py" | cmp - "$x/information/contractions.txt"
python3.11 -B "$r/check.py" | cmp - "$r/check.txt"
~~~
