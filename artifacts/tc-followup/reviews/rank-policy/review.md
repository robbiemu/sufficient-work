# Independent review of the fourteen-row order policy

**Supported at the revised manifest.** For a fixed pair of total orders on 64 IDs, with the proxy order supplied and stable valid full keys, `decide` approves every identical pair. With fresh independent uniform tickets, the approval probability on each pair with Kendall $\tau<1/2$ is at most $496927925/10^{10}<1/20$. It requests 14 full keys before deciding and requests exactly 50 more on refusal. The original documentation overstated request validation. Its saved replacement states the required oracle promise and reproduces the exception boundary below. [Original manifest](../../probes/rank-policy/initial-manifest.txt) · [Revised manifest](../../probes/rank-policy/SHA256SUMS) · [Implementation](../../probes/rank-policy/policy.py)

## Probability and sharp cap

The 2,016 pairs give $\tau=1-2K/2016$ at inversion count $K$. Each pair is comparable once the tie priority is applied. Approval is exactly the event that the sample induces no inversion. Swapping an adjacent inverted pair in the full order removes only that inversion, with the sample law fixed, so the upper proof can start at $K=505$. Its graph recursion bounds the miss branch and the branch that takes a vertex and omits its neighbors. The marked-state bound uses transitivity to bound the inversions on opposite sides of a marked row. Both probability bounds apply to the same fixed graph. The outward-rounded source certificate and the independently rounded certificate replayed to their recorded upper bounds. [Upper proof](../../probes/known-order/README.md) · [Independent upper review](../known-order/review.md)

With at most 13 probes, fix the seed on one perfect panel and pad its set of probed IDs to thirteen. Missing the random marks preserves every numerical reply and the decision. The marked panels keep all projected gradients, the full query and the candidate norms fixed. The census gives avoidance at least $231449819300/4611371862904>1/20$ for every padded set. Averaging yields the same lower bound for some fixed bad panel. This proves necessity in the stated adaptive probe model. Both lower calculations reproduced the 74,880 histogram census and the limiting fraction. [Lower proof](../../probes/known-lower/README.md) · [Independent lower review](../known-lower/review.md)

## Exact ticket law and fallback

At zero-based proxy position $i$, the proof's exponent is $j=\max(i,63-i)-32$. The implementation's first half uses the row weights $513^j500^{31-j}$ from outer to inner. The second half uses their reflection and returns the sampled IDs in proxy order. The two independently uniform tickets range over the same degree-seven elementary symmetric sum of bit length 1,972.

For remaining count $s$ and current weight $w$, let $e_t$ be the degree-$t$ symmetric sum of the tail. The first $we_{s-1}$ tickets include the current row. Dividing by $w$ maps exactly $w$ tickets to each tail ticket. The remaining $e_s$ tickets omit that row and subtract the size of the include block. Induction gives each subset exactly its product of weights in tickets. I enumerated 11,520 tickets in small tables and checked interval endpoints for 51 subsets of the full table by independently summing the mass of lexicographically prior subsets. The default path uses two `SystemRandom().randrange` calls. The probability result assumes the uniform independent draws stated in the proof. [Independent check](check.py)

The paid key is the negative supplied score followed by the ID. Finite floats are converted to their exact binary fractions. The control compares mixed integer, rational and floating keys by independent integer cross-products. It includes a difference lost by conversion to float at $2^{53}$, a decimal fraction, an exact subnormal tie and signed zero. There are 91 paid-key pair comparisons before the decision. On refusal `decide` buys only unqueried keys and sorts all 64 cached values. The returned ranking is the reference order on that branch. The query, proxy scores, table, randomness, input validation and fallback sorting also have costs.

The [first version](../../probes/rank-policy/first.md) said a malformed request raises an exception. Give ID 7 a NaN score and every other ID a decreasing valid score. Two zero tickets skip ID 7 and approve with 14 calls. A replay that selects ID 7 raises `ValueError`. The [revision](../../probes/rank-policy/README.md) explicitly requires valid keys at every ID and limits key validation to purchased replies. I rechecked this correction on both paths. Approval under a malformed oracle supplies no assurance.

## Witnesses at the inversion threshold

The original 531-inversion example approves with probability $0.029830234684$ rounded. The uniform fourteen-subset would approve it with probability $0.090972422859$. I reproduced both values by an exact count of increasing subsequences and by counting the mass that omits the first nine positions.

For a closer case take the identity proxy. Move IDs 11 through 15 to the end in reverse order and IDs 45 through 50 to the beginning in reverse order. The 505 inversions equal $250+285-5\cdot6$. Every sampled mark inverts a pair with one of the seven opposite-half rows. Hence the passing mass is the product of the degree-seven symmetric sums on the two unmarked halves. Dividing by the square of the full half mass gives approval probability **0.049501055437** rounded. An independent state count by last full rank agrees exactly. Two zero tickets pass and a ticket selecting ID 11 with seven unmarked right rows fails. At 504 inversions, obtained by changing the first-half mark 15 to 16, the approval probability is $0.049830162427$. This is consistent with requiring certain approval only for identical orders.

On the same 505-inversion case, give both halves one shared uniform ticket. Each half keeps its correct marginal. The joint sample passes when its shared subset avoids the union of the first-half marks and the reflected second-half marks. This yields $0.099986662366$ approval. Giving the original rule two independent chances to approve yields $0.096551756385$. Both calculations exceed 5% and make the single-use and independence premises substantive.

## Scope in T and LESSER

This settles the [known-order Kendall criterion](../../plans/known-order.md) and gives a reference implementation for the ranking part of the preselection question in [LESSER §6](https://arxiv.org/html/2610.03702v1#S6). The false-approval risk is conditional on one fixed bad panel. On the 104 retained first-query readout rankings, the saved exact mass calculation gives $2.656847244\cdot10^{-6}$ approvals in total expectation, with 54 panels having positive approval mass. Under a uniformly drawn panel from that bank about 11.48% of approvals come from bad panels. Both coverage transcripts reproduced. This is retrospective arithmetic on overlapping saved panels. Top-set membership, update direction, the deterministic cutoff criterion in T and any end-to-end speed claim require their own evidence. [Coverage replay](../../probes/known-coverage/check.txt) · [Coverage review](../known-coverage/review.md) · [T criterion](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md)

## Reproduction

Run from the repository root with Python 3.11.15 and assertions enabled. The [input list](inputs.sha256) pins both policy revisions and the cited proof and review bundles. The [review transcript](check.txt) records the new controls. [Review manifest](SHA256SUMS)

~~~sh
set -eo pipefail
x=artifacts/tc-followup
p="$x/probes/rank-policy"
r="$x/reviews/rank-policy"
shasum -a 256 -c "$r/inputs.sha256"
(cd "$r" && shasum -a 256 -c SHA256SUMS)
(cd "$p" && sed 's/  README\.md$/  first.md/' initial-manifest.txt | shasum -a 256 -c)
for d in "$p" "$x/probes/known-order" "$x/reviews/known-order" \
  "$x/reviews/known-lower" "$x/probes/known-coverage" "$x/reviews/known-coverage"
do
  shasum -a 256 -c "$d/inputs.sha256"
  (cd "$d" && shasum -a 256 -c SHA256SUMS)
  python3.11 -B "$d/check.py" | cmp - "$d/check.txt"
done
d="$x/probes/known-lower"
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$d/check.py"
python3.11 -B "$r/check.py" | cmp - "$r/check.txt"
~~~
