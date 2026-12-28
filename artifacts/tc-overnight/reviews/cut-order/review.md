# Review of the affine cutoff index

**Verdict.** The revised [argument](../../t/theory/cut-order.md) supports a conditional answer to [T](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md). With fixed rows, a fixed checkpoint, exact affine comparisons and a verified index, 64 strict decisions need at most seven exact row probes per request. This saves at least 57 probes against a fresh scan. Acquiring the rows, evaluating both endpoints, verifying the order and returning answers by ID all have costs. The probe theorem alone cannot establish lower elapsed time, cheaper first use, agreement with another score or improvement after training.

This review covers the versions in [inputs.sha256](inputs.sha256), on project base `40977a929f31b931c4372f2c9e1d462c6d3c5b1b`. I rechecked the clarifications in revision `9d8c0d63` of the argument after reading `2d72218d`.

## Model boundaries

* Counting $s$ bits allows at most $2^s$ observable states, including framing. Giving the decoder a free length would allow 15 strings of length zero through three, enough to hold all 12 codes in the three-row example. The revised convention rules this out.
* The lower bounds are worst cases over unrestricted affine scores. The fixed public query $q(t)=(t,1)$ at zero cutoff realizes all the hard affine instances. A constant query can store all decisions in $n$ bits and answer with zero probes. Gradient probes rely on public scales and cutoffs or return those data with the row.
* The two endpoint **signs** can leave a row ambiguous. Its two numerical values determine it. At $t=1/2$, both $1-2t$ and $2t-1$ fail strict positivity. Complementing the former gives oriented bits $1,0$ in the prescribed order. Reversing them breaks the prefix required by the search. Positive and nonpositive constants belong at opposite ends.

## Proof checks

**Rounds.** The induction for infinite homogeneous sets works because the first enumerated point of a retained subset fixes the color of all its extensions in the thinned tail. Numerical sorting happens inside the coloring. A finite packet therefore admits the same state across all $n+1$ prefix instances. At a fixed intermediate query the complete row at each rank has two values, with a single change as the prefix grows. Any $m$ addresses yield at most $m+1$ replies, even when each probe reveals numerical values. With $L(0,k)=1$, a valid leaf bound is
$$
L(R,k)=\max_{0\le m\le k}(m+1)L(R-1,k-m).
$$
The same residual bound applies on every branch. Balancing the factors maximizes the product, and ordered bins attain the capacity. This gives the stated round tradeoff. The probability-one extension can fix a single tape on the countable rational instances and requests. A finite threshold alphabet permits storing all transitions.

**Perfect trees.** Color by the entire vector over permutations and signs so the low and high values are shared. For each signed permutation, $2^d$ distinct outputs at cap $d$ force a median split at every node. For a fixed packet and fixed signs by ID, the median ID and its two possible observations determine both child histories. Recursion identifies every rank. On the all-high path, each next rank is forced and only the sign can vary. This path's output determines all signs, so each packet accommodates at most $2^d$ signed permutations. Conversely one known orientation per depth recovers its entire level from relative parities. The resulting $n!2^{n-d}$ states require 347 bits at $n=63$. This compression needs an orientation as well as the strict decision on each probe.

**All caps.** The $m-1$ separating queries distinguish $m^n$ words. Given the packet, each query's addresses and stopping point follow from the previous replies, so the padded transcripts admit at most $m^{k(m-1)}$ possibilities. With $r=n/k$, taking $m=2$ covers $r$ near one. Taking $m=1+\lfloor r/2\rfloor$ leaves at least $n/2$ in the coefficient of $\log_2 m$. As $r$ grows, $m=1+\lfloor r/\log_2 r\rfloor$ makes that coefficient asymptotic to $n$ and $\log m$ asymptotic to $\log r$. Disjoint triples cost four bits per probe saved near $k=n$. Otherwise the bucket method pays at most $d+\lfloor k/2\rfloor$ probes for $k\ge 2d$ and $n(\log_2 r+O(1))$ bits. At smaller caps, $\log k=O(\log\log n)$, making the full order sufficient for the same leading ratio. This verifies $S(n,k)=\Theta(n\log_2 r)$ for $d\le k<n$, with ratio to $n\log_2 r$ tending to one as $r\to\infty$.

**Cosine.** On a segment with nonzero norms, concavity makes the positive-cutoff true set an interval. Negating the row gives a closed false interval for negative cutoffs, including a possible singleton. Starting with the value at the left endpoint, omit any change already in effect there or strictly beyond the right endpoint. At a shared coordinate process inclusive changes before exclusive ones. The sorted event tests therefore form a prefix of length at most $2n$. Finding its length needs at most $\lceil\log_2(2n+1)\rceil$ full geometric probes. The argument gives only an upper bound for nonzero cutoffs.

## Reproduction

The [supplied tests](../../t/theory/test_cut_order.py) and [independent checks](check.py) ran serially under Python 3.11.15. The latter compare the [implementation](../../t/theory/cut_order.py) with a separate capacity recurrence, test whether a two-probe tree exists for groups of three-row inputs and test the largest 63-row code at every root and every gap. For each possible first ID, every set of five individually feasible signed permutations fails some second-probe requirement, and at least one set of four succeeds. This verifies the finite instance after thinning. The infinite argument is a proof check. Additional checks cover bucket boundaries and exact rational cosine comparisons at cutoffs $\pm12/13$, including six changes on three rows and eight on four. The cosine examples use known roots. No general geometric solver, training run or timing benchmark was tested.

Run from the project root to compare both scripts with [recorded stdout](check.txt).

```sh
D=artifacts/tc-overnight/reviews/cut-order
shasum -a 256 -c "$D/inputs.sha256"
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
(
  python3.11 -B artifacts/tc-overnight/t/theory/test_cut_order.py &&
  python3.11 -B "$D/check.py"
) | diff -u "$D/check.txt" -
(cd "$D" && shasum -a 256 -c SHA256SUMS)
```

The practical follow-up is to measure how many repeated requests repay verification and output assembly against both rescoring and a numeric transition cache.
