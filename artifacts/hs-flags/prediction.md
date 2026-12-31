# Paying for a failed mask without paying for identification

Assume a deterministically obtained [close sign circuit](orthogonal.md) with near-linear size and charged setup at dyadic order $n$, with at most $nK$ unknown wrong entries and $1\le K\le\operatorname{polylog}(n)$. The supplied table $A$ is Hadamard. The predictor may be any sign matrix. Here are two different uses of that hypothesis. In both, charge [all work](../kh-sprint-2026-12-19/h1/scan.md#statement).

## One bank on one supplied table

Given the current patched **Hadamard** circuit $C$ and a bank, suppose one can check a particular mask chosen by that circuit on $A$. Permit the following weak interface.

* Accept only if the mask meets the sharp [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) bound on $A$.
* Otherwise return any **row index** at which $A$ differs from $C$. Even a valid mask can be rejected with such a witness.

If the check costs $\widetilde O(mn)$ for $m$ bank rows we get deterministic sharp HS for that bank at the same total bound. We need only check mask proposals of the [circuit algorithm](../kh-sprint-2026-12-19/h1/circuit.md) for the current $C$. Every proposal already works on its predictor. No separate equality test is required.

Run the [scalar correction](orthogonal.md#why-an-interruption-pays-for-a-pass) with this modification at the successful Gram test. On each such test run the circuit selector on $C$. On acceptance return its mask. On rejection use the supplied row to start the same descent. The proof uses only that this row differs from the frozen pass's final prediction. The row can be read on both tables in near-linear work by a row query and one transposed circuit evaluation. The failing rows can change completely from pass to pass. The increase in the growing sets is paid for by the initial error budget. Thus at most polylogarithmically many checks and circuit calls suffice. This bounds retries under a **total edit** promise even when changes concentrate and no error subspace or per-row bound is supplied. Compare [learning the rows that spoil one step](../hs-transcripts/directions.md#learn-only-the-rows-that-spoil-a-step).

In particular it suffices to obtain raw **row sums** on column signings of $A$ in deterministic $\widetilde O(n)$ charged work per signing. Let $u_i$ be the normalized inputs or zero, and $\lambda=\sqrt{2\ln(4mn)}$. The [circuit margin](../kh-sprint-2026-12-19/h1/circuit.md#checking-the-result) gives peak below $\lambda-\ln(4/3)/\lambda$ for $C$ on nonzero inputs. Round each $u_{ij}$ toward zero to mesh $1/Q$, $Q=\lceil32n(1+\lambda)\rceil$. For each signed rounded word compute all raw sums on $A$ by binary decomposition. A product on a zero-one word uses the half-sum of two products on signs. Accept if all rounded peaks plus $n/Q$ are at most $\lambda$. Otherwise any failing row differs, since $2n/Q<\ln(4/3)/\lambda$. No transpose products on the supplied table are used.

For example with flat input, $n=16$ and one bank row, take $C$ to be binary Walsh. The mask $(-1)^{x_1x_2+x_3x_4}$ has normalized peak one. Multiply its signs into the columns of $C$ to obtain $A$. The **same** mask gives normalized peak four, above $\sqrt{2\ln64}$. A failing row certifies a discrepancy. Negating just one row of $C$ instead leaves the peak of every proposal unchanged. An accepting answer can stop with the whole row wrong. These are examples of the interface, without any assertion that the selector uses this particular mask.

Without any checking hypothesis one still gets a loose answer on $A$ by using the first orthogonal prediction. Indeed the absolute row sums of $AC^\top/n=I+A(C-A)^\top/n$ are at most $1+2K$. Thus a circuit mask with peak at most $\lambda$ on $C$ has peak at most $(1+2K)\lambda$ on $A$. This last estimate alone loses the required constant.

## If prediction works on every table

Uniform near-linear acquisition of such predictors on every sufficiently large dyadic order is equivalent in **charged work** to compiling an **exact** near-linear transform circuit, with the same packed-operation convention. It is enough for the predictor to work on the replicated inputs below. This distinction matters when trying to remove the hypothesis in the one-bank result.

Suppose the bound on wrong entries at order $d$ is $d\log_2^a(2d)$ for a fixed $a\ge0$, increasing $a$ if necessary. Choose a dyadic $L$ of order $\log^a(2n)$ large enough that $L\ge4\log_2^a(2nL)$, eventually possible since $\log_2(2nL)\le2\log_2(2n)$. On input $A$ run the predictor on $W_L\otimes A$ with raw Walsh $W_L$. Each lifted probe costs at most one original sign. By restriction, undoing the block signs gives $L^2$ predicted sign circuits $B_j$ for $A$ with
$$
               \sum_j \operatorname{dist}(B_j,A)
                     \le nL\log_2^a(2nL)\le nL^2/4 .
$$
Compare each $B_j$ with $B_1$ by [packed interval sums of squares](../hs-actions/repair.md#extracting-the-two-lists) on their difference. For every row bisect only intervals of positive squared mass, retaining the unequal singletons. This uses only public circuits. Each disagreement location is wrong in at least one prediction. There are at most $nL^2/4$ distinct locations, so even charging the possible repeats and all ancestors separately gives $\widetilde O(n)$ work. Batches of at most $n$ interval requests use the same integer residue sizes as in the moment operation, since the difference entries are $0,\pm2$.

Read the actual table at every disagreement and patch $B_1$ there. Each remaining error was common to all $L^2$ predictions, so there are at most $n/4$ left. The [one-batch repair below minimum distance](../hs-actions/repair.md) applies to the patched sign circuit with no oracle. Conversely an exact compiler produces a predictor with no errors. There is no need to implement an entrywise majority by a linear circuit.

For $L=2$, one unanimous wrong cell costs all four copies. Disagreement in one copy costs only one error but exposes its address publicly. The argument uses a guarantee on the enlarged input. A close predictor on the given order alone need not come with predictors on its repetitions.
