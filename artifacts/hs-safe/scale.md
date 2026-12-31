# Pay for the last few uncertain rows

How much is lost in transferring a hypothetical exact-sum lower bound to weak reporting? Here the two kinds of mistakes give different guarantees. We use [scattered row layouts](scatter.md) and the [two-sided repair algorithm](repair.md). The idea of scanning a few residual rows after a cheaper layout for **named** erasures arose in the independent review of [repeated calls](fraction.md).

Suppose all exact row sums need $\Omega(t^{1+\delta})$ deterministic scalar probes at dyadic orders on some sequence, $0<\delta\le1$. Even a reporter allowed to choose signs on a prescribed half and report that product would have the following lower bounds at corresponding larger orders $n$. The same bounds hold for reporting row sums. Fix $0<\rho\le1$.

| Task on a fraction $\rho$ of the coordinates | Necessary probes up to logarithms |
|---|---|
| Name them and be exact | $n^{1+\delta/(2-\delta)}$ |
| No need to name the hits, constant absolute error | $n^{1+\delta/(2-\delta/2)}$ |
| No need to name the hits, error $n^{1/2-\epsilon}$ for fixed $0<\epsilon\le1/2$ | $n^{1+2\epsilon\delta/(2-\delta/2)}$ |

For example, exact hardness with exponent $3/2$ would imply exponents $4/3$ for named 99% exact, $9/7$ for unmarked 99% exact, and $5/4$ for the [mask itself](align.md). These are conditional **probe** implications. There is no such $3/2$ premise established here.

## Stop scattering below a threshold

Let $K$ be an integer in $[1,t]$. Write $D_K(t)$ for the optimal scalar depth to give all but at most $K$ exact outputs on a private table, in the same fixed or signed task and with named errors in the first case of the table, unmarked errors otherwise. In the signed problem the word must be supplied. Write $R(n)$ for the corresponding enlarged reporting task from the table above. We show
$$
             R(n)\ge\frac{n}{2t} D_K(t).                             \tag{1}
$$

In the [one-call construction](scatter.md#a-public-layout) take $q$ dyadic of order $C_\rho\log(2t)$ and $p$ dyadic with $p\ge C_\rho ht/K$, where $h=1$ for named exact reporting and $h=\lceil64(E+1)^2/\rho^2\rceil$ for unmarked error $E$. Require the same coverage property after selecting **$K$ classes** in each of any $p/2$ groups. For fixed choices these are independent uniform $Kq$-subsets across the groups. The failure probability in the prior proof on a fixed test set is $\exp(-\Omega(\rho pKq))$ since $hqt\le pKq/C_\rho$. The number of choices is bounded by $2^p t^{Kp/2}2^{qt}$. The union bound succeeds for sufficiently large $C_\rho$.

For unmarked error call a private block bad if **two** survivors have exact products differing in at least $K$ positions for the reported word. If at least half the groups have a bad block, select one such block and one such pair per group, with any $K$ differing positions. The same fair coin in that group changes the output over **every** one of its selected classes. The [interval calculation](scatter.md#a-single-supplied-table) gives the contradiction as before. Outside the bad groups any one surviving private product supplies a report with fewer than $K$ errors throughout its block's survivors.

For named exact reporting instead call a block bad if at least $K$ of its positions have any variability. No simultaneous pair is needed. Every covered position has **no** certifiable output, since changing even one contributing value while holding the others fixed changes each Walsh sum there. Fewer than $\rho qt/4$ positions could contain reports if half the groups were bad. Thus in the good groups one may name all constant responses. In either case at least half the blocks pay $D_K(t)$ by the remaining-depth adversary for that task, proving (1).

## How far can we lower the charge?

For ordinary row sums with named residuals the extra price to finish is $Kt$. With unmarked residuals the [repair argument](repair.md#at-small-error-and-at-the-boundary) costs another $O(\log t)$ calls for a transposed integer product and $\widetilde O(tK^2)$ scalar reads. The first reported integer vector can be rounded and clipped. All second calls are ordinary row sums under signed permutations and transposition.

For the signed-half variant, simulate ordinary sums of order $t$ by $O(\log t)$ signed calls of order $2t$ as in the [signed digit argument](scatter.md#from-one-private-task-to-the-other). At a missed coordinate either member of its pair may be wrong. The output has at most $O(K\log t)$ wrong coordinates by the union bound. The integer recurrence uses the supplied signs only, never the correctness of predictions. With named erasures retain the union of missed indices. Otherwise round decoded values and clip, with a default zero on invalid residues. Use this simulation for all calls in the preceding paragraph, including transposed ones. Thus with $P(t)$ the exact sum depth, $u=t$ for fixed and $u=2t$ for signed,
$$
          P(t)\ \le\ \widetilde O\big(D_K(u)+tK^a\big),
          \qquad a=1\text{ for named},\quad a=2\text{ for unmarked}.    \tag{2}
$$
The powers of logs in this relation are absolute.

Take $K=\lfloor t^{\delta/a}/\log^C(2t)\rfloor$ for a sufficiently large fixed $C$. The last term with its logarithms is $o(t^{1+\delta})$. Apply (1) at private width $u$ and take $n$ the least permissible dyadic size up to a constant factor. For constant errors or named erasures $n=\widetilde\Theta(t^{2-\delta/a})$. For power error choose $n^{2\epsilon}$ comparable to $q u^2/K$ with sufficiently large factor. This gives the three transfers by substituting into (1).

The power improvement in the unmarked case uses exact orthogonality twice. It supplies the identity $t\mathbf1-v=A^\top x+e$ for the two sparse errors and the squared-bias bound needed to locate the next columns without scanning all the entries. Merely knowing that the output vectors have small Hamming diameter need not identify where their errors are.

## Matching the named transfer through exponent three halves

There is a sharper conclusion using [the path estimate](path.md). In (2), use $a=1$ for **both** types of error whenever $K\log^2(2t)=o(\sqrt t)$. The extra logarithms cover the signed-digit simulation and transposed products. Now take
$$
          \xi=\min(\delta,1/2),\qquad K=\lfloor t^\xi/\log^C(2t)\rfloor.
$$
The additional term $tK$ including logarithms is still $o(t^{1+\delta})$ for large enough fixed $C$. Thus for unmarked errors the improved exponent is
$$
                1+\frac{2\epsilon\delta}{2-\min(\delta,1/2)}
$$
where $\epsilon=1/2$ for constant errors. For $0<\delta\le1/2$ the constant-error transfer equals the named exponent. In particular a hypothetical $3/2$ lower exponent at the exact task would imply **$4/3$ even with unmarked errors**. These statements supersede the weaker unmarked rows of the table for this purpose. The basic argument is included to separate the role of the more involved path calculation.
