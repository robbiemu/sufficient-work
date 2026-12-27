# Known score alphabets and a sharp risk at 67 levels

This internal Codex review supports the [five probe caps](../../probes/alphabet.md) under the [finite oracle](../../probes/finite-keys.md). The last column includes alphabets larger than the decoder's grid whenever they contain the same 68-level subfamily. I also obtain the exact minimax risk **$2305/48384$** at 67 levels and cap 61. The source's simpler rule has risk $3/61$. Both meet the $1/20$ requirement.

| Distinct levels | 64 | 65 | 66 | 67 | At least 68 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Least cap with perfect completeness | 16 | 53 | 61 | 61 | 62 |

The 16 insiders I and 48 outsiders O are known. Each perfect panel must assure almost surely. Risk is the probability of assurance on a fixed failing panel, maximized over such panels. The table holds separately for exact membership, centered cosine at least $4/5$ and raw cosine at least $4/5$. A perfect panel must have a defined update for the direction claims.

## Checking the original bounds

Pad the decision to its cap with distinct unused probes and retain the decision. Use the same seed on coupled assignments. All perfect inputs below assure simultaneously except on a null set, since only finitely many are used. Up to the first changed row, both transcripts and next actions coincide. This works for numerical probes and ID-dependent policies. It requires a subfamily with the same public information and replies determined by the queried ID and its level. Arbitrary assignments of scalar scores alone would be insufficient if one full reply could encode other scores.

* **64 levels.** At cap 15 a uniform exchanged pair is missed on the perfect path with probability $(16-s)(33+s)/768$ for $s$ insider probes. The minimum is $1/16$. Reading every insider at cap 16 checks the entire high block.
* **65 levels.** At $48\le b\le64$ let $d=64-b$. Starting from the all-outer panel, move one row to 49 and a row of the opposite stratum into the vacated slot. The intermediate panel is perfect. If $u,v$ insiders and outsiders were omitted initially, the omitted first moves alone give $2uv$ indistinguishable failures. Among probed first moves the insider in position $r$ forces at least $(48-b+r)_+$ outsider omissions on its intermediate path. The two strata give $\binom{v+1}2+\binom{u+1}2$ further failures. The sum is $\binom{d+1}2+uv$ among $2\cdot768$ trials. In the switched scan of the source, each stratum separately fits the cap. A miss requires the side containing 49 to start and the two shuffled positions to sum above $b$. If 49 is absent, both sides of any failure have an improper row. If just one side has an improper row, counting forces 49 on the other side. Exactly $\binom{d+1}2$ position pairs suffice for the upper bound. This gives $13/256$ and $11/256$ at 52 and 53.
* **66 and 67 levels.** Reserving both endpoints at 66 permits a one-row failure at every ID on the same perfect panel. The cap-60 floor is $4/64$. At cap 61 the 66-level policy reaches the floor $3/64$. I checked the source's two rules by counting all feasible profiles with at most three improper rows per side. Each rule first reads 13 I and 45 O. Larger improper counts force rejection. Seeing the lowest central I and completing O forces all low slots to be occupied by O on any pass. The reversed check holds for the highest central O. The [replay](check.txt) gives the claimed 67-level peak $3/61$.
* **68 levels.** On the perfect left and right neighbors the respective one-row changes to 1 and 68 bound expected omissions by $16\alpha$ and $48\alpha$ on their respective sides, for worst risk $\alpha$. Averaging over the opposite mark is valid because that mark is independent of the perfect run. Missing both marks on the bad panel is equivalent to missing both on the common base, with probability at most $2/768$ after padding to 61 probes. Clearing denominators in the union bound gives $(768+16^2+48^2)\alpha\ge3\cdot64-2$, hence $\alpha\ge95/1664$. At 62, all I and 46 uniformly sampled O miss a fixed winning O with probability $1/24$.

## A stronger lower bound at 67 levels

Put $k=16,n=48$. At cap 61 there are three omissions. Start at any perfect base using levels 52 through 67 for I and 1 through 48 for O. Move one insider to 51, leaving its old high level free. Call this perfect panel $P$ and let $v$ count its omitted O. Select uniform independent IDs $i\in I,j\in O$, independent of the seed. Lift $j$ to 50, obtaining a perfect $S_j$. Then lower $i$ to 49, obtaining a one-exchange failure. The moved insider at 51 is eligible as $i$.

On $S_j$ each of the $n-1$ other outsiders could move to the free high level and force a failure, so their expected omissions sum to at most $(n-1)\alpha$. Missing $j$ on $S_j$ has probability $E[v]/n$ by coupling to $P$. Thus the bad panel assures while missing $i$ with probability at least
$$
               \frac{3-(n-1)\alpha-E[v]/n}{k}.
$$

A disjoint event sees $i$ and misses $j$. Move only $i$ to 49 on $P$, which still gives a perfect panel. If $i$ was the $(13+h)$th insider probed on $P$, $h>0$, this modified path must still reach that probe and must omit at least $h$ outsiders. It is independent of $j$. Each missed $j$ transfers assurance to the bad panel. There were $13+v$ insiders probed on $P$. Summing over the late positions adds at least $E[\binom{v+1}2]/(kn)$ to the first bound. Therefore
$$
             63\alpha\ge3+\frac{E[\binom v2]}{48}.
$$
Reflect levels by $x\mapsto68-x$ and exchange strata. For a perfect panel formed by moving one outsider from the base to 49, with $u$ omitted I, the same calculation gives $63\alpha\ge3+E[\binom u2]/16$.

Now choose each moved ID uniformly in its stratum. Conditional on a base path omitting $v_0$ outsiders, the first panel has $v=v_0$ when the moved insider was one of the $3-v_0$ omissions. For the $(13+h)$th probed insider it has $v\ge h$. Hence $16E[\binom v2\mid\text{base path}]\ge f(v_0)$, where
$$
 f(t)=(3-t)\binom t2+\sum_{h=1}^t\binom h2,
 \qquad (f(0),f(1),f(2),f(3))=(0,0,2,4).
$$
The reflected bound gives $48E[\binom u2\mid\text{base path}]\ge f(3-v_0)$. Their charges sum to at least two. Averaging the two risk inequalities yields
$$
                \alpha\ge \frac{3+1/768}{63}=\frac{2305}{48384}.
$$
All averages use fixed panels chosen independently of the tester. The lower bound needs only one-exchange failures.

## A matching adaptive rule

Shuffle I and O independently and always read the next row of the specified stratum. Refuse on an I below 49, an O above 51 or a probed crossing. Call central levels 49, 50 and 51 **A, B, C** for I and **a, b, c** for O. Read 13 I and 45 O. Use the following schedules for the remaining three probes. Assure if no refusal occurs.

* Whenever A appears, use all remaining probes of the last three on O. Whenever c appears, use them on I. These instructions include observations during the initial samples.
* If the initial sample shows no central level, choose IOI or OIO with equal probability. In IOI, if the first probe reveals C, use OO next. In OIO, if the first probe reveals a, use II next.
* If the only central observation is a, choose IIO with probability $2/3$ and III otherwise.
* For all other clean initial observations, use OOO with the probability below and III otherwise. The A and c instructions still take precedence.

| Central observations, sorted by level | C | B | b | aB | aC | bC | BC, ab, aBC or abC |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Probability of OOO | 1 | $1123/4914$ | $3791/17010$ | $163/630$ | $7/34$ | $9025/44226$ | $1/4$ |

For example, suppose the only central rows are A and b, and every outer row is proper. A must be missed initially. If b was observed, only OOO can pass. If both are hidden, each is uniform among the three remaining positions of its stratum. In IOI the pass probability is $1/3+(1+2)/9=2/3$. Missing A entirely contributes $1/3$. Seeing it on the first or second insider probe leaves respectively one or two possible missed positions for b after switching. OIO gives $2/3+1/9=7/9$. The total is
$$
 \frac3{16}\left(\frac{45}{48}\frac{3791}{17010}
                +\frac3{48}\frac{13}{18}\right)=\frac{2305}{48384}.
$$

The [checker](check.py) verifies the upper bound by complete enumeration. Each central level is absent, I or O. Count improper low I and high O separately and discard profiles overfilling the low or high blocks. An initial pass requires every improper row hidden. In a stratum of size $m$ with $s$ named central rows seen and $r$ named central or improper rows hidden, the probability of these particular statuses is $(m-3)_s(3)_r/(m)_{s+r}$ using falling factorials. The remaining three rows are exchangeable within each stratum. The checker branches equally over their remaining positions on every probe and applies the switches at observation time. Of 252 feasible profiles, 20 are perfect and all pass surely. Six attain the lower bound. The choice of probabilities used a small numerical linear program. The exhaustive rational check and the coupling proof establish optimality independently of that search.

## Transfer to the classifier and limits

In the [same-function construction](../../probes/same-function.md) the variable block of row $i$ has fixed length $2^{-22}$ and depends only on its level. The graph computes $A\theta$ before contraction with the example, and $\theta$ selects a fixed column. This keeps the visible activations and readout gradients fixed. The query is fixed as well. The readout and first hidden terms cancel, leaving $3j\,2^{-34}$ in the full dot. Dividing by $3/2$ yields level $j\,2^{-33}$. Exact keys are needed here. A hidden matrix lookup for free or a ranking-changing reduction would alter the oracle.

For both the raw sum and the sum centered by subtracting a quarter of the pool, the two cancellation axes have norm at most $24/2000$ originally and above $7/5$ after one exchange. The original readout coordinate exceeds $9/100$. Each row off the axes has norm below $1/31$, and the coefficient absolute sum is at most 24. Splitting the dot across the two blocks bounds the absolute cosine by $(24/2000)/(9/100)+(24/31)/(7/5)<4/5$. The disjoint matrix entries keep every update nonzero. I checked the projection inequalities for 768 exchanges under each convention. Thus the same hard panels work for both direction targets. Every direction failure in this family requires a membership failure, so the membership rules suffice as upper bounds.

This concerns the cap before assurance or abstention. The [T criterion](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md) for deterministic individual cutoff decisions and savings remains open here. A next question is the exact cap-61 risk at 68 levels, where the present lower bound exceeds $1/20$.

## Replay

The internal AI audit used Python 3.11.15 on the [pinned working files](inputs.sha256) at checkout `8e0069e1566e73d77940a5c363b619a09b0ceaa7`. Both source transcripts and the independent replay matched byte for byte. Run from the repository root.

~~~sh
set -e
set -o pipefail
bundle=artifacts/tc-followup/reviews/alphabet
probes=artifacts/tc-followup/probes
shasum -a 256 -c "$bundle/inputs.sha256"
python3.11 -B "$probes/alphabet.py" | cmp - "$probes/alphabet.txt"
python3.11 -B "$probes/same_function.py" | cmp - "$probes/same_function.txt"
python3.11 -B "$bundle/check.py" | cmp - "$bundle/check.txt"
(cd "$bundle" && shasum -a 256 -c SHA256SUMS)
~~~
