# Hidden slopes in the scalar model

Use the [mixed labels](free.md) and [their public coordinates](escape.md). We call the hidden field label the slope. The general question with arbitrary private sign Hadamards is open here. All costs are per block. Write $t=2mn$, $m=2s$, $n=Ns$ as there, $\kappa$ for the nonzero kernel element of $\phi$, and $\chi(a,j)=(-1)^{\tau(aj)}$. A column of hidden slope $j$ on any fixed $(i,u)=(0,u_0)$ slice has the form
$$
 F(a,z)=\chi(a,j)h(z+\phi(aj)),\qquad h:Z\to\{\pm1\}.
$$
No access to the private bases is supplied. The public field operations and linear maps have the representation in that note. Known normalizations can be removed.

* For genuine private row-signed Walsh tables, a single nonadaptive batch needs $\Omega(t m^{3/4})$ probes. Isolated adaptive per-column trees with joint postprocessing need $\Omega(t\sqrt m)$ probes. Both bounds are proved in the section on restrictions on adaptivity.
* For entirely arbitrary, even unrelated $h$, deterministic $O(t\sqrt{m\log(2m)})$ probes and $\widetilde O(t\sqrt m)$ exact-real work recover every slope. This uses just one slice.
* With a lower bound $m^{9/8}$ on each occurring multiplicity of **normalized profiles** $F/F(0,0)$ on one specified slice, deterministic $\widetilde O(t)$ charged work suffices. The proof allows arbitrary $h$ and needs no orthogonality of the private tables. Multiplicities, their association with the physical slots and all the profiles are hidden.

## A deterministic algorithm with square-root dependence on the number of labels

Take a binary subspace $H\subseteq Z$ of size $h_0$ within a factor two of $\sqrt{m\log(2m)}$, capped at $s$. Read the baseline $F(0,z)$ on $H$. Maintain the candidates $J\subseteq K$, initially all $m$. Let $b_0=s/h_0$. When $r=|J|\ge 2b_0$, consider $a\in K$ and a common offset $v\in H$. For each coset $C$ of $H$ fix a representative $z_C$ and query $(a,z_C+v)$. Each candidate $j$ predicts exactly one of these signs, for $C=\phi(aj)+H$, using its baseline. Let $D_C$ be the sum of the predictions for this coset and $r_C$ their count.

For uniform $(a,v)$,
$$
 \mathbb E\sum_C D_C^2=r.
$$
Indeed for distinct $j,k$ they predict in the same coset only if $y=\phi(a(j+k))\in H$. Averaging their product over $v$ then gives $\chi(a,j+k)$ times the autocorrelation of the baseline on $H$ at $y$. Pair $a$ with $a+\kappa/(j+k)$ to negate it. Choose a pair $(a,v)$ with sum of squares at most $r$. Whatever the replies, the number eliminated by the $b_0$ tests is at least
$$
 \sum_C(r_C-|D_C|)/2\ \ge\ r/2-\sqrt{b_0 r}/2\ \ge\ r/8 .
$$
Retain just the candidates matching their predicted sign. After $O(\log m)$ rounds, at most $2b_0$ remain. Compare any pair $j,k$ by the baseline at zero and the row $(a,\phi(aj))$ with $a=\kappa/(j+k)$. They predict opposite signs from that baseline. This takes one further probe per elimination. The query bound follows.

**Charging the work.** In the exact-real model of [the scan](../kh-sprint-2026-12-19/h1/scan.md) and [CRT procedure](../kh-sprint-2026-12-19/h1/crt.md), pack the $t$ columns into separate prime-power residues once, using the same charged CRT construction and unpacking. Moduli exceeding $8m^6$ suffice for the small quantities decoded below. Baseline and reply signs can be packed as their negative bits. Retain one packed indicator per candidate. Iterate the same number of rounds on all columns, masking updates to columns already below the cutoff by a fresh packed bit. Decode a packed sum of indicators to find this bit. For each $(a,v)$ form the score $\sum D_C^2$ in packed arithmetic. Bisection over the dyadic list of pairs chooses a pair no worse than the average, separately in each column. For each half sum all scores multiplied by the packed indicator that their pair lies in that column's current half. The indicators use products of matching prefix bits, with those bits freshly packed after comparison of the two decoded sums. All pair scores together cost $O(m^3\operatorname{polylog} t)$ operations by looping over pairs, candidates and initialized coset sums. This fits the budget since $m^3=O(t)$.

For each coset read and pack the $t$ physical replies at their individually chosen pair. For each $j$ form its packed disagreement bit by summing over pairs with their one-hot indicators and using the appropriate baseline and reply bit (XOR is $x+y-2xy$). Update the candidate indicator by multiplying by one minus the active-round bit times the disagreement bit. There are $O(\log m)$ rounds. Before the final elimination, recover each surviving index in increasing order by bisection on its rank. For each of $O(b_0)$ ranks and every column, the count in the current half is a packed sum of candidate indicators with prefix masks. Decode the counts, compare to the desired rank and repack the new masks. The terminal comparisons can then be scalar. Every saved candidate indicator is a product of $O(\log m)$ factors of degree $O(\log m)$ in the freshly packed inputs, and the scores and bisections have polylogarithmic degree as well. Sums have at most polynomial fan-in at each step. This keeps integer registers at $\widetilde O(t)$ bits, including the input idempotents. The $\widetilde O(h_0+b_0)$ packs or decodes of $t$ short values and the other arithmetic fit $\widetilde O(t\sqrt m)$, without unit-cost digit extraction.

## Repetition can apply to arbitrary profiles

Normalize $F$ by its value at $(0,0)$. Assume every resulting profile occurs at least $R$ times, for a known dyadic $R\ge m^{9/8}/2$. For instance, suppose $P_{j,0}[(u,z),(v,w)]=B_j[u,v]Q_j[z,w]$ with arbitrary order-$N$ and order-$s$ sign Hadamards, hidden column signs and permutations. At any fixed $u$ each normalized type recurs at least $N$ times over the $x$-axis, with $N/m^{9/8}\to\infty$. More generally one can use any private bases meeting the multiplicity promise on a single slice. Orthogonality on a length-$s$ slice alone does not ensure repetition.

### A compact comparison domain and its decoder

Use a dyadically sized multiset $T\subseteq Z$ of bias at most $1/4$ with respect to the binary characters, of size $\operatorname{polylog}(m)$, using the polynomial evaluation construction in [the grid note](grid.md). Work on $\Omega=K\times T$, counting occurrences. For different slopes the restrictions of any two profiles there have absolute mean product at most $1/4$. Indeed a nonzero $j$ expands in $a$ as a sum over binary functionals $\lambda$ on $Z$ of
$$
 \widehat h(\lambda)(-1)^{\lambda(z)}(-1)^{(\tau+\lambda\phi)(aj)}.
$$
The characters in $a$ are distinct and nontrivial. Between nonzero $j,k$ only matching characters contribute. These form a partial matching of the two index sets, and matched indices are different since $\tau+\lambda\phi$ is nonzero. Average over $T$, use the bias bound and then Cauchy on the two Fourier coefficient vectors. A zero slope is constant in $a$ and has zero pairing with other slopes. In particular distinct labels have distance at least $3/8$ on $\Omega$.

For a putative sign template $g$ on $\Omega$, minimize the normalized squared residual from the linear space of profiles of a given slope, allowing arbitrary real values in place of $h$. The minimizer uses the fiber averages after division by $\chi(a,j)$. This score can be computed for all $j$ in $\widetilde O(m)$ operations. For zero slope use means over $a$ at each $z$, pooling every occurrence of a repeated $z$. Round the demodulated mean once per fiber with a common tie rule before restoring $\chi$. For a nonzero slope all fibers have size $2|T|$. Its projected squared norm before normalization is
$$
 \frac1{2|T|}\sum_{z,z'\in T}
 \sum_{\delta:\phi(\delta j)=z+z'}
 \chi(\delta,j)\sum_{a\in K}g(a,z)g(a+\delta,z').
$$
For each ordered pair of multiset positions the inner correlations at every shift are one binary Walsh convolution. For each nonzero slope the two needed shifts follow by field division. Enumerate all pairs and all slopes. If some actual sign profile has distance $\le 1/100$ from $g$, the slope minimizing residual is its true slope. Indeed this actual profile gives residual at most $4/100$. Rounding any winning projection to signs has distance at most $4/100$ to $g$, since each sign disagreement costs at least one squared error. Extend its signs arbitrarily on unvisited fibers. The $3/8$ gap forces equality of slopes.

### A pooled sampler for whole types

The following uses precisely the lossless graph bound stated in [the flag proof](../hs-flags/fixed.md) (Guruswami–Umans–Vadhan, Theorem 3.5) and the averaging sampler in [the sampler proof](../h-geometry/sampler.md) (Xun–Zuckerman, Theorem 11 at exponent $1/2$). In any node of $M$ items consisting of whole normalized profiles, for any dyadic list of $w\le |\Omega|$ positions, assign $\operatorname{polylog}(t)$ probes per item so the pooled positions of each type have total variation distance at most $3\epsilon$ from uniform. Use dyadic $\epsilon=\Theta(1/\log(2t))$ small enough, say $\epsilon\le 1/(10^5\log_2(2t))$.

On the dyadically padded node use the lossless graph up to size $R$ with loss $\epsilon$ and exponent $1/8$. Let its left degree be $D=\operatorname{polylog}(t)$, right size $L\le D^2R^{9/8}$ dyadic. For the analysis only, partition the occurrences of each type into groups with sizes between $R/2$ and $R$ inclusive. Such a group of size $r$ hits at least $(1-\epsilon)rD$ distinct right labels. The averaging sampler with accuracy $\epsilon$ and failure $\delta$ dyadically below $\epsilon R D/(4L)$ within a factor two uses at most
$$
 O(w\delta^{-3/2})=O\left(w\epsilon^{-3/2}(L/(RD))^{3/2}\right)
$$
seeds. Divide this by $L$. The ratio is $O(w\epsilon^{-3/2}R^{-15/16}/\sqrt D)$, polylogarithmic because $w=m\operatorname{polylog}(t)$ or smaller and $(9/8)(15/16)>1$. Feed each edge's right label to the sampler, truncating if needed or appending every suffix if longer seeds are required. For any subset of positions, discarded duplicate edges have mass at most $\epsilon$, and among distinct labels the bad seed mass as a fraction of all group probes is at most $\delta L/(rD)\le\epsilon/2$. The rest estimate its density to within $\epsilon$. This proves the stated total variation bound for each subset separately, and hence for the whole type by pooling its groups. All neighbor enumeration and all sampler evaluations use $\widetilde O(M)$ charged work. For probes alone and $R\ge m$, take a uniform independent list of $C\epsilon^{-2}(\log(2t)+w/R)$ positions per item. For any fixed $r\ge R$ items and any subset of positions the pooled frequency is within $\epsilon$ except with probability at most $2\exp(-2Cr(\log(2t)+w/R))$. Union over $2^w$ subsets and at most $t^r$ item sets per $r$, then fix a schedule by enumeration. The charged argument uses the quoted explicit constructions.

### A split or a certified dominant label

At a node let $\mu(r)$ denote the mean of normalized column signs over its items at position $r\in\Omega$. On any current list of $w$ positions the pooled sampler gives signed masses $e_r$ with
$$
 \sum_r |e_r-\mu(r)/w|\le 6\epsilon.
$$
This follows by adding the total variation estimates over types weighted by multiplicity. Applying this on $\Omega$ yields a template $g=\operatorname{sign}(e)$, resolving zero ties arbitrarily. If $\sum|e_r|\ge 0.995$, then $\operatorname{avg}_{r\in\Omega}\mu(r)g(r)\ge0.995-6\epsilon$. The mean distance to $g$ is below $0.003$. Some profile is within $1/100$, and every other slope has distance at least $3/8-1/100$. Thus the compact decoder finds a slope present on more than $9/10$ of this node.

If $\sum|e_r|<0.995$, the initial mean of $|\mu|$ is below $0.995+6\epsilon$. Repeatedly retain the half of the positions having smaller sum of $|e_r|$, resampling on the current list each time. The true average absolute bias rises by at most $6\epsilon$ per halving, by comparing the mass on the two halves. At the last position the bias is less than $0.997$. Read it on the entire node and partition by its sign. Both children have size at most $0.999M$ and are unions of whole types.

When a dominant slope $j_*$ is found, use the shift tests
$$
 F(a,\phi(aj_*))\,\chi(a,j_*)\ne 1
$$
on the normalized profiles. Genuine $j_*$ never fail. Every other slope $j$ fails on exactly half the shifts, by pairing $a$ with $a+\kappa/(j+j_*)$. Find a common shift catching at least a quarter of the remaining wrong items by the same halving scheme, keeping the half with larger estimated failure mass. Here the total error of estimated masses is at most $6\epsilon$ times the **fraction of wrong items**, since genuine items contribute exactly zero. No count of wrong items is needed. Query the resulting shift across the current list, set aside those failing and repeat on those passing. Each test keeps whole types together and removes at least a quarter of the wrong items, so a test with no failures certifies all remaining slopes. Recurse on the union of all set-aside items, of size at most $M/10$. Each level costs $\widetilde O(t)$ and depth is logarithmic. This proves the claimed charged bound.

This proof also applies without any label permutation promise. It does require the stated multiplicity of the normalized profiles, not merely many columns of each slope.


## From the slope list to a sharp shared mask on the reflection layout

On the [identity or single-reflection family](escape.md), even with arbitrary private bases, one can sign the two prescribed flat inputs using just $\widetilde O(t)$ extra scalar work per block once the slopes are known. This removes **all four** product calls of that algorithm at the price of obtaining the slopes. In particular the multiplicity hypothesis on one slice now gives a deterministic charged $\widetilde O(d)$ algorithm for the pair.

Use the same assignment of different $u$ values, the minimum weight rule and both bits of orientation. For each specific $j$, test the chosen label $w$ by reading its two rows in $P_{j,0}, P_{j,1}$ at $a=0$, undoing the public shift. At any specified $x$ use the stored mapping from $j$ to its physical slot at $(0,x)$. If the rows match then $U_j e_w=e_w$, by orthogonality. If some $x$ differs, read that entire private column in both types. Its difference is a nonzero multiple of the reflecting vector by $P_{j,1}=U_j P_{j,0}$. Thus **one failure gives the entire forbidden support**. Rechoose a minimum outside it with the same weights. At most a constant number of length-$n$ reads per field label suffices, including copying the final word with the assigned bit to both sides. The orientation counts, local coefficients and final Walsh signing are unchanged. This step uses no product oracle. It needs no commitment to the Walsh bases used in the [lower examples](slots.md).

## Two restrictions on adaptivity for genuine sign Hadamards

These lower bounds hold even for $P_{j,0}=P_{j,1}$ equal to arbitrary **row-signed Walsh** tables. They leave interactions between columns open.

Fix one $(b,x)$ and two of its physical slots. The union $Q$ of their queried rows can be made to give the same reply function in both slots for slopes $j\ne k$ whenever the following signed bipartite graph is consistent. Put one side for the inner addresses at $j$, one for those at $k$, and for each $r=(a,i,u,z)\in Q$ join $L_j(r)$ to $L_k(r)$ with edge sign $\chi(a,j+k)$. Consistency means its edge signs factor into signs at the endpoints. The endpoint signs can be chosen independently as entries of the private Walsh column $x$ using row sign changes at each slope. Then the two physical columns agree on $Q$, including the common $(-1)^{ib}$. Swapping the slopes in just these two physical slots preserves every probe, including those to every other column. This argument uses the independent permutations allowed for distinct $(b,x)$.

### A single batch needs $\Omega(t m^{3/4})$ probes

Let $q=|Q|$, counting every row at most once. For each $j$ let $E_j$ be the queried rows that share their $L_j$-address with another row of $Q$. By the six-coincidence bound, $\sum_j|E_j|\le12\binom q2$. Choose $j$ with $|E_j|\le6q^2/m$. At most $6\binom{|E_j|}2$ labels $k$ have even one coincident pair on $E_j$. When $q\le m^{3/4}/8$, this quantity is less than $m-1$ at large $m$. Choose another slope $k$ outside that list. The graph is a forest, counting a repeated edge as a two-edge cycle. Indeed every edge of any cycle would belong to $E_j$, while two successive cycle edges must share a $k$-address. A forest permits any signs by propagation. For nonadaptive probes this gives the swap above. Thus at each $(b,x)$ all but at most one physical slot must receive more than $m^{3/4}/16$ probes.

### Isolated adaptive column trees need $\Omega(t\sqrt m)$ probes

Allow an arbitrary separate adaptive tree for each physical column. Its next row and its stopping rule depend only on its own replies and the public input. Permit arbitrary **joint** processing of all resulting transcripts. A probe or stopping decision may use only that column’s previous answers.

Put $L=\lfloor\sqrt m/16\rfloor$. Fix $(b,x)$ and any common provisional sign function $g$ on the rows. Run every local tree of this fiber against $g$. At most one can stop by $L$ probes. Otherwise among the at most $2L$ queried rows of two short trees, at most $6\binom{2L}2<m-1$ slopes have any coincident pair. Choose two other slopes. At either one the touched addresses are distinct, so the private row signs can force exactly $g$ on the union at both slopes. All other private signs may be set arbitrarily. The two short trees take their stated paths and swapping the two slots changes no local transcript, even though the answers outside this fiber may have depended on the chosen private signs.

Take $g$ uniformly random. The sum of the local stopping probabilities by $L$ in this fiber is at most one. Now choose genuine private row signs independently and uniformly, and independent uniform slope permutations. For any one slot, coupling its replies to $g$ is exact through $L$ probes unless two distinct queried rows have the same inner address at its uniformly random slope. The chance of this on the provisional path is at most $6\binom L2/m$. This is a marginal statement per slot and uses no independence between local transcripts. Consequently only a small constant fraction of all slots stop by $L$ in expectation. Some genuine instance costs $\Omega(t\sqrt m)$. Together with the first algorithm this is tight up to logarithms in this restricted probe model.

For instance, if an adaptive strategy uses at most $r$ queries in each physical column, with the probes in a given column following a local tree selected using at most $b$ bits of outside advice, run all $2^b$ trees locally. Joint postprocessing replays the centralized strategy from their answers, even when advice bits are delivered midstream. Thus $2^b r=\Omega(\sqrt m)$ in this model.

Both arguments concern the complete labelling output. They do not show that a sign mask by itself has to reveal the slopes.

## A necessary counting consequence for an unrestricted probe lower bound

Suppose each private order-$n$ family has local log count at most $Lq$ in every ball of $qn$ cells around one member, for all $q\ge1$. Then the entire hidden physical family has local log count $O((L+\log t)r)$ in every ball of $rt$ cells around a member, for every $r\ge1$. Thus the local-count tree in [the local-count theorem](../kh-sprint-2026-12-19/h1/local_tree.md) gives $O(t(L+\log t))$ deterministic adaptive probes for full physical identification, with no arithmetic bound.

Indeed any slot whose slope changes incurs exactly $t/2$ sign disagreements by the orthogonal slope spaces, independently of the private bases. There are at most $u\le2r$ such slots and $\exp(O(r\log t))$ ways to describe them and their new slopes. Write $S$ for the sum of all $2m$ distances of private tables from their respective center tables in fixed presentations. With slopes held in place the physical distance would be $2m S$ by the $m$ copies of each private cell per $b$. Discarding moved slots loses at most $ut$ from this comparison, so $S\le(r+u)n\le3rn$. Each nonzero private distance is at least $n$ by the usual minimum trade argument in [the list argument](lists.md). Round the individual distances in units of $n$ up to whole numbers. Their sum is at most $6r$, their possible lists cost $O(r\log t)$ bits by repeated table indices, and the private choices have total log count at most $6Lr$. The two types can obey any additional joint restrictions, since counting them separately is an upper bound. At smaller radii the physical minimum trade bound applies.

In particular a super-near-linear probe lower bound here would require superpolylogarithmic private local log count per unit of radius along a subsequence. The lower bound for rectangular panels does not establish that counting fact for full Hadamards.

## Small checks

At field size eight, two candidates $j=0,k=1$ give opposite predictions at $a=\kappa,z=0$ from the common entry at $(0,0)$. With three candidates one comparison need not settle all of them. The following script checks the averaging, elimination and projection formulas for 120 slopes. It does not implement the packed or explicit sampler algorithms.

~~~sh
python3 -B - <<'PY'
from itertools import product
from random import Random
rng=Random(118117)
for d,p in [(3,11),(4,19),(5,37),(6,67)]:
    m,s=1<<d,1<<(d-1)
    def mul(x,y):
        r=0
        while x:
            if x&1:r^=y
            x>>=1
            y<<=1
            if y&m:y^=p
        return r
    J=range(m)
    f=[[mul(a,j) for j in J] for a in J]
    assert all(len(set(f[j]))==m for j in range(1,m))
    k=1<<(d//2)
    def chi(a,j):return 1-2*bool(f[a][j]&s)
    def w(a,j):return f[a][j]&(s-1)
    for j in J:
        h=rng.choices((-1,1),k=s)
        def F(a,z):return chi(a,j)*h[z^w(a,j)]
        pool=list(J)
        while len(pool)>=2*s//k:
            scores=[]
            for a,v in product(J,range(k)):
                D=[0]*(s//k)
                for l in pool:
                    t=w(a,l)
                    D[t//k]+=chi(a,l)*F(0,v^(t%k))
                scores.append((sum(u*u for u in D),a,v))
            assert sum(x[0] for x in scores)==len(pool)*m*k
            _,a,v=min(scores)
            new=[l for l in pool if F(a,(w(a,l)//k)*k+v)==chi(a,l)*F(0,v^(w(a,l)%k))]
            assert j in new and 8*len(new)<=7*len(pool)
            pool=new
        while len(pool)>1:
            l,q=pool[:2]
            a=f[l^q].index(s)
            z=w(a,l)
            pool.remove(q if F(a,z)==chi(a,l)*F(0,0) else l)
        assert pool==[j]
    T=list(range(s)) if s<=8 else rng.sample(range(s),8)
    for trial in range(3):
        g={(a,z):rng.choice([-1,1]) for a,z in product(J,T)}
        for j in J[1:]:
            sq=sum(sum(chi(a,j)*g[a,z] for a,z in product(J,T) if w(a,j)^z==u)**2 for u in range(s))
            alt=sum(chi(r,j)*sum(g[a,z]*g[a^r,y] for a in J) for z,y in product(T,T) for r in J if w(r,j)==z^y)
            assert sq==alt
print('120 slopes and projection comparisons passed')
PY
~~~
