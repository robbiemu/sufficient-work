# Two orbits when one moving vector vanishes

Let $p\equiv 3\pmod 4$ be prime. Use the unsigned graph of distinct normalized pairs $(c,z)$ at a single exact history. Write $W=(A,B,C,D,E)$ in omission order $(\infty,0,1,c,z)$. Suppose exactly one moving vector vanishes, so after transposing the two parts
$$
                      W=(0,0,0,0,E),\qquad E\ne 0 .
$$
Then every nonempty subfamily of minimum degree four on **both** sides needs at least **three** full projective orbits of unordered five-sets. Combined with [the two-orbit bound](two_orbits.md), this removes the moving-vector restriction. It does not exclude three or more orbits.

## Reduction to two critical deletions

Use the [transport formula](orbit.md) and the [generic triple bound](refinement.md). At a right vertex $z$ the moving vector is nonzero with unequal absolute entries. One orbit therefore contributes at most two edges, except at an equianharmonic label where the bound is three. The harmonic case has only one deletion class. If two orbits suffice, both must contribute at every occupied right vertex. Each must supply at least four distinct right labels by simplicity and the left degree requirement. At a nonequianharmonic right vertex each must supply exactly two neighbors.

Use $\sigma(t)=(\chi(t),\chi(t-1))$ and call $t$ critical if $\sigma(t)=(-,+)$. Write $R(t)=1/(1-t)$, $I(t)=1/t$, $H(t)=1-t$. The four-point diagonal correction for $\infty,0,1,t$ is four when $t$ is critical, zero otherwise. There are either zero or two nonzero corrections in the five-set, by the [two orientation types](../symmetry.md#two-types-of-orientation-data). The existence of a zero triple gives $p\equiv7\pmod8$, so $p>3$. Equianharmonic labels are critical since $t^3=-1$ and $t-1=t^2$.

Fix an orbit and take one edge as source, with correction vector $d$. If the determinant character $m$ is $+1$, or $d=0$, any image at the same history must keep the deletion index of the unique nonzero moment, namely $z$. Otherwise the source vector before the signed permutation is $W-2d$. It can have just one nonzero entry only if $d_z=4$ and $E=8$. In this last case its sole nonzero entry is at the other critical deletion. Thus the left labels in a given orbit are all critical or all noncritical.

### Noncritical left labels

A noncritical orbit has at most three possible left labels. In fact let $F(c)$ be the restored moment of $\infty,0,1,c$. For a noncritical quartet the ordinary cubic sum is $F$, with
$$
          F(Hc)=-F(c),\qquad F(Ic)=\chi(c)F(c).
$$
These follow by substitution in the sum. The anharmonic class has a representative $c$ of signs $++$ with $F(c)=E$, and precisely $c,Ic,Rc$ have that value. Indeed the six images of a $++$ representative come in two triples of opposite values. The harmonic parameters have zero moment since $I$ fixes $-1$, and are excluded. All maps keeping the deletion index act on the quartet by an anharmonic representative followed or preceded by a Klein map.

If $d\ne 0$ only $m=+1$ is allowed. For each of the three left labels there are at most two edges, since at the chosen $++$ representative the Klein group contains a nonsquare map $u\mapsto c/u$. When changing to that representative, compose with this map if necessary to make the normalizing determinant square. Conjugation carries a nonsquare Klein element to the other representatives. If $d=0$, normalize the source with $c$ of signs $++$ as above. The three right neighbor sets, in the same order as the three left labels, are
$$
 N,\quad I N,\quad R N,\qquad
 N=\{z,c/z,(z-c)/(z-1),c(z-1)/(z-c)\}.
$$
Indeed the four Klein maps give $N$ and all three anchor permutations preserve $E$. A right label used only once in this orbit cannot contribute, since every right label is noncritical and the other orbit can supply at most two edges there.

We check that no one of these three sets can contribute four surviving labels. Assume $|N|=4$. We may choose $z$ of signs $++$ within $N$. To see this, the absence of critical deletions makes the finite tournament transitive, with $0,1,c$ in that order. If $z$ comes before $0$, use $(z-c)/(z-1)$, and if it comes between $0,1$ use $c/z$. Put $P,Q,S$ for the sign classes $++,+-,--$. The action of $I$ swaps $P,Q$, that of $H$ swaps $P,S$, and $R$ cycles $P,S,Q$.

* If $\chi(z-c)=-1$, $N$ consists of two $P$ and two $S$ labels. Each pair has product $c$. The two $P$ labels are absent from $IN\cup RN$. For $IN$ to be covered by the other two sets would require $N\subset IN\cup HN$ since $IR=H$. For $RN$ it would require $N\subset R^{-1}N\cup HN$ since $R^{-1}I=H$. In the former case the $P$ pair must be the $H$ image of the $S$ pair, and in the latter the reverse holds. If $a,b$ form one such pair, $ab=(1-a)(1-b)$ implies $a+b=1$, so $H$ preserves that pair, impossible.
* If $\chi(z-c)=+1$, $N$ consists of two $P$ and two $Q$ labels, with product of all four equal to $c^2$. For $N$ to be covered, its $Q$ pair must be the $I$ image of the $P$ pair. For $IN$ to be covered the reverse holds, by $N\subset IN\cup HN$. Either would give $c^2=1$. For $RN$ the inclusion $N\subset R^{-1}N\cup HN$ misses all $P$ labels.

Consequently every occupied left label from a noncritical orbit needs the other orbit as well. It too would be noncritical, so all occupied left labels would be shared, at most three in total. This is impossible.

## The critical case

Now normalize each orbit with both $c,z$ critical. Indeed the Klein group on $\infty,0,1,c$ acts transitively there and has square determinant throughout when $c$ is critical. It can move the other critical deletion to position $c$, preserving the history. More explicitly the three involutions have determinant characters $\chi(-c),\chi(c-1),\chi(c(1-c))$, all positive. For every square-determinant image keeping the omission of $z$, the sign on $E$ is positive by transport of its correction. The images in this sector are exactly the three simultaneous rotations by $R$ of
$$
            (c,y),\qquad y\in N .
$$
This follows by the Klein group and the six anchor permutations, of which the even three have square determinant. It includes repetitions when a label is equianharmonic. If $E=8$, the nonsquare sector is exactly the same construction from $(Hz,Hc)$, since this swap and reflection preserves $W$ by the two critical corrections. For $E\ne8$ there is no second sector.

Write $[u]=\{u,Ru,R^2u\}$, $c_i=R^ic$, $z_i=R^iz$, and
$$
       \tau=\chi(z-c),\qquad r_i=c_i/z_i,\qquad i\in\mathbb Z/3 .
$$
The critical right edges in the first sector are just $(c_i,z_i)$. The noncritical right labels there are exactly
$$
                       [r_0]\cup[r_1]\cup[r_2] .
$$
Indeed $z_i-c_i$ has constant character $\tau$, since both $1-c_i,1-z_i$ are nonsquares. The three noncritical entries of $N$ have signs $(+,\tau),(\tau,-),(-\tau,-\tau)$ in order. Thus $r_i$ is the unique right neighbor of signs $(+,\tau)$ from the Klein list based at $c_i,z_i$. Rotating these three edges gives all nine noncritical entries with multiplicity. Each noncritical $R$-orbit contains just one label of those signs. Also $\prod_i r_i=1$, since $\prod_i R^iu=-1$. Switching to $(Hz,Hc)$ leaves $\tau$ unchanged and exchanges $r_0,r_1$, fixing $r_2$.

If $[c]=[Hz]$, rotate simultaneously to make $z=Hc$, using $R H=H R^{-1}$. The second sector then adds nothing. The same one-sector description holds if $E\ne8$. In a single sector, $r_i=r_{i+1}$ exactly when $c_i+z_i=1$ by clearing denominators. Unless both $c,z$ are equianharmonic this can happen for at most one index, since two equalities imply a nontrivial rotation fixes $c$ and $z$. Hence at most three noncritical right labels can receive two edges. If a critical right label receives multiple edges or is equianharmonic, $z$ is equianharmonic and the $r_i$ are distinct unless both $c,z$ are equianharmonic. When both are equianharmonic the single left label can supply only one edge at any right label. Thus in all one-sector cases fewer than four right labels can participate, impossible.

We are left with $E=8$ and two distinct left classes $[c],[Hz]$. The $r_i$ are distinct. At every noncritical right label the orbit supplies one edge from each left class. The critical right labels outside the equianharmonic pair have only one edge each and cannot participate. At most one of the left classes is equianharmonic, since $H$ exchanges the two equianharmonic roots. Each nonequianharmonic left label has three noncritical neighbors per orbit, one of each sign class.

If both orbits have an equianharmonic left label it must be the same one, as $F(Hu)=8-F(u)$ on critical labels. At any occupied noncritical right vertex both orbits must then contain the same edge, impossible. Such a vertex exists since there are at least four right vertices. If only one orbit has an equianharmonic left label, all occupied right vertices are noncritical because the other orbit has no equianharmonic right label. Its occupied left labels all need the first orbit too, since three neighbors do not suffice. Both its left classes occur at every occupied right vertex and the first orbit has just one nonequianharmonic class. This too is impossible.

## Comparing the two alignments

Neither orbit has an equianharmonic left label. Again all occupied right vertices are noncritical and each occupied left label receives edges from both orbits. Since every occupied right label sees both left classes of each orbit, their unordered pairs of classes coincide. Switch the two classes by $(c,z)\mapsto(Hz,Hc)$ as needed and rotate simultaneously to put both first labels at $c$. The second orbit has form $(c,R^kz)$. If $k=0$ the orbits coincide. By exchanging the orbits and rotating the indexing if necessary we may take $k=1$.

The sign $\tau$ is the same in both orbits by the [four-row parity law](../arithmetic.md). Indeed $n=p+1\equiv8\pmod{16}$ since $N(0,1,c,z)=(n+8)/16$ is integral. The triple count omitting $z$ is even and the other three are odd. Among $0,1,c,z$ the outdegrees in that order are $(1,2,1,2)$ if $\tau=-1$, otherwise $(1,2,2,1)$. The directed triangle counts through those vertices are $(2,2,1,1)$ in either case. Thus $(n+8)/16\equiv[\tau=-1]\pmod 2$.

Four shared right labels require at least two common $R$-orbits, each of size three. Taking in each the unique representative of signs $(+,\tau)$ gives at least two common entries between
$$
                 \{c_i/z_i\}_i,\qquad \{c_i/z_{i+1}\}_i .
$$
Both triples have product one, so the third agrees as well. An equality $c_i/z_i=c_j/z_{j+1}$ cannot have $j=i$ or $j=i-1$, because each of $[z],[c]$ has size three. Thus $j=i+1$ throughout, so $z_i c_{i+1}=K$ is constant. Substituting $z_i=K/c_{i+1}$ into $z_{i+1}=Rz_i$ gives
$$
                  K(1-u)(u-K)=u
$$
for all three distinct $u=c_{i+1}$. This is impossible for a quadratic with nonzero leading coefficient $-K$.

The minimum degree on both sides is essential to this argument. At $151$ the [one-orbit example](unicycle.md#examples-and-limits) has $E=8$, one equianharmonic left label and 24 edges. Its nine noncritical right labels have degree two. The critical right label 33 has degree three and the three remaining right labels have degree one. None can survive threshold four.

## Why the sign comparison matters

Over $\mathbb F_{199}$ take $(c,z)=(3,146)$ and $(3,129)$, with $R(146)=129$. Assign $W=(0,0,0,0,8)$ **formally** to each, and transport to all 120 normalizations per orbit. These assignments agree at every repeated label on its fixed triple value. Among the resulting formal edges of history $W$, retain the right labels $10,22,60,64,172,180$. The 24 edges have degree four on both sides, with left labels $3,15,54,67,71,99$. Each of two distinct full projective orbits contributes 12 edges. The signs $\tau$ are $-1,+1$, respectively. Only $-1$ is compatible with the parity law since $(200+8)/16=13$.

This is a counterexample to using those transport and label checks alone. The physical four-row counts give 24 different keys, none the required $(25,24,24,24,-1)$. Run [the replay](single_moving_check.py) with Python 3.11 and the standard library, using the existing orbit helpers.
