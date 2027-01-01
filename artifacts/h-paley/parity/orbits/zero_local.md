# One zero moving vector with two local Klein rules

Use the graph and both local assumptions of [the Klein classification](klein.md), including a nonempty selected subfamily at a single unsigned exact history and minimum degree four on both sides. Work over a finite field of order q congruent to 3 modulo 4. Assume exactly one moving vector is zero and transpose if necessary. By the first reduction of [the Klein classification](klein.md), q is 7 modulo 16 and W=(0,0,0,0,8) in omission order infinity, 0, 1, c, z. In particular the characteristic is greater than three. Write F(t) for the restored triple moment on 0,1,t and use the conventions of [the one-vector argument](single_moving.md). A critical label has signs (−,+) relative to 0,1. Write R(t)=1/(1−t), H(t)=1−t, [t]={t,Rt,R²t}. Define τ to be +1 for q congruent to 23 modulo 32, −1 for q congruent to 7 modulo 32.

**Claim.** There are at least three contributing unordered projective orbits. Either there are at least nine occupied left labels and 36 edges or there are exactly six labels on either side, 24 edges and three orbits. If there are exactly three orbits the only edge counts are 24 and 36. For $q\equiv7\bmod16$ the 24-edge case exists if and only if the following field test passes. The left part here and below is the one obtained after transposing to $E=8$.

* There is a critical t with t²+t+2=0 and t' = −1−t distinct from t.
* F(t)=F(t') equals 8 if τ=+1 and 0 if τ=−1.
* F(−t)=F(t²)=F(t'²)=0.

Here and throughout, the theorem concerns existence of a subfamily, with the two local rules imposed on that subfamily. Whether any actual field passes the test remains open. A general exact incidence criterion follows below as well.

## Encode the orbits by triples

At a right vertex the moving vector is nonzero. Its Klein partners are nonsquare involutions, there can be at most two edges from any orbit, and the two local rules force precisely two orbits of two edges each. The involution swaps position z, the unique nonzero slot, with another mark. The transport equation forces its correction d_z=4. Thus c is critical. The right label is noncritical, since the Klein group on a critical quartet has only square determinants.

Start with any selected orbit. The correction calculation gives one other critical deletion. Move it to the c position by a Klein map on the left. This map has square determinant and preserves W. In this normalization both c and z are critical. Write a=c, b=1/z. Since F(1/z)=8−F(z) for critical z, F(a)=F(b)=8. The four-row parity comparison in [the one-vector argument](single_moving.md) gives χ(z−c)=τ at every such normalization. It uses the finite-field parity law and applies to prime powers too.

For indices modulo three put
$$
 a_i=R^i a,\qquad b_i=R^{-i}b,\qquad r_i=a_i b_i,\qquad U=\{r_0,r_1,r_2\}
$$
as a multiset. All r_i have signs (+,τ) and product one. Each noncritical R-class has a unique member with these signs. The full list for this orbit at W after dropping critical right vertices is given by
$$
    (R^j a_i,R^j r_i),\qquad (R^j b_i,R^j r_i)
    \quad(i,j\bmod 3).
$$
To verify this, in the square sector use simultaneous rotations of the critical source (a,1/b) and the four left Klein transformations. The one noncritical right label with signs (+,τ) at the i-th rotated source is r_i. Simultaneous rotations of these three entries exhaust the nine noncritical entries with multiplicity, as in the critical case of [the one-vector argument](single_moving.md). The opposite sector exchanges the two factors. Explicitly the nonsquare right Klein map u ↦ r_i/u interchanges a_i and b_i at r_i, and rotations conjugate this map. To see directly why this keeps the history, the preceding left Klein map u ↦ a_i/u swaps c with 1. Thus the two critical corrections are now at z and 1, and the right Klein map interchanges them. Its determinant is nonsquare. After transport W again has its sole nonzero moment at z, with value 8 since its target correction there is +4. Alternatively the second critical source (Hz,Hc) gives the same entries. This description allows repeated letters. For a direct check of the sector count, the transport formula for square determinant requires keeping the z deletion and the nonsquare formula requires putting the other critical deletion in its place. For each choice the 12 permutations of the appropriate determinant consist of three rotations and four Klein maps.

One can also start from a triple. For ordered x,y,z in U the inverse formulas are
$$
 b=(xy-1)/(y-1),\qquad a=x/b
$$
since y=(b−1)/(b−x). Cycling U rotates the factors in opposite directions, and interchanging y,z exchanges them. These operations preserve the orbit. Thus distinct orbits share at most one representative r. Two distinct shared representatives determine their product inverse and hence all of U.

For a given ordered triple of product one and signs (+,τ), the necessary and sufficient moment tests for the source (a,1/b) above are that a,b be critical with F(a)=F(b)=8 and F(r)=0 on U. Indeed the two critical deletions have moments 8 and 0, and each other deletion has correction zero and is transported to a noncritical right label with representative in U, so its moment vanishes. More explicitly those three deletions are the preimages of c under the three nonidentity left Klein transformations, and R-rotation preserves zero on noncritical labels. This proves sufficiency as well as necessity.

## Which incidences are available

When [a] and [b] are distinct the three representatives are distinct. A repetition between successive r_i means a_i=b_{i+1} after clearing denominators. At a retained right label the two listed incident edges from its orbit must both be taken. Treat them as a pair on the left, joined across [a] and [b]. If both classes have size three, the list on the left is a simple complete bipartite graph before selection. Indeed i+j and −i+j determine i,j modulo three. At a fixed left label all three possible edges are in a single Klein group action. For a fixed representative r_i its three possible pairs form a matching.

If one left class is equianharmonic, the corresponding single letter can use only one of the three Klein groups of neighbors indexed by a rotation of the critical source. More precisely, for a on this side one fixes i+j modulo three. These are precisely its three noncritical neighbors from one Klein orbit, since the source at rotation i+j has critical right label 1/(R^{−i−j}b). The three opposite letters are distinct. The same statement with −i+j fixed holds for equianharmonic b. This also follows by starting instead at the critical source (b,1/a), obtained by swapping the two critical deletions and inverting the coordinate. Both classes cannot be equianharmonic, since H exchanges the two roots and their F values sum to eight. Thus the selected pairs still form a simple bipartite graph, and the pairs for one representative still form a matching.

If [a]=[b], change the ordering in U to take a=b. The multiset is {a²,−1/a,−1/a}. An equianharmonic a gives no usable pair. Otherwise a² has only self-pairs, which cannot supply two distinct edges. The repeated representative −1/a gives a triangle of pairs, joining the two letters other than R^j a at right R^j(−1/a). Here the two sectors agree, and all neighbors at a given left letter are in the same Klein action. Call this a loop. Different loops cannot share a usable right label since −1/a recovers a.

These rules are an exact criterion at arbitrary sizes. Make the distinct triples passing the moment tests, regarding each as an unordered multiset. Select a nonempty family of their available pairs subject to the equianharmonic restriction. Require every used right label to receive pairs from exactly two triples and every used left label to occur in at least four pairs from at most two triples. A right label and either one of its letters determine the other by the displayed product in its rotated frame, so pairs from distinct triples there are disjoint. The construction and its inverse verify both local rules. In particular one orbit supplies at most three incidences at a left letter, so every used left letter occurs in exactly two orbits. With only two orbits the one possible common representative gives at most three right labels, impossible.

## Exactly three orbits

With three orbits available a nonloop can use at most two representatives, since it needs another orbit at each right and any second orbit shares at most one. It thus supplies at most two incidences per active left letter. This bound also holds for a loop. Consequently each orbit has degree exactly two at every active left letter. A loop supplies its full triangle, and an equianharmonic class cannot occur since a subgraph of a star cannot have all degrees two. Each nonloop supplies the whole six-cycle of two different matchings between two three-letter classes. Indeed the matchings are disjoint and perfect and their union is a single cycle.

Each active left class therefore meets exactly two orbits. Counting incidences of classes with orbits gives twice the number of classes equal to three plus the number of nonloops. There is one nonloop or there are three. In the former case its classes each carry one loop, which gives 24 edges. In the latter case the three nonloops form a triangle on three classes, which gives 36 edges.

## Fewer than nine left labels

Let n count occupied left labels. For each contributing orbit let v count its active left letters, t its selected right labels and c an upper bound on the number of those rights from one representative. Then
$$
              \sum v=2n,\qquad \sum t\ge 2n.
$$
The second inequality counts pairs by the degree condition on the left. For a nonloop using k and l letters on the two sides of its pair list, t≤kl, c=min(k,l). Both k,l are at most three. A loop on two letters has t=c=1. A loop on three letters has t≤3,c=3. Thus the possible upper bounds (v,c,max t) are
$$
 (2,1,1),(3,1,2),(3,3,3),(4,2,4),(5,2,6),(6,3,9).
$$
Denote the third type by L and the others by v. Since two orbits share at most one representative and two loops share none, a further upper bound on t for each orbit is the sum of min(c,c') over the other orbits, omitting L-L pairs. A two-letter loop is included in type 2, so this relaxation still counts some impossible pairs. This allows a representative to be shared by more than two orbits at different rotations.

For n≤8 try multisets of three to eight types with even sum of v at most 16. Keep those whose sum of the smaller of the two t bounds is at least the sum of v. The short [type enumeration](small_types.py) replays the full calculation. The surviving strings and amount of excess in that comparison are

| Zero | One | Two |
|---|---|---|
| LL6, 444, 2LL6, LL44, 4444, 22LL6, 2LLL5 | L445 | LL46, LL55 |

For a type 4 attaining t=4 its graph is a complete two-by-two and uses all three representatives. Indeed the representative index in the full three-by-three graph is half the difference of the letter indices, and differences of two two-element subsets modulo three exhaust the group. This excludes 444. For 4444 each orbit must share a different representative with each of the other three. Label the edges of the complete graph on four vertices with these representatives. The product at every vertex is one, so opposite edge labels have equal squares, hence agree since all are squares and −1 is nonsquare. This would give all four triples identical.

In L445 some 4 must attain its maximum, hence meets all three other orbits at different representatives. The loop can meet only that 4, since meeting any other orbit at its sole representative would contradict those different intersections. The loop then supplies at most two rights. Both 4s would need their maxima, impossible.

In LL44 both loops need three rights each, forcing each to meet both other orbits. That gives two common representatives between the latter. In 2LLL5 all loops likewise need three rights and must meet both the 2 and the 5. In LL55 at least one loop can meet at most one of the two 5s for the same reason, so it supplies at most two rights. The 5 it misses can meet only the other loop and the other 5, hence supplies at most four. The total is then at most 2+3+4+6=15, short of 16.

In every string containing two Ls and a 6, the 6 covers two full three-letter classes. Both loops must use those classes since a new one would give nine letters. They use different classes since every letter occurs in only two orbits. This fills all six letters. The extra orbits in 2LL6, LL46 and 22LL6 cannot alone support a new letter at degree four. Only LL6 remains, with n=6, t values 3,3,6 and exactly 24 edges.

## The small exception

In this paragraph t denotes a field label. Name the two loop parameters a and h, so the shared representatives are x=−1/a and y=−1/h. At x the 6 uses a and some b, since the loop uses the other two letters of [a]. Thus b=−1/a². At y the 6 uses h and R^d a with h=R^{−d}b, d=±1, and R^d a=−1/h².

For d=1 this gives h=1+a² and
$$
           (a^2-a+1)(a^2+a+2)=0.
$$
For d=−1 it gives h=a²/(1+a²) and
$$
           (a^2-a+1)(2a^2+a+1)=0.
$$
The equianharmonic factor is excluded. In the first case put t=a and in the second t=1/a. Then t²+t+2=0 with conjugate t'=−1−t. We have (a,h)=(t,t') or (1/t,1/t') respectively. Since χ(2)=1 at q congruent to 7 modulo 8, t(t+1)=−2 and t is critical, χ(t+1)=+1. Thus χ(x−1)=+1 in the first case and −1 in the second. These are exactly the two prescribed values of τ.

The triples are {x,x,a²}, {y,y,h²}, {x,y,1/(xy)}. The third representative in the last triple is 2 or 1/2 respectively and has F=0 by the harmonic identity. The x,y are anharmonic transforms of −t. Vanishing of the noncritical moments is therefore exactly the three zero tests stated above. On critical labels inversion carries F to 8−F, giving the remaining tests.

Conversely, critical t with those tests gives critical t' since t'=−1−t and t'−1=t². Their rotation classes are regular and distinct. An equianharmonic t or t' would satisfy u²−u+1=u²+u+2=0, forcing characteristic seven. Indeed equality of t' with t,Rt,R²t forces characteristic seven by substitution, and in characteristic seven the two roots coincide. Inverting both letters when prescribed preserves distinctness of the classes. Use the same a,h,b and x,y as above. The equations reverse, so b and a have the required critical moments. Each triple has signs (+,τ) throughout by the rotated critical formula, since χ(x−1)=χ(y−1)=τ. Thus all three pass the moment tests. At every rotation of x or y use its loop and the corresponding pair from the 6. Each loop vertex is incident twice in the loop and twice in the 6. The pairs at each right are disjoint since the 6 uses the missing letter of the corresponding loop. This realizes all 24 edges.

## Limits of geometry alone

At q=599 take t=129 and t'=469. The triples {65,65,468}, {235,235,128}, {65,235,2} meet the geometric and sign conditions. Assign W formally at (482,118),(567,33),(129,131). On all 360 normalizations, giving 240 distinct ordered pairs, transport is consistent on repeated labels and pairs and the four-row parity law holds. Retain W at the rotations of 65 and 235. This gives 24 edges in three orbits, degrees four on both sides and both Klein rules. The actual keys take 18 values with zero target hits. The five F values in test order are 8,40,−32,−32,32. For the other sign of τ, q=71 with t=31 gives 24 formal edges too, with actual F values 8,−8,−8,0,0 and again zero target hits.

A second example with no loops at q=71 uses sources (26,7),(33,59),(31,21) and triples {24,40,48},{15,24,57},{15,48,64}. Retain W at the rotations of 15,24,48. All 360 ordered pairs are distinct, all pass parity with consistent fixed labels, and the selected 36 edges meet both Klein rules. Actual keys take 30 values and miss the target throughout.

Run `python3 -B small_types.py` for the bound. In this directory run [the formal tests](formal_cases.py) with `python3 -B formal_cases.py`. This uses the existing boundary and Klein helpers. Run `python3 -B physical.py` for [the direct check](physical.py) to compare the three-representative criterion directly with physical histories at 71,151,199,599. It checks 306,1406,2450,22350 ordered critical sources respectively and finds 0,9,3,3 hits. In every resulting orbit it compares the complete noncritical-right incidence list against the physical history and canonical orbit, including the nine-neighbor equianharmonic example at 151. No claim is made about the existence of actual families. [The next calculation](../roots.md) tests the simultaneous conditions over primes.
