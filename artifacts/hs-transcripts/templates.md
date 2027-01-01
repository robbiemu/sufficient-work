# What an expensive mask would force locally

In the [HS problem](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) each probe reveals one sign of an unknown order-$d$ Hadamard $B$. All setup probes count. This note allows arbitrary computation, including enumeration of decision trees. The normalized transform is $B/\sqrt d$. For a fixed bank $X$ of $m\ge1$ vectors write
$$
 D_X(F)=\min_{s\in\{\pm1\}^d}\max_{B\in F,\ p,\ i:x_i\ne0}
 \left|\sum_j B_{pj}s_j x_{ij}/\|x_i\|_2\right|,
 \qquad \lambda=\sqrt{2\ln(4md)}.
$$
An empty maximum is zero. A leaf must pass $D_X(F)\le\lambda$ for **all** completions $F$ of its transcript under the promise. Let $Q(F)$ be optimal deterministic worst-case depth for this task, with $Q(\varnothing)=0$. Each singleton has depth zero by the independent-sign tail bound $2e^{-\lambda^2/2}=1/(2md)$ and a union bound. This argument works for all orders.

The principal implication below is for **any** family of raw Hadamards. If $Q(F)=Q>0$, some $W\subseteq F$ of Hamming diameter $rd$ satisfies
$$
 Q(W)>Q/2,\qquad \ln |W|\ge c\,Qr/d. \tag{1}
$$
Every member of $W$ participates in a minimal obstruction to that depth. Moreover, when $Q/d$ beats every polylogarithm, exponentially many distinct signed-permutation classes are needed in this same $W$. Even covering $W$ by [hidden row catalogues](#hidden-row-catalogues-with-arbitrary-exceptional-rows) of quasipolynomial size, allowing polylogarithmically many arbitrary exceptional rows, takes $\exp(\Omega(Qr/d))$ catalogues. The conclusions are necessary conditions. No such hard family has been exhibited here.

## Audit of the supplied deduction

ChatGPT 6.3 Pro's assessment of PR 23, §5 lines 220–233, supplied by robbiemu, has SHA-256
<code>8511ffc54b4e398fabcdec0dc9457f7c043dfe2294df6653e06e95da19d41d8d</code>.
Its $O(d\log^2(2d))$ deterministic adaptive **identification** claim for one known template with independent signed permutations of both axes holds. At revision <code>873c15e</code> the [single-orbit encoding](../kh-sprint-2026-12-19/h1/hidden-tree.md#related-observation-for-single-equivalence-classes) already gives its local count, using a second sample on the opposite axis. The [December 19 review](../../records/16d79d99-4351-4351-af00-118788deff63.md) covers this encoding. Applying the [December 20 local-count theorem](../kh-sprint-2026-12-19/h1/local_tree.md) ([review](../../records/f109c268-b325-4666-9a3f-39aa25cdb00d.md)) removes the extra logarithm in the older greedy tree. The assessment uses the simpler final row decoder below.

* For two distinct sign Hadamards, $E=(A-B)/2=-AE^\top B/d$ implies $|\operatorname{supp} E|\ge d$ by bounding any nonzero entry. Balls of radius $rd$ centered at members are singletons for $r<1$.
* In $k$ independent uniform physical rows, two distinct columns coincide up to sign with probability $2^{1-k}$. Union over pairs for sufficiently large $k=O(\log(2d))$ and Markov on at most $kr$ expected sample discrepancies give a simultaneous good sample. The discrepancy list must specify **sample slots** when a row repeats. Corrected observations and the corresponding signed source rows distinguish every signed source column, including its orientation. Once columns are known, list all rows with actual error at least $d/4$ and their signed labels. There are at most $4r$. A high-error row could be close to the **wrong** source, so exceptions are chosen by the encoder from actual errors.
* Any one presentation of $B$ suffices. A global reversal on both axes and other automorphisms may change the description while leaving the decoded physical table identical. Counting descriptions gives the stated upper bound. Allowing a hidden transpose costs one further bit for the union of the two orbits.
* Within a ball meeting many orbits one may center each part at a member and double its radius. At the next adaptive stage the center can change, since the count is uniform over centers. Thus a uniform $O(r\,\mathrm{polylog}(2d))$ upper bound on the log number of classes meeting each ball suffices for near-linear identification probes. This last implication and its contrapositive in the assessment hold with unrestricted computation.

The marked [Paley search](../../docs/hadamard-parity.md) still needs a bound on work for the competing prefixes. These counting arguments do not supply it.

## A sharper count inside one orbit

Write $L=\ln(2d)$. For any fixed sign center $A$, even a nonorthogonal one, the log number of labelled members of one signed orbit in its nonempty $rd$-ball satisfies
$$
 \ln |F\cap B(A,rd)|=O(L^2+rL). \tag{2}
$$
Here $B(A,rd)$ denotes a Hamming ball. We encode whole column exceptions instead of individual discrepancies.

Take $t=\lceil256L\rceil$ independent uniform physical rows of the target, with replacement. All $2d$ signed source columns on the corresponding signed source rows can simultaneously be made pairwise distant by at least $t/4$, with at most $4tr$ sample discrepancies from $A$. Indeed, opposite signs of a single column always differ. Other pair distances are binomial with mean $t/2$, so the failure probability is at most $\binom{2d}{2}e^{-t/8}$ by Hoeffding. The discrepancy failure probability is at most $1/4$ by Markov, or zero for $r=0$.

Send the physical indices and signed source row labels, costing $O(L^2)$ bits. Send positions and signed source labels of every physical column having at least $t/8$ sample errors. At most $32r$ columns qualify. Every other column has a unique signed signature at distance strictly below $t/8$ from its sampled center column. This determines the column action. The $d/4$ row decoder in the audit costs $O(1+rL)$ more bits. This proves (2). Sampling proves a count and requires no probes of the unknown input by the learner.

Even the simple dyadic tree now costs $O(dL^2)$ probes. Start with diameter at most $rd$ for $r=d,d/2,d/4,\ldots$ while $r\ge1$. At each stage $O((d/r)(L^2+rL))$ uniform draws hit every surviving pair at distance above $rd/2$ with positive probability by (2) and a union bound. Find such a list by enumeration and use one batch. Sum the geometric $1/r$ terms and the $O(L)$ constant-in-$r$ terms. Stop below diameter $d$.

**Sharpness of the count.** Take $d=2^n$ and switch the rectangle $U\times U^\perp$ in Walsh, for $U$ the graph of a linear map from $\lfloor n/2\rfloor$ bits to the remaining bits. Opposite-side row products sum to zero on $U^\perp$, so each switch is Hadamard. Linear changes on rows with inverse transpose on columns preserve Walsh and take any such subspace to any other. These $2^{\lfloor n/2\rfloor\lceil n/2\rceil}$ distinct tables lie in **one** orbit, within $2d$ of any of them. Also, permuting $k=\min(d,\lfloor 2r\rfloor)$ selected rows of one of them moves at most $kd/2$ cells. Using all possible supports of $k$ moved rows and derangements on them gives $\exp(\Omega(rL))$ choices for $2\le r\le d$ and large $d$. Taking the larger count matches (2) in this range. At order 16 the 16 graph switches differ from the zero-map switch in 0, 24 or 30 cells, with multiplicities 1, 9 and 6. A difference of maps of rank $a$ gives overlap $16/4^a$ of their rectangles and distance $32(1-4^{-a})$.

## Hidden row catalogues with arbitrary exceptional rows

Fix a catalogue of $M\ge1$ sign vectors of length $d$. A member may take any $d$ rows, of which all but at most $h$ are in the catalogue, and then use arbitrary signed permutations on both axes and optionally transpose. Exceptional rows are arbitrary subject to the full Hadamard equations. Their positions and all coordinate maps are hidden and can vary by table. Put $\ell=\ln(4dM)$ and $H=\max(1,h)$. In any radius-$rd$ ball centered at a sign Hadamard, for $1\le r\le d$, the log count is
$$
 O\big(r(\ell^2+h\ell)\big). \tag{3}
$$
The [local-count theorem](../kh-sprint-2026-12-19/h1/local_tree.md) then gives $O(d(\ell^2+h\ell))$ adaptive probes for exact identification. Row-specific catalogues can be pooled. A class allowing $k$ further arbitrary common column positions can use the catalogue expanded by all edits on up to $k$ positions, increasing $\ell$ by $O(k\log(2d))$.

**Reveal the frame in the encoding.** Transpose both target and center if indicated. For $h>d/8$ the elementary Hamming count $O(rd\log(2d))$ in the logarithm suffices. Otherwise repeat the signature proof of (2), drawing from the nonexceptional physical rows. Distinct nonantipodal signed columns differ on a fraction at least $(d/2-h)/(d-h)\ge3/7$ of these rows. With $t=\lceil256L\rceil$ the union bound $\binom{2d}{2}e^{-2t(3/7-1/4)^2}$ still leaves room for Markov. At most $8tr$ discrepancies suffice since their expectation is at most $trd/(d-h)$. Send sampled physical indices, signed catalogue labels, and the $O(r)$ exceptional column positions and their signed source labels as before. Also send the exceptional **row** index set $E$ with $|E|\le h$. This costs $O(L\ell+(r+h)L)$ bits. We now have a fixed dictionary of at most $2M$ possibilities at each regular physical row. No separation of these possible rows is assumed.

**Recover the regular rows.** The [catalogue proof](../kh-sprint-2026-12-19/h1/row-catalogues.md) ([review](../../records/4cb19936-64c0-4c55-9da9-35f6972e69d8.md)) sampled from every row. Here we sample only regular rows and change the threshold for sending large changes. For target $B$ define
$$
 \rho_j=\operatorname{dist}(B_j,A_j)/d,\qquad
 P=(A-B)A^\top/(2d).
$$
Then $\sum\rho_j\le r$, $|P_{ji}|\le\min(\rho_i,\rho_j)$ by $P=B(B-A)^\top/(2d)$, and $\sum_j P_{ji}^2=\rho_i$ since $I-2P$ is orthogonal. Send every regular row with $\rho_i\ge1/(8H)$ by index and catalogue label. There are at most $8Hr$. For each lighter regular row the missing energy is
$$
 \sum_{j\in E}P_{ji}^2\le h\rho_i^2\le\rho_i/8.
$$

Take independent Poisson counts $N_j$ of mean $s\rho_j$ on regular indices, $s=256\ell$. Send the sampled indices and labels with repetitions. For light regular $i$ use the estimate
$$
 u_i=s^{-1}\sum_{j\notin E,\ \rho_j>0}N_j P_{ji}^2/\rho_j.
$$
For the sent heavy rows set $u_i=\rho_i$. With positive probability the following three conditions hold together.

1. Every regular $i$ has $\rho_i/2\le u_i\le3\rho_i/2$. When $\rho_i>0$ is light, $s u_i/\rho_i$ is a sum of the Poisson counts with multipliers $a_j=P_{ji}^2/(\rho_i\rho_j)\in[0,1]$ and mean in $[7s/8,s]$. Its exponential moment at $z$ is at most $\exp((e^z-1)s\sum_{j\notin E}\rho_j a_j)$ by convexity, using zero for omitted terms. Taking $z=\ln(3/2)$ and $-\ln(3/2)$ bounds each failure probability by $e^{-s/16}$. Zero fractions are exact.
2. For every regular $i$ and candidate row $b$, the set $J(i,b)=\{j\notin E:j\ne i,\ \langle B_j,b\rangle\ne0\}$ is hit if $\sum_{j\in J(i,b)}\rho_j\ge1/8$. A particular miss has probability at most $e^{-s/8}$, over at most $2dM$ tests.
3. The total number of samples is at most $4sr$ by Markov with failure probability at most $1/4$. Adding the previous failure bounds gives a sum below one.

At an unsent regular row $i$, require a candidate $b$ to be within distance strictly below $d/(8H)$ of $A_i$, orthogonal to each sampled row, and to satisfy $|\langle A_j,b\rangle|/d\le4u_j$ for every other regular $j$. The true row passes by orthogonality and the $2\rho_j$ bound on the change of a normalized inner product.

For a surviving false row put $v=(B_i-b)/2$, $\sigma=\operatorname{dist}(B_i,b)/d$ and $c_j=\langle B_j,v\rangle/d$. Then $0<\sigma<1/(4H)$, $\sum_j c_j^2=\sigma$, $c_i=\sigma$ and $|c_j|\le\sigma$. The loss to $i$ itself and to the unknown rows together is at most $(h+1)\sigma^2<\sigma/2$. Every other nonzero coefficient has $j\in J(i,b)$ and
$$
 |c_j|=|\langle B_j,b\rangle|/(2d)\le 2u_j+\rho_j\le4\rho_j.
$$
So $\sigma/2<4\sigma\sum_{j\in J(i,b)}\rho_j$. A sampled witness rejects $b$. This proves unique recovery of the regular rows. Their lists cost $O(r(\ell^2+h\ell))$ bits including indices, repetition and termination.

**Complete the exceptional rows.** For each fixed regular part choose one completion in the original ball. All others are within $\min(2r,h)d$ of it and agree off the $hd$ cells in $E$ times the column set, enlarging $E$ to size $h$ if needed. For $h>0$, the [cofactor count](../kh-sprint-2026-12-19/h1/cofactors.md) ([review](../../records/d44b568e-a4dc-4c99-aba3-54d9a8e61174.md)) bounds the log multiplicity by $O(b^2\ln^2(2h/b))=O(rh)$ with $b=\min(2r,h)$, since $x\ln^2(2/x)$ is bounded on $(0,1]$. With $h=0$ the table is complete. This proves (3) without any global enumeration conjecture.

## A catalogue can contain exponentially many inequivalent templates

Let $N=2^n\ge4$, $d=8N$, with $a,u$ binary $n$-vectors and $j,v$ binary triples. Take
$$
 B[(a,j),(u,v)]=(-1)^{a\cdot u+j\cdot\pi_a(v)}.
$$
These are Hadamards by summing first over $u$ for different $a$ and over $v$ at equal $a$. At three specified $a$ use respectively the identity and the transpositions $(0,e_1),(0,e_2)$. Independently at each other $a$ choose the identity or $(0,e_1)$. All rows lie in the same catalogue of $256N$ functions $(-1)^{a\cdot u}w(v)$ with $w$ arbitrary. This is also an instance of the [grid theorem](../kh-sprint-2026-12-19/h1/grids.md).

To count equivalence classes, group ordered pairs of columns by their coordinatewise product up to overall sign. Such a product is specified uniquely by $u+u'$ and the vector of sums $(\pi_a(v)+\pi_a(v'))_a$. At $j=0$ the first label is visible, then the other labels are visible as characters of $j$. The products with $v=v'$ have multiplicity $8N=d$. For $v\ne v'$ the identity anchor leaves four unordered pairs for a given nonzero sum $z$. Choose an anchor swapping zero with $e_i\ne z$. It changes the sum for the pair $\{0,z\}$ and leaves unchanged a pair avoiding $0,e_i$. Thus at most three unordered pairs share the entire vector, giving multiplicity at most $6N<d$.

The multiplicity-$d$ products identify the column groups indexed by $v$ and, up to signs, all characters of $a$ on the physical rows. Rows equal on these products form the groups indexed by $a$. An equivalence permutes the $v$ groups by some $\sigma$ and acts affinely on $a$, since each target coordinate character pulls back to a signed character. Within one row group the product of four columns is constant there exactly when their four $\pi_a(v)$ sum to zero. This test is preserved under both signed actions. The quartet $\{0,e_2,e_3,e_2+e_3\}$ distinguishes the two available choices. Hence for a fixed source table, affine map and $\sigma$, at most one target assignment is possible, by pulling that target quartet back to the source in each group. Even allowing transpose leaves at least
$$
 2^{N-3}/(2\cdot8!\cdot2^{n^2+n})=\exp(\Omega(d))
$$
classes. Counting templates one by one can therefore obscure the small common catalogue.

## A local count restricted to consequential ambiguity

The next argument applies to any finite family $F$ of distinct strings with a relation as output task and every singleton solvable without queries. Use fractional Hamming distance $p$. For an integer $q\ge0$, let $C_q(G)$ be the union of all inclusion-minimal subsets $J\subseteq G$ with $Q(J)>q$. Call $W$ active if $W=C_q(W)\ne\varnothing$. Three facts follow by finiteness and monotonicity of the depth.

1. $C_q(G)$ is empty exactly when $Q(G)\le q$.
2. $C_q$ is monotone and idempotent. Minimality of any particular $J$ depends only on $J$ and its subsets. Hence a member outside $C_q(G)$ can never become active on a later transcript.
3. Each member of an active set is also in a minimal zero-query obstruction there. Otherwise adding that member to a tree for the rest could never spoil feasibility at a leaf, even one previously empty. This would contradict minimality in its own $J$.

In fact **pruning preserves the entire optimal depth** whenever $Q(G)>q$. Let $D=Q(C_q(G))>q$. Truncate an optimal tree for the core at depth $D-q$, keeping earlier leaves and allowing branches with no core inputs. At any terminal full-family residual $H$, its core lies in the residual core family of depth at most $q$. Hence $C_q(H)$ is empty, so $Q(H)\le q$. Finish using a tree for $H$. This gives $Q(G)\le D$, with the other inequality by restriction. Finding the core can be as difficult as solving the original problem.

For the mask relation, the zero-query obstructions are exactly the inclusion-minimal subfamilies with $D_X>\lambda$. Define
$$
 A_q=\max_{W\text{ active in }F}\frac{\ln|W|}{\operatorname{diam}_p W},
$$
with empty maximum zero. Then
$$
 Q(F)\le q+O(A_q). \tag{4}
$$

Here are the changes to the [local-count sampler](../kh-sprint-2026-12-19/h1/local_tree.md). They matter because ordinary local balls may contain many irrelevant points. If $A_q=0$ stop immediately. Otherwise use its notation with $A=2A_q$, minimum **active diameter** $\delta$ and $r_t=2^{-t}$ down to $r_T\ge\delta>r_{T+1}$. Then $Ar_T\ge\ln2$. The active part of any ball of fractional radius $u$ has log count at most $Au$ when nonempty, since its diameter is at most $2u$.

At stage $t$ maintain the full consistent family $F_t$ and use $G_t=C_q(F_t)$ for the sampler. If $G_t$ is empty, solve the **full** family $F_t$ with at most $q$ more probes. This handles paths where the supplied table never belonged to $G_t$. Otherwise $G_t$ has diameter at most $r_t$ by induction and $\ln|G_t|\le Ar_t$. Future active families are nested inside it.

At sampler level $j$ take exactly the sequences of the original proof with the following extra restrictions. For a pair $(x_i,y_i)$ with deadline $t_i$, require
$$
 y_i\in C_q\big(G_j\cap B_p(x_i,r_{t_i})\big),\qquad
 x_{i+1}\in C_q\big(G_j\cap B_p(y_i,r_{t_i})\big)
$$
when the respective entries exist. For fixed deadlines the number is still bounded by $\exp(Ar_j+2A\sum_i r_{t_i})$ by choosing $x_1$ first and using the ball bound thereafter. These restrictions are fixed when level $j$ is initialized. Thus the original initial weights, deterministic query choice by conditional expectation and bounds on unhit sequences apply unchanged.

To check that no required sequence was removed, freeze the layers at each stage $t$ as in that proof. Promote a block at level $j<t$ only using a pair from $G_t$, with deadline $t-1$. The whole active $G_t$ lies in both radius-$r_{t-1}$ balls and in $G_j$, and every later recorded point is in $G_t$. Monotonicity and idempotence imply both restrictions. Every promoted position had been presented by its deadline and the pair survived all probes through then. For the sampler parameters $\gamma_j=1/(32(j+1)^2)$ and $\eta_j=\gamma_j/100$, the promoted fraction $z$ therefore again obeys
$$
 z\le\eta_j(r_j+2z/\gamma_j)\le\eta_j r_j+0.02z.
$$
The additional union sample in the same batch counts only pairs from $G_t$. As before it leaves diameter on the newly promoted positions at most $r_t/4$, and the residual layers add at most $r_t\sum_{j<t}\gamma_j$. This bounds the diameter of $G_{t+1}$ by $r_t/2$ even if the next answers remove **all** current active points. The same geometric sum of sampler and union-list costs is $O(A)$, with $T+1=O(1/\delta)=O(A)$. Below $\delta$ no active set remains. This proves (4). The $q$ final probes may have their own rounds. For $q=0$ the preliminary stage count is $O(\log(2d))$ on sign Hadamards.

## Consequences for the mask and the number of templates

Apply (4) with $q=\lfloor Q/2\rfloor$ and choose an active maximizer $W$. Its fractional diameter $r/d$ is at least $1/d$. This proves (1). For a nontrivial transcript the same theorem holds with its **entire** consistent family as $F$. The subfamily $W$ is a promise one could reveal to the learner while retaining high depth. It need not itself be the full family of any transcript.

Let $N_{M,h}(W)$ be the least number of catalogues of the kind in (3) covering $W$, with value $+\infty$ if no cover exists. Take a center in $W$, and apply (3) separately to each piece. For this same $W$ and every $M,h$,
$$
 \ln N_{M,h}(W)\ \ge\ \ln|W|-O\big(r(\ell^2+h\ell)\big). \tag{5}
$$
For $M=d,\ h=0$ each nonempty catalogue class is one orbit including optional transpose, before intersection with $W$, since $d$ orthogonal rows require $d$ distinct catalogue rows up to sign. More generally (5) forces $\ln N_{M,h}(W)=\Omega(Qr/d)$ whenever $\ell^2+h\ell=o(Q/d)$. This also applies with $h$ growing faster than polylogarithmically if $Q/d$ is sufficiently large.

For a numerical scale take $z=Q/d$. The unconditional [cofactor estimate](../kh-sprint-2026-12-19/h1/cofactors.md) with all cells available gives $z\le C r\ln^2(2d/r)$ by (1). Since $x\ln^2(2/x)=O(\sqrt x)$ on $(0,1]$, first $z=O(\sqrt{rd})$, then $\ln(2d/r)=O(\ln(2+d/z))$. Thus
$$
 r=\Omega\big(z/\ln^2(2+d/z)\big),\qquad
 \ln|W|=\Omega\big(z^2/\ln^2(2+d/z)\big).
$$
Under the stated small-catalogue condition the second bound holds for $\ln N_{M,h}(W)$ too.

Conversely, if the log number of orbits represented anywhere is $b$, exact identification costs
$$
 O\left(d\left[L^2+\sqrt b\,\ln(2+d/\sqrt b)\right]\right),
$$
interpreting the second term as zero at $b=0$. Indeed the local log count divided by $r$ is at most $O(L^2)+O(\min\{b/r,r\ln^2(2d/r)\})$. Put $g=\ln(2+d/\sqrt b)$. Above $r=\sqrt b/g$ use $b/r$. Below it set $u=rg/\sqrt b<1$ and use $u(g+\ln(1/u))^2=O(g^2)$. Apply the ordinary local-count tree. If the minimum distance between different orbits is $sd$, the second term can also be replaced by $b/s$, since a member-centered ball of radius below $sd$ meets just its own class.

**Boundary checks.** All $2^d$ row sign changes of one table give exactly the same physical rows up to sign. Their mask depth is zero, even though exact identification needs $d$ probes. Conversely the [sparse Walsh switches](../kh-sprint-2026-12-19/h1/majority.md) have no common mask and are at minimum distance from Walsh. Reading the active columns there already suffices. Neither disagreement nor failure of a common mask proves high depth. The [prescribed-half lower bound](../h-geometry/half.md) gives $\Omega(d\log^{3/2}d)$ probes, below the single-orbit ceiling. The [exact integer product implication](../h-geometry/amplification.md) offers another route to a negative result. The same active-family proof applies to integer products by changing the leaf relation to equality of the required output throughout the surviving family.

**Next test.** In the product route, take the actual residual family after an adaptive transcript, and bound how many row catalogues up to hidden signed coordinates cover all minimal obstructions to a fixed residual depth. A small bound in every ball rules out that proposed lower bound by (3) and (4). A large bound still needs a probe adversary that preserves the depth under both row and column queries. For unrestricted HS the gap includes computing informative probes and a passing mask in charged near-linear time.
