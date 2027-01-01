# Recovering the grid even when errors come from arbitrarily many groups

Use the setting and arithmetic of [the grid note](grid.md). In the square grid of order $d=t^2$ the physical signs are
$$
 M[(y,a),(b,j)]=P_y[a,b]Q_b[y,j]
$$
up to arbitrary signs and permutations of the physical axes. All factors are arbitrary sign Hadamards of dyadic order $t$.

**Claim.** Given $t$ distinct physical row positions $T$, at least $7t/8$ from one unknown row group, one can recover both partitions deterministically in $\widetilde O(d)$ sign probes and charged exact-real work. Erroneous positions can come from arbitrarily many other groups. The same holds by transposition. A [sharper threshold](quarter.md) permits an error fraction approaching one quarter. This gives peak one for a single flat unit input by copying the block representatives of [the grid recovery theorem](../h-geometry/blocks.md). It still requires a noisy hint, and makes no claim for unrestricted HS.

Write $G$ for the genuine positions of $T$ and $E=T\setminus G$. Two columns of the same block have projective distance at most $t/8$ on $T$, taking the smaller of the two Hamming distances up to sign. In one orientation they agree off the **common** set $E$. Different blocks have projective distance at least $3t/8$, by column orthogonality in $P_{y_0}$ on the genuine group $y_0$ before deleting at most $t/8$ rows. In particular fully read columns on $T$ can be grouped exactly. We call such a column a template and use one per represented block in each dictionary.

The main difficulty is to build a dictionary when the short tests for a matching block can miss genuine copies. We will allow a small fraction of classification errors in any one round, aggregated over many different dictionary queries. To keep those errors from determining the next template, we **halve the candidate list repeatedly**, testing again at the new size. A round at size $n$ per list spends $\widetilde O(t/n)$ per tested column. This change of scale is important even at $n\ll t$.

Use $L=\lceil\log_2(2d)\rceil$ and $\delta=1/(2^{16}L^2)$. Here and below one can round auxiliary accuracy parameters down dyadically within a factor of two.

## Charged operations for batched tests

We use a one-axis specialization of [the packed powers lemma](../kh-sprint-2026-12-19/h1/powers.md). For $a$ sign strings $x_i$ and $b$ strings $z_s$ over $\{0,\pm1\}$ of length $u$, compute
$$
 \sum_{s=1}^b F(\langle x_i,z_s\rangle)\qquad(1\le i\le a)
$$
for a common polynomial of polylogarithmic degree, in $\widetilde O((a+b)u)$ arithmetic. The dimensions are polynomially bounded in $d$. To see the rectangular accounting, keep only the transform on the $i$ axis, padded to a power of two $M<2a$, and use the other axis of length one. For a monomial of degree $k\ge1$ transform each of the $u$ vectors of signs on this first axis and encode its Fourier coefficients in a register $X_j$ as in that lemma. Form
$$
 \sum_s\Big(\sum_{j=1}^u z_s(j)X_j\Big)^k .
$$
This takes $O(b(u+k))$ operations after the forward transforms. The linear convolution now has at most $k(M-1)+1$ coefficients. The same signed decoding, cyclic folding and inverse transform give the requested sums. In the lemma's error and bit bounds one can take its dimension bound to be $\max(2,a,b,u)$, its list count $b$, and its magnitude bound one. Only $u$ forward transforms of length $M$ and one backward transform are needed. The constant monomial just counts strings. This charges both integer setup and unpacking. No floor or unit-cost digit extraction is used. Our dimensions $a,b$ are at most $t$, so these registers take $\widetilde O(t)$ bits. The dictionary Gram test in [the grid note](grid.md) also uses registers of $\widetilde O(d)$ bits. These are arithmetic bounds only.

We also use the grid note's explicit small-bias lists and one-sided dispersers. For any function $f$ valued in $[0,1]$ on a dyadic binary cube, let $A$ be a list of bias $\theta$. At all but a $\theta^2/\rho^2$ fraction of centers $v$, the average of $f(v\oplus a)$ over $a\in A$ differs from the global mean by at most $\rho$. Indeed the centered convolution has mean square at most $\theta^2$ by Parseval. We use only inverse-polylogarithmic biases.

## Panels for nominating a template

Given a dictionary of $m\le t$ templates from distinct blocks, we need a short panel on which all of them are well separated. The panel must also see little of $E$. We cannot check that latter condition. We first construct a whole partition of possible panel centers that preserves separation.

Fix a common list $A$ of bias at most $\delta/48$ on $T$, indexed in binary. A center $v$ represents all positions $v\oplus a$ with multiplicity for $a\in A$. Let $H$ be the least power of two at least $2^{18}L^3$. If $t\le H$, read the whole list $T$ on all physical columns, group against one fixed reference by projective distance in $O(dt)=\widetilde O(d)$, and use exact recovery from that column block. Hence assume $t>H$.

**Partition construction.** In $\widetilde O(mt)$ work partition all $t$ centers into sets of size $H$ such that every resulting panel, consisting of the $H|A|$ positions with multiplicities, has pairwise projective distance at least $23/64$ as a fraction of panel length.

For templates $i,k$ and center $v$ write $w_{ik}(v)$ for their average sign product on its translates, a number in $[-1,1]$. The absolute mean over all centers is at most $1/4$ for distinct templates by their full distance. Recursively bisect the centers, allowing every pair's mean to change by at most $\eta=1/(32L)$ at each step. This gives absolute mean at most $9/32$ at the leaves, as required.

At a node of $u>H$ centers, divide it arbitrarily into $H$ equal parts and pair the parts. Put one part of each pair on each side. Let $\beta_v=\pm1$ be the side of an assigned center, zero when unassigned. The change from the parent mean to the first child's mean at completion is
$$
 D_{ik}=u^{-1}\sum_v\beta_v w_{ik}(v).
$$
Each assignment adds $\pm b_{ik}$ with $|b_{ik}|\le 2/H$. Set $\lambda=\eta H/2$, $R=\lambda\eta$, $K=\lceil R\rceil$ and $C_K(x)=\sum_{j=0}^K x^{2j}/(2j)!$. Choose the orientation giving smaller $\sum_{i,k} C_K(\lambda D_{ik})$. The average over the two orientations is at most the old sum times $\exp(2\lambda^2/H^2)$, since the even terms of $C_K(x\pm y)$ after averaging are bounded by $C_K(x)\cosh y$ and $\cosh y\le e^{y^2/2}$. The final potential is at most $m^2 e^{\lambda^2/H}=m^2 e^{R/2}$. On the other hand $C_K(R)\ge e^R/4$ because the tail after degree $2K$ is at most $2^{-2K}e^{2R}$ and $R\ge128L$. Thus every $|D_{ik}|<\eta$, and the second child has the opposite change.

Each potential evaluation takes $\widetilde O(mu)$ by the batched test, with strings on the $u|A|$ translated positions. Use the current $\beta_v$ as a multiplier on the second string's signs and divide inner products by $u|A|$ inside the polynomial. The polynomial degree and number of decisions per node are polylogarithmic, so summing over the tree proves the charge. This avoids paying for $m^2$ comparisons per small panel.

**Using many dictionaries.** Consider a sequence of at most $t$ uses of panels. The dictionaries can vary and can be constructed adaptively, provided the above partition for the current dictionary is available. Start center loads $c_v$ at zero. Choose the panel of the current partition minimizing the sum of $2^{c_v}$ over its centers, then increment the loads of just these centers. This costs $O(t)$ per use. Each use increases the total weight by at most $H/t$ times its current value. Hence no load exceeds $\log_2(t e^H)\le3H$.

At most $\delta t$ centers have more than $7/48$ of their translates in $E$, by the small-bias estimate and $|E|/t\le1/8$. A panel with more than $1/6$ of its positions in $E$ needs more than $H/48$ of these centers. Thus at most $144\delta t$ uses have such a panel. This holds even if all the dictionaries depend on earlier test outcomes.

On a panel nominate the template at projective distance at most $1/6$ of the panel length, if present. It is unique since $2/6<23/64$. On a panel with at most $1/6$ of its positions in $E$ every column whose block is represented nominates its correct template. For $n\le t$ columns and $m\le t$ templates this costs $\widetilde O(t)$ in all. Interpolate the exact indicator of the distance test on the integer inner products from minus to plus the panel length, of polylogarithmic degree. Apply the batched test to count matches, also counting separately on the subset with each given template index bit set. This recovers each unique nomination.

## Verifying nominations at a shrinking list size

Here is a scaled form of the cyclic-start count argument. A chunk consists of at most $n$ distinct columns compared to one fixed template, where $n\le t$ is dyadic. The columns can arrive one at a time. A check reports an individual pass or failure immediately. Its cost per column is $\widetilde O(t/n)$ after shared schedules have been prepared.

Fix a cyclic order of $T$. A start is good if every cyclic prefix of length at most $t$ has at most $0.30$ fraction in $E$. At most $5t/12$ starts fail. To see this, scan $a$ repetitions of the cycle. At a failing start skip a witnessing interval, otherwise advance one step. Permit the last interval to protrude. The skipped disjoint intervals cover all failing starts in these repetitions, and over $0.30$ of their length is bad. There are at most $(a+1)t/8$ bad positions available. Divide by $a$ and let $a$ grow.

**One good start.** On a good start the number of incorrect individual reports in a chunk is at most $\delta n$. Set $w=t/n$ and choose dyadic $B$ within a factor two above $2^{18}L/\delta$. At every dyadic scale $h$ from one to $n$ take the prefix of length $s=w p$ with $p=\min(n,Bh)$. Regard it as $p$ consecutive buckets of $w$ positions. Use the grid note's disperser from $n$ left labels to $p$ right labels with threshold $h$ and coverage $3/4$. Write $D$ for the degree. Drop edges at right labels of indegree greater than $8nD/p$, counting multiplicities. Fewer than $p/8$ labels are dropped, so every $h$ left labels still cover at least $5p/8$ right labels.

Attach to each right label its translates by a small-bias list on the $p$ bucket indices. Choose its bias so that for any fixed $[0,1]$ function of a bucket, its translated mean is within $0.01$ of its global mean except on a fraction at most $\min(1/8,\delta/(32DL))$ of right labels. Each attached test reads **all $w$ positions** in each indicated bucket, preserving multiplicities. Give incoming columns successive left labels. A column passes if one fixed orientation has disagreement with the template at most $0.32$ on every attached test on its incident edges at every scale.

* For genuine members, in one orientation only $E$ can cause disagreement. Use the fraction of each bucket in $E$ as the fixed function. Nonexceptional tests see at most $0.31$ of $E$. The trimmed indegree bound leaves at most $\delta n/(4L)$ affected left labels per scale.
* Suppose a wrong block has $k>0$ passes. At least half use the same effective orientation on $G$. Choose a tested $h\ge k/4$ no larger than their count. On the prefix their disagreement on good positions is a common set. Its size is at most $0.33s$, since otherwise translated tests of its bucket fractions would exceed $0.32$ at all but at most $p/8$ right labels, while the $h$ passing indices cover at least $5p/8$. For $s=t$ this contradicts the $3t/8$ disagreement on good positions alone. For $s<t$, the absolute inner product of the wrong outer column with the reference outer column over the genuine prefix positions is at least $(0.70-2\cdot0.33)s=0.04s$. Extend the reference on these positions by zero to the whole outer group. Its squared norm is at most $s$. Bessel in $P_{y_0}$ bounds the number of such blocks at this scale by $625t/s$. Each contributes at most $4h$ passes. The total at this scale is at most $2500 n/B$, using $s=wBh$.

Summing proves the claim. All schedules can be built in $\widetilde O(t)$ per size and shared over starts by cyclic reindexing. The right side has size at most $Bh$ because the $w$ positions are grouped *before* making the graph. Thus the degree, thinning parameters and translate count stay polylogarithmic even at small $n$.

**Online use without knowing good starts.** For each fixed size $n$ suppose there are at most $t$ template streams with at most $tn$ nominations in total. Keep a separate counter per stream and open a fresh chunk every $n$ nominations to that template, using successive left labels within it. At most $2t$ chunks open. Assign base starts in order of opening, cycling through all $t$ starts. Check on each binary translate of the base start by a common small-bias list. Choose bias small enough that at most $\delta t$ base starts have more than $11/24$ fraction of failing translates, using the $5/12$ bound and the small-bias estimate. Report the majority decision with fixed ties.

At most $2\delta t$ chunks have exceptional bases. In each other chunk every incorrect majority uses at least $1/24$ of all translates on which the start is good but the individual test is incorrect. Thus there are at most $24\delta n$ incorrect majorities per such chunk, by summing the good-start errors. In total at most $50\delta tn$ reported decisions are wrong. These estimates apply to adaptively generated streams and partially filled chunks. In particular they require no advance knowledge of which templates will get many nominations.

## Growing a dictionary

Arbitrarily divide the $d$ physical columns into $t$ ordered leaves of $t$ columns each. Process leaves left to right. At each leaf choose one representative and read it in full on $T$. Call a column old at this leaf if its block has already been chosen at a previous leaf.

Use a complete binary tree on the leaves. Whenever the left half of a node has been processed, make a static dictionary of its chosen representatives, deduplicated by the projective distance test. Use this dictionary for every leaf of the right half. Thus the earlier representatives at the current leaf are covered by its active dictionaries, at most one at each level. If the left half has $\ell$ leaves the Gram calculation of the grid note costs $\widetilde O(\ell t+\ell^2)=\widetilde O(\ell t)$, and so does preparing its partition of centers. At any fixed level the sum of these $\ell$ is at most $t$.

Maintain independent center loads for each tree level. For each leaf select one panel for each active dictionary by the load rule and keep it throughout that leaf. At the leaf, start with all its columns. At each current size $n>1$ nominate templates against every active dictionary and verify the nominations. For each fixed tree level and size $n$, use the preceding online rule across all leaves, with one stream per template of each dictionary at that level. There are at most $t$ streams and at most $tn$ nominations there. Mark a column old if any of its nominations is verified. Split the current list in equal halves by its current order and keep the half with fewer old marks, breaking ties deterministically. At size one choose the remaining column.

At fixed $n$ and level, the panels can fail on at most $144\delta t$ leaves, affecting at most $144\delta tn$ columns. On other leaves a true member of an active dictionary nominates the correct template. An incorrect membership report therefore needs an incorrect verification, with at most $50\delta tn$ of those. After taking the union over the dictionaries at a leaf and summing over leaves the total number of erroneous old marks, including omissions, is at most $200\delta Ltn$ for this size.

Let $m_*$ be the final number of distinct chosen blocks. The initial sum over leaves of the true old fractions is at most $m_*$, since every old column lies in one of these $m_*$ blocks of size $t$. With $e$ errors at a leaf of current size $n$, the retained half's true old fraction increases by at most $e/n$. Indeed the increase is the difference of the two true old counts divided by $n$, in retained-minus-discarded order, and the estimated difference is nonpositive. Hence the final sum satisfies
$$
 t-m_* \le m_*+200\delta L^2 t .
$$
The left side counts exactly the repeated choices of previously seen blocks. Consequently $m_*\ge0.49t$. Every halving at a leaf costs $\widetilde O(t)$ including nominations, verifications and bookkeeping. The total charged work through this construction is $\widetilde O(d)$.

## Extracting the pure majority

Deduplicate all the chosen representatives into one dictionary of $m_*$ templates. Run one more round on the $t$ original leaves at size $n=t$, using this same dictionary throughout, fresh center loads and fresh streams. Assign a column to its nominated template if verified and otherwise leave it unassigned. At most $200\delta d$ assignments differ from the true dictionary classification, including the unrepresented outcome. For each template count the sum of missed members and false assignments. These counts total at most $400\delta d$. Fewer than $m_*/2$ templates have count greater than $t/4$. Truncate each list to at most $t$ arbitrarily. At least half the templates still have at least $3t/4$ true members in their lists.

For completeness, select one list by the following count procedure. With $m>1$ candidates still active, assign $\lfloor t/m\rfloor$ distinct base starts to each, disjointly across candidates. On all their small-bias translates as above, count individual passes using the one-start test at $n=t$, and take the median of these counts for each candidate. Each good start gives error at most $\delta t$. At most $\delta t$ bases are exceptional. Fewer than $m/8$ candidates have over $1/16$ exceptional bases, since the total assigned is at least $t/2$. All other candidates have failing translate fraction at most $1/16+(15/16)(11/24)<1/2$, so their medians are accurate.

Keep the $r=\lfloor m/2\rfloor$ largest medians. If half or more of the old candidates had true count at least $a$, then half or more of the retained ones have count at least $a-2\delta t$. In fact, with $b<m/8$ unreliable medians, at least $r-b$ retained estimates are at least $a-\delta t$, and at least $r-2b\ge r/2$ of those are reliable by integrality. After at most $L$ rounds the final list has more than $t/2$ genuine members. Each round uses $\widetilde O(d)$ work. Read this final list fully on $T$ and classify by projective distance to its template. The surviving pure column majority suffices for the exact recovery procedure of [the grid note](grid.md), starting with the axes exchanged.

## Small example and boundary

At $t=8$, one error position can already separate exact signatures of columns of the same block. After orienting on the seven genuine rows, an erroneous row from another group gives each sign four times in each block by orthogonality of the corresponding two $Q_b$ rows. The projective distance test still separates distances at most one from distances at least three. This width uses the small-order full-list branch. For the averaging argument, with eight leaves and perfect membership reports, choosing only three distinct blocks would require five repeated choices. The initial sum of old fractions could be at most three and halving cannot increase that sum, a contradiction.

An error guarantee relative to the **initial** list size alone would not suffice. One adversarially missed old column per leaf can matter at the final halving. The bucket width $t/n$ lets the error bound track the surviving size. Also essential is the common corruption set across columns, used both in the panel load bound and in estimating true misses on a good start. Finding an initial noisy group from the table alone remains open in this argument.

Run `python3 -B artifacts/hs-pair/noisy.py` for [proxy checks](noisy.py). They test small dictionaries, list selection and the count argument with deliberately corrupted estimates. Full distances replace the online verification graph in the proxies. They do not test its asymptotic cost or the packed arithmetic.
