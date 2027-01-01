# How close the noisy list can get to one quarter errors

This strengthens the noisy-list recovery proof in [the companion proof](noisy.md). Keep the same hypotheses except that $|E|\le\beta t$ with $\beta=1/4-\kappa$, where $0<\kappa\le1/4$ is given and $1/\kappa$ is at most polylogarithmic in $d$. The same near-linear charged work suffices. A positive dyadic lower bound on the gap suffices in place of $\kappa$. Write $\rho=\kappa/32$, $q=\lceil1/\kappa\rceil$ and $\mu=\delta/(q+1)$, retaining $L$ and $\delta$ of the note.

Full template projective distances for the same and different blocks are respectively at most $\beta t$ and at least $(1/2-\beta)t$. This still separates the two cases. Use the following changes to the proof.

## A common translate list

Use a common small-bias list $A$ on the binary indices of $T$ with bias at most $\mu\rho^2/16$. A center represents its entire list of translates. Call it exceptional if over $\beta+\rho/2$ of the translates belong to $E$. By the mean square estimate, the exceptional fraction is at most $\mu\rho/4$.

* For panels, the same greedy load bound of $3H$ implies at most $2\mu t$ uses where more than $\rho/2$ of the centers are exceptional. Other panels have at most $\beta+\rho$ fraction in $E$.
* For the cyclic tests, take prefixes of **centers**, using all their translates. A good start is one where every prefix has at most $\rho/2$ fraction of exceptional centers. Applying the disjoint interval proof to the exceptional centers gives at most $\mu t/2$ failing starts. At a good start every translated prefix has $E$ fraction at most $\beta+\rho$. On any prefix of $s$ centers each individual physical row appears at most $|A|$ times, and at $s=t$ all physical positions in $T$ appear exactly $|A|$ times.

## Short lists of nominations

In the panel construction take $\eta=\rho/L$ and $H$ the least power of two above $256 L/\eta^2$, keeping the full-list branch for $t\le H$. The same proof gives additive discrepancy at most $\rho$ between each panel's mean template product and the corresponding full mean. Nominate **all** templates at panel projective distance at most $\beta+\rho$. A genuine dictionary member is on the list whenever the panel has at most $\beta+\rho$ of its positions in $E$.

On every panel there are at most $q$ nominations for one column. Indeed orient the $r>0$ nominated templates toward it and average their signs pointwise. The mean square of this average on the panel is at least $(1-2\beta-2\rho)^2$ by Cauchy–Schwarz against the tested column. On the full list it is at most $1/r+\beta$. On $G$ this follows by extending the $r$ oriented columns to their mutually orthogonal full columns in $P_{y_0}$, with physical row signs absorbed. On $E$ use absolute value at most one. The panel mean square differs from the full mean square by at most $\rho$ by averaging the pairwise discrepancies. Hence
$$
 \frac1r\ge(1-2\beta-2\rho)^2-\beta-\rho
 =3(\kappa-\rho)+4(\kappa-\rho)^2>\kappa .
$$

To recover every such short list in $\widetilde O(t)$ per leaf and dictionary, use the same exact indicator polynomial and the following family of binary hashes of template indices. Use linear maps with $r_0=\lceil\log_2(4q^2)\rceil$ output bits. Take the matrix entries from a small-bias list of bias at most $1/(4q^2)$ on $r_0\lceil\log_2(2t)\rceil$ bits. For each nonzero index difference the fraction of matrices sending it to zero is at most $2^{-r_0}+1/(4q^2)$ by expanding the indicator of zero in binary characters. A union bound shows there is an injective hash on any set of at most $q$ indices. Enumerate the polylogarithmic family and its polylogarithmically many output buckets. Use the batched count and index-bit tests within each bucket. Collect and deduplicate indices recovered from bins of count one. Each nomination is recovered and no other index can appear.

## Scaled verification on prefixes of centers

Use the note's consecutive buckets of width $w=t/n$ on these centers, including all translates at each center in the bucket. Take the right-label translate tolerance to be $\rho$ instead of $0.01$, retaining the exceptional fraction bound with $\mu$ replacing $\delta$. Use disagreement threshold $\beta+2\rho$ and dyadic $B$ at least $2^{18}L/\mu$ within a factor two. A genuine member at a good start fails on at most $\mu n/(4L)$ left labels per scale by the same trimmed indegree argument.

For a wrong block with $k$ passes the orientation and coverage argument gives at most $(\beta+3\rho)s|A|$ disagreements on genuine positions of that translated prefix. At $s=t$ this is impossible since $1/2-\beta>\beta+3\rho$. Otherwise the absolute inner product with the reference on genuine positions is at least
$$
 [1-(\beta+\rho)-2(\beta+3\rho)]s|A| \ \ge\ s|A|/4.
$$
For Bessel, extend the reference to the full genuine outer group, weighting each genuine position by its multiplicity and putting zeros elsewhere. Its squared norm is at most $s|A|^2$ by the multiplicity bound. Thus at most $16t/s$ blocks qualify, giving at most $64 n/B$ false passes per scale. The total error on one good start is at most $\mu n$. All extra work per tested position is polylogarithmic.

Verify every nomination, marking old when any pass. In the final assignment choose the first verified nomination if there are several. At fixed level and $n$ there are at most $qtn$ nominations and at most $t$ distinct template streams, hence at most $(q+1)t$ chunks. Cycle base starts through these in order, using each assigned start directly. At most $(q+1)\mu t/2$ chunks have a bad start. Good chunks make at most $\mu n$ errors each. The total verification errors are at most $2\delta tn$, so combining with the panel exceptions gives the same claimed bound $200\delta Ltn$ with room to spare. The earlier halving and reassignment arguments now apply verbatim.

For the final count selection, assign $f=\lfloor t/m\rfloor$ disjoint starts per candidate and take median counts directly. Since at most $\mu t/2$ starts are bad, at most $\mu t/f\le 2\mu m<m/8$ candidates have at least half bad starts. All other counts have error at most $\mu t\le\delta t$. The same median reduction yields a genuine majority.

## Boundary

At exactly one quarter errors the full pairwise distance test may tie. For $t=4$, take three positions in one row group and one in another. Two columns in one block can agree on the three genuine positions and disagree on the other. For two different blocks choose their outer orientation to disagree at the omitted genuine position. They then disagree at just one retained genuine position. Their inner column labels can be chosen to agree on the erroneous row in this orientation, since relative signs between the two groups take both values on each block. Both pairs have projective distance one. This bounds the proof's full-template test only.


There is also an information limit for returning **the designated hidden partitions**. On an order-$t^2$ Walsh grid take bit rows $(y,a)$ and columns $(b,j)$ with exponent $a\cdot b+y\cdot j$. Exchange the first bits of $a,y$ and at the same time the first bits of $b,j$. Every entry stays the same. The old and new $y=0$ row groups meet in exactly $t/2$ positions. For dyadic $t\ge4$ take this intersection and $t/4$ rows from each difference. The resulting list has $3t/4$ genuine rows in either description. The two designated partitions are different on the same complete table and list. No rule can always recover which was intended. This ambiguity leaves open finding *some* compatible partition or just signing the input.

The same swap also preserves the union of the column groups with $b$ in a coordinate subspace containing the first bit and of any dyadic size $q\ge2$. Hence a union without labels in [the pilot argument](grid.md) need not identify the intended groups.
