# The cost of splitting one class in isolation

The [repeated-pattern sampler](sampler.md) uses the physical copies of a
pattern. Orthogonality alone gives a sharp bound for one local step.

Let $k,T\ge16$ be powers of two and $d=kT$. In a dephased sign Hadamard of
order $d$, a supplied panel of $1+\log_2 T$ complete columns splits the rows
by equality of their signatures into $T$ classes of size $k$. Let $R$ be
the class with positive signature. After the panel, permit adaptive scalar
probes anywhere in $R$ and ask for **one** column $j$ with
$$
 \left|k^{-1}\sum_{p\in R} A_{pj}\right|\le 3/4 .
$$
The deterministic worst-case probe cost is $\Theta(d)$, even with
unlimited computation. One can also require the answer to be in any
prescribed list of at least $8T$ distinct columns.

For the upper bound the squared norm of the mean of the $k$ rows is
$d/k=T$. Fewer than $2T$ columns can have absolute mean above $3/4$.
Read any $2T$ columns of the list on $R$.

## An adaptive adversary

Write $W_n$ for the order-$n$ Walsh table. Give the panel from the family
$$
 A[(a,u),(b,v)]=W_T[a,b]Q_b[u,v],
$$
with hidden column order. Here $a,b$ index $T$ positions and $u,v$ index
$k$. Each $Q_b$ is an order-$k$ sign Hadamard with positive first row.
Columns in different blocks are orthogonal by summing over $a$, and
within each block by summing over $u$. In the blocks indexed by $b=0$
and by the binary basis vectors fix $Q_b=W_k$ and expose the columns
$v=0$ as the panel. Use $(0,0)$ as the first column. It and the first
row are positive. The panel identifies $a$, so $R$ is exactly $a=0$.
All physical positions outside the panel are still available for the
remaining columns, including the other columns of the fixed blocks.

Suppose at most $d/64$ further probes are made. Cache replies to repeated
queries. On first touching a nonpanel column, assign it the next nonzero
column label of $W_k$, cycling through the $k-1$ choices. For its first
$k/16$ distinct probes return the corresponding Walsh signs. Thereafter
return positive signs. At most $T/4$ columns reach this threshold.

Reserve a separate block outside the panel blocks for each threshold
column and also for the proposed answer if it is a nonpanel column below
threshold, even if untouched. There is room since
$1+\log_2 T\le T/2$ and $T/4+1\le T/2$. In each reserved block complete
the designated column on $R$ with positive signs to obtain $w$. It has
positive first entry and mean at least $1-2/16=7/8$. Take
$Q_b=\operatorname{diag}(w)W_k$ and use its column zero for this position.

All remaining blocks can use $W_k$. There are at least $T/2$ such
blocks, each with a free slot for each nonzero label. Each label was
assigned at most $\lceil d/(64(k-1))\rceil\le T/2$ times, so all remaining
probed columns fit. Fill the unassigned positions in any order. This is
one actual dephased completion respecting the supplied panel and every
probe. Its proposed answer has mean at least $7/8$, or one for a panel
answer.

## Example and scope

At $k=32,T=16$, the panel uses five blocks. Probe four fresh columns
twice each, at $u=1,2$. Their labels are $1,2,3,4$. The third gives
two negative signs and then receives 30 positive signs, for mean $7/8$.
These four columns and an untouched proposed answer fit in five of the
eleven available blocks.

Even if every row is duplicated a known number of times, a probe in a
copy can be answered by one probe in the original. In particular this
obstruction applies at an already identified node with few copies.
It does **not** multiply by the number of nodes. Probes outside $R$
could reveal the hidden block assignment and help several nodes at once.
Nor must a selector for [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md)
find such a split. The open issue for this approach is how to use those
other rows to pay for many splits together.
