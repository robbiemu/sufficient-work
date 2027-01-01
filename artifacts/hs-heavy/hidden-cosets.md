# Recovering coupled row changes with both Walsh axes hidden

The [one-axis decoding argument](cosets.md#hiding-a-permutation-and-both-sets-of-signs) uses known row labels to take a majority over pairs. With both axes permuted, a short panel can give rows the same tentative label. We keep the collisions until we have learned enough rows to remove them.

## Assumptions and cost

Write $G=\mathbb F_2^m$, $n=2^m$. A scalar probe of a raw sign Hadamard gives one sign, here encoded by its negative bit. The unknown table of bits has the form
$$
       A_{ij}=a_i+b_j+y_i\cdot x_j+e_{y_i}(x_j)
$$
over $\mathbb F_2$, with **both** label bijections $i\mapsto y_i$, $j\mapsto x_j$ and both sign families hidden. Suppose the error function is zero outside a row set $D$ and constant as a function of the row label within each of at most $p$ disjoint affine flats partitioning $D$. Different flats may carry the same function. Assume
$$
     |D|/n=\alpha\le 1/4-\delta,\qquad
     p\prod_{r=0}^m(1+2c_r)\le B ,
$$
where $c_r$ counts flats of size $2^r$. Use bounds $p,B,1/\delta\ge 1$ polylogarithmic in $2n$. As in [promise 3](cosets.md#three-promises), this includes arbitrarily sized flats for $p=O(\log(m+2))$ as well as polylogarithmically many flats of a bounded number of sizes. There is no bound on the number of changes within an affected row.

An exact linear circuit for the raw signs can be recovered deterministically in $n\,\mathrm{poly}(m+1,p,B,1/\delta)$ charged work. Hence [the circuit theorem](../kh-sprint-2026-12-19/h1/circuit.md#statement) gives the [HS mask](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) and transformed outputs for any $m_0\ge1$ real inputs in $\widetilde O(m_0 n)$ total work in the [exact-real model](../kh-sprint-2026-12-19/h1/scan.md#statement). We recover an equivalent formula for the observed table. Identifying a particular planted labelling is unnecessary. Order one takes a single read.

## Finding a coordinate system

Read one physical column $j_0$. Add its bit to every future entry in its row. The resulting table is
$$
       M_{ij}=\beta_j+y_i\cdot v_j+E_{ij},\qquad
       v_j=x_j+x_{j_0},\quad\beta_j=b_j+b_{j_0},\quad
       E_{ij}=e_{y_i}(x_j)+e_{y_i}(x_{j_0}).
$$
The $v_j$ still run over $G$. The error matrix has at most $p$ nonzero row types. Call a physical row clean if $y_i\notin D$.

Start with no selected columns. While two physical rows agree on every selected column of $M$, read them fully and select a column on which they differ, reading it in full. Orthogonality survives row normalization, so a difference exists. Each such column increases binary rank, which is at most $m+p+1$ by the formula for $M$. Sorting the observed row words and scanning the two rows and one column per step costs $n\,\mathrm{poly}(m+1,p)$. At termination all row words are distinct. The selected $v_j$ span $G$, since otherwise the clean rows would have at most $n/2$ words and there are more than $n/2$ clean rows.

Process the selected columns in order, keeping a list of independent $v_j$ without knowing them. If $t$ columns have been kept, write $P_i^{(t)}$ for their $t$ observed bits on row $i$. Test the next column against all affine binary functions of these bits. If its $v_j$ is dependent, one function agrees on all clean rows. Every other function agrees on at most $(1/2+\alpha)n$ rows, since without errors its difference is a nonconstant affine function of the true row label or constant one. If independent, every test is in this latter case. Thus a unique agreement above $3n/4$ means dependence. Record this function for a dependent column, or append an independent one. The actual tests take one Walsh transform of length $2^t\le n$ on the counts
$$
          z\longmapsto\sum_{i:P_i^{(t)}=z}(-1)^{M_{ij}} .
$$
The coefficient at a slope, with either choice of sign, is agreements minus disagreements. This charges the search over all affine functions.

Let $j_1,\ldots,j_m$ be the resulting basis columns, $P_i=P_i^{(m)}$, and let $u_j$ give the coordinates of $v_j$ in that basis. Put
$$
 \begin{aligned}
   Y_i&=(\beta_{j_\ell}+y_i\cdot v_{j_\ell})_{\ell=1}^m,&
   k_i&=(E_{i,j_\ell})_{\ell=1}^m,\\
   \gamma_j&=\beta_j+\sum_\ell (u_j)_\ell\beta_{j_\ell},&
   P_i&=Y_i+k_i .
 \end{aligned}
$$
The $Y_i$ are an affine bijective relabelling of the true rows. For every column
$$
        M_{ij}=\gamma_j+P_i\cdot u_j+g_i(j),\qquad
        g_i(j)=E_{ij}+k_i\cdot u_j.                                  \tag{1}
$$
Each original flat has constant $k_i$ and $g_i$, both zero on clean rows. For selected dependent columns the recorded affine functions give exactly the corresponding $(u_j,\gamma_j)$ with zero padding in coordinates selected later. The **residual word** of row $i$ consists of the $g_i(j)$ on these dependent columns. It is known. Within each fixed residual word the labels $P_i$ are distinct, since together the two recover the entire selected row word. There are at most $p+1$ residual words.

## Reading the other column labels

Use the [small-bias multiset](cosets.md#a-common-flat-makes-each-bucket-sparse) $Z$ in $G$ with bias at most $\delta/(2p)$. For every $z$ in $Z$ and its unit translates, read the corresponding physical row only if exactly one $P_i$ equals $z$. At a missing or repeated label abstain.

Assign cost zero to a unique clean row, one to an abstention and two to a unique row from $D$. This cost is only for the proof. Let $D_*$ be the image of $D$ in the ideal $Y$ coordinates, and let $F_1,\ldots,F_q$ be the images of its flats in the observed $P$ coordinates. Each $F_k$ is an affine flat of its original size, but the images can overlap. Pointwise the cost is at most
$$
                   1_{D_*}(z)+\sum_{k=1}^q1_{F_k}(z).
$$
A missing label has no clean row. A repeated label has an incoming row from $D$. A unique row from $D$ has both properties. The mean of the displayed bound on any translate of $Z$ is at most $2\alpha+\delta\le1/2-\delta$, since the indicator of each flat is an average of signed characters and $q\le p$.

For each $j$ take the majority over $z\in Z$ of the sums modulo two at $z,z+e_\ell$, skipping a pair if either row abstains. A pair of unique clean rows gives $(u_j)_\ell$. Count a correct vote as $+1$, an incorrect one as $-1$ and a skipped one as zero. The vote is at least one minus the two costs, so the total is strictly positive. Now take the single-label majority of $M_{ij}+P_i\cdot u_j$ to recover $\gamma_j$, by the same bound. All columns are decoded in $n\,\mathrm{poly}(m+1,p,1/\delta)$ work. This use of paired differences is related to [decoding on whole fibers](../kh-sprint-2026-12-19/h1/fibers.md#decoding-and-comparing-attempts). Here collisions are allowed to remain.

## What to do with the missing labels

Undo $\gamma_j$ and use the decoded column coordinates. The normalized sign rows are $\chi_{P_i}\sigma_i$, where $\sigma_i(u_j)=(-1)^{g_i(j)}$. All entries of a multiplier can be computed with one full row read.

First learn every group with a nonzero residual word. All its rows have nontrivial multipliers. Its known set of distinct $P_i$ is a union of disjoint affine flats obtained by translating the original flats of that group. The size profile can only decrease. The [suffix sampler](cosets.md#finding-all-representatives-in-one-changed-column) applied to this set gives a short list meeting every contributing flat. Read those physical rows fully and use one distinguishing column per pair of distinct multipliers on the whole group. This learns every multiplier in it. These calls need no geometric decomposition as input.

Among remaining physical rows the $P_i$ are injective. Let $K$ be the set of labels **missing from the remaining rows**, so $|K|$ is the number of learned physical rows. Even at this stage one cannot use the tentative labels of the learned rows in place of $K$.

* For each known multiplier $\sigma$ let $I$ be the set of tentative labels $P_i$ on its learned physical rows. Test $1_I*1_{\operatorname{supp}\widehat\sigma}$ by exact XOR convolution. A hit outside $K$ means that a learned row has nonzero inner product with the Walsh row there. The unique remaining physical row with that label must disagree with Walsh. Read it to find a changed column.
* If all these support tests stay inside $K$, the learned rows span exactly the Walsh subspace on $K$, by orthogonality and equality of dimensions. The still unlearned rows with nontrivial multiplier are therefore closed in the sense of [the list argument](cosets.md#separating-the-address-choices-on-the-two-axes). They are orthogonal to that subspace and to all remaining trivial rows. Their labels are a disjoint union of at most $p$ translated flats. If nonempty, a largest flat has a common multiplier and accounts for at least $1/p$ of the set. Use the sparse-bucket list with $H=p$, skipping labels in $K$. Any hit supplies a changed column. If there is none, all remaining rows are exactly Walsh.

For each new changed column, read it on the remaining physical rows. Their disagreeing labels form a known disjoint union of whole translated flats, with the same bound $B$. Use the suffix sampler and distinguishing columns again. This removes entire multiplier classes from the remaining rows, preserving the asserted structure. At most $p$ such successes are possible. The normalized table now has one circuit branch per multiplier, applying a Walsh transform and looking up the specified outputs at $P_i$. A label may be used in several branches. Restore the column order, $\gamma_j$ and the saved row signs. This costs $O((p+1)n(m+1))$ circuit size, including repeated outputs.

## Collision and limits

At order 32 let $U=\{0,3,5,6\}$ in binary integer notation. On the rows of $U$ add the column bit $(3\cdot x)(5\cdot x)$ to the Walsh exponent, with both dots binary. This preserves orthogonality since the multiplier has spectrum in $U$. Take column zero as anchor and the five unit columns as the basis. The shift $k_i$ is 1 on $U$, so all four labels land on clean labels in $1+U$. The basis alone leaves four holes and four collisions. Column 5 has true added bit zero and predicted extra bit one on $U$, giving the residual that separates these pairs. Its four affected rows span the original Walsh space on $U$.

The dependence threshold has a strict gap only below one quarter. The construction pays for at most $m+p+1$ complete selected columns, for a bias depending on $p/\delta$ and for representatives depending on $B$. Even at polylogarithmic $p$ the specified size profile may make $B$ too large. Above that range neither this accounting nor the circuit with a transform per multiplier guarantees near-linear work. A natural next test is to replace the representative calls on the residual groups by a method that can query several columns while discovering small flats. This leaves unrestricted HS open.
