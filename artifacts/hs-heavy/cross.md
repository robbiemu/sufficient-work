# Where a flat mask has to read, even on ordinary Walsh

Consider the actual [HS criterion](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) on one flat input at order $n=2^m$. Use the raw table and the raw word $z\in\{\pm1\}^n$. Put $\lambda=\sqrt{2\ln(4n)}$. The required raw peak is $\lambda\sqrt n$.

We study a **certificate on the Walsh table**. The observations are any cells of that particular table. The same word must work on every raw sign Hadamard agreeing on them. In particular any correct deterministic adaptive algorithm has such a certificate when run on Walsh. The algorithm has no obligation to identify the table, and the probes can be selected with full knowledge of Walsh. This differs from [one simultaneous batch after whole lines](../hs-safe/flat.md). There is no restriction on the number or order of adaptive batches.

## A geometric restriction on every certificate

Suppose all observed cells can be covered by $h$ rows, $l$ columns and $q$ other cells. For **each** power of two $s$ with $16\lambda^2\le s\le n$, one has
$$
                         hs+l n/s+q\ \ge\ n/16 .                        \tag{1}
$$
Consequently, for example, at $n$ a sufficiently large dyadic square, even after removing **any** $\sqrt n/128$ rows and $\sqrt n/128$ columns, the transcript has at least $3n/64$ distinct probes left. This is a location statement about arbitrary strategies. It does not exceed the near-linear budget.

* With whole lines alone, at least $\sqrt n/16$ lines are necessary whenever $\sqrt n$ is an admissible dyadic $s$.
* With whole rows and up to $n/32$ further cells, one needs $\Omega(n/\log n)$ whole rows, using the smallest allowable $s$. This order of row count is sharp on the Walsh transcript.
* With only whole columns and up to $n/32$ more cells, a linear number of columns is necessary. In fact any completely unobserved columns can be negated independently, so at most $\lambda\sqrt n$ can be totally unobserved.

There is a quantitative tradeoff behind these specializations. Even when the rows are chosen after the run, every additional column covers at most $n/s$ of the tests below. The proof only uses switches within the span of a set of Walsh rows. The key is to average the **fourth moment** of the different partitions, so the same argument works for any answer the solver picks, including a word already well spread on Walsh.

## Cosets and the cost of a missing observation

Use binary labels on both axes and $\chi_y(x)=(-1)^{y\cdot x}$. Write $b=n/s$. Take any linear space $U$ of $b$ column labels. Partition columns into $s$ cosets $P$ of $U$, rows into $b$ cosets $C$ of $U^\perp$. Choose one $y_C\in C$ and form
$$
               u_{C,P} = b^{-1/2}\sum_{x\in P}\chi_{y_C}(x)z_x .
$$
Changing the representative changes at most the sign of a coefficient. On each $P$ the $b$ restricted characters, scaled by $1/\sqrt b$, are an orthonormal basis. Hence $\sum_{C,P}u_{C,P}^2=n$.

For fixed $C$ one can multiply the rows in $C$ by arbitrary signs constant on each $P$. These rows span the space of $\chi_{y_C}$ times functions constant on each $P$. The switch preserves that space and mutual orthogonality, giving another sign Hadamard. If the probes miss $C\times P$, this particular sign is unrestricted. Align the terms from all such cosets with the sum of the fixed terms on row $y_C$. Thus
$$
                 \sum_{P:\ C\times P\ \mathrm{missed}} |u_{C,P}|
                     \le \lambda\sqrt{s} .
$$
Adding over $C$ gives at most $\lambda n/\sqrt{s}\le n/4$. The switches for different certificates or different subspaces need not agree.

## Some partition has many large coefficients

Take $U$ uniformly among spaces of the prescribed size. Expanding on each coset and summing the characters gives
$$
 \sum_{C,P}u_{C,P}^4
   =\frac1b\sum_{x}\sum_{v,w\in U}
              z_x z_{x+v} z_{x+w}z_{x+v+w}.                              \tag{2}
$$
There are at most $3b$ dependent ordered pairs $(v,w)$ in $U$, and each product there is one. Each independent ordered pair in the ambient space lies in $U$ with probability
$$
              \frac{(b-1)(b-2)}{(n-1)(n-2)}\le(b/n)^2,
$$
by symmetry, since $n>2$. The sum over independent pairs in the ambient space can be bounded above by the sum over all pairs as the extra terms are positive. With $\widehat z_y=\sum_x\chi_y(x)z_x/\sqrt n$, this latter sum including all $x$ is
$$
                       n\sum_y\widehat z_y^4\le n^2\lambda^2
$$
by (2) at $b=n$ and feasibility at Walsh. Hence the expected fourth moment in (2) is at most $3n+b\lambda^2\le4n$. For a partition attaining at most this expectation, Hölder gives
$$
               \sum |u_{C,P}|\ge
                  \frac{(\sum u_{C,P}^2)^{3/2}}{(\sum u_{C,P}^4)^{1/2}}
                        \ge n/2 .
$$
The touched rectangles must therefore carry at least $n/4$ in absolute sum. By Cauchy at least $n/16$ of them are touched. One row touches at most $s$, one column at most $b$, one other cell at most one. This proves (1). The particular good partition may depend on $z$ and $s$, whereas (1) applies simultaneously to every cover of the transcript.

## Attaining the whole-row order

Take the least power $k$ of four at least $n/\lambda^2$. For large $n$, $k\le n$ and the Walsh labels with all but the first $\log_2 k$ bits zero give $k$ whole rows. Choose a word depending only on the first bits, with sign $(-1)^{p\cdot q}$ on the two equal halves $p,q$ of those bits. Its unnormalized transform on these bits has constant magnitude $\sqrt k$ by summing over $q$ first. Thus the word belongs to the span of the read rows, with raw outputs $n/\sqrt k\le\lambda\sqrt n$ in absolute value there. All unread rows of **every** agreeing completion pair with it to give zero. A deterministic strategy can check these rows against Walsh and fall back to a scan on a mismatch. This upper bound concerns the probes on Walsh itself.

At order 64, read the sixteen rows with last two frequency bits zero. The first four column bits give the two halves of length two above. There are 16 raw coefficients of magnitude 16 and the remaining 48 vanish, below $\sqrt{128\ln(256)}$. Even the signs of the 48 unread rows may remain undetermined. The asymptotic lower bound only starts when the interval of allowed $s$ is nonempty.

The result is for flat input and scalar certificates, including a leading constant for the number of probes outside a union of lines. It leaves open how many probes a decision tree needs to **find** a sufficient certificate on general tables.
