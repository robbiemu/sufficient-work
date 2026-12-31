# How many subset parities can one certificate give?

ChatGPT 6.3 Pro proposed the [one-call parity test](align.md#what-one-call-already-implies). A cheap representation of the answer can coexist with an expensive certificate for it.

At order $t=2^m$, promise an unsigned Walsh matrix with known row labels and unknown column permutation. For one fixed physical half $S$, ask for **any** $r$ distinct row labels and their exact parities of negatives on $S$, $2\le r\le t$. Then deterministic scalar depth with free computation is

$$
                 \Theta(t\lceil\log_2 r\rceil).
$$

The lower bound already applies to certificates against single transpositions at suitable fixed permutations. With high probability a uniform random permutation has this cost simultaneously for all $r$. For $r=1$ choose the zero row. The upper-bound argument uses the Walsh promise, and for the whole column set the [constant-parity observation](align.md#what-one-call-already-implies) applies instead.

## Short answer and upper bound

Let $x_j\in\mathbb F_2^m$ be the hidden label of column $j$. The answer at row $y$ is
$$
             y\cdot X,\qquad X=\bigoplus_{j\in S}x_j .
$$
Choose $k=\lceil\log_2 r\rceil$ basis rows and read them on the half. Linearity gives all $2^k$ bits on their span. Even the full answer is specified by just $m$ bits.

## Lower bound

At a successful transcript, color a label $x_j$ by $f(x_j)=1_{\{j\in S\}}$. If two differently colored columns can exchange labels without affecting the reads, the change of $X$ is their label difference. That difference must be annihilated by every reported row. The common kernel has codimension at least $k$. Choose a $k$-dimensional subspace $L$ disjoint from the kernel except at zero. Inside **each coset** of $L$, all opposite-color exchanges must be excluded.

Apply the [trace-pairing certificate argument](../hs-flags/pairs.md#a-certificate-encodes-many-orientation-bits) separately on each coset. Identify its labels with $\mathbb F_2^k$ in fixed affine coordinates. Call a column cheap if it has at most $q=\lfloor k/10\rfloor$ probes. For each cheap label $x$, let $P_x(z)$ be the product of $1+y\cdot(x+z)$ over its queried rows $y$, in ambient coordinates. Its evaluation is one precisely when $z$ could replace $x$ in that column. On the coset it is a binary polynomial of degree at most $q$. Write $P_x(z)=p_x^\top b(z)$ in the squarefree monomials of degree at most $q$, of dimension $D=\sum_{j\le q}\binom kj$. Put $Z_x=p_x b(x)^\top$. For opposite cheap colors,
$$
               \operatorname{tr}(Z_x Z_z)=P_x(z)P_z(x)=0 .
$$

Store bases of the two color spans, at most $2D^2$ actual matrices. Each is specified by $x$ and its at most $q$ row functionals restricted to $L$, in $O(k^2)$ bits including lengths. Predict a color for $x$ when its span contains any matrix $p b(x)^\top$ with $p^\top b(x)=1$. Two such witnesses in opposite spans would have trace pairing one. Thus every cheap vertex is predicted correctly. Use a default wherever needed. Since $D\le 2^{H_2(1/10)k}$ and binary entropy $H_2(1/10)<1/2$, the description of one coset costs $o(2^k)$ bits as $k$ grows.

Store $L$ by an ordered basis in at most $m^2$ bits. This determines a canonical ordering of its cosets and affine coordinates. Across all cosets these predictions cost at most $m^2+o_{k\to\infty}(t)$ bits. With fewer than $tk/100$ probes at most $t/10$ labels are expensive. Correct their colors with an error set, costing at most $H_2(1/10)t+O(\log t)$ bits. For all $k$ above a sufficiently large absolute constant the total is bounded away from $t$ by a constant fraction. This excludes all but an exponentially small fraction of the $\binom{t}{t/2}$ balanced colorings even after a union over $k$. The hidden permutation induces a uniform balanced coloring.

For bounded $k\ge1$, fewer than $t/2$ probes leave over half the columns untouched. They contain both colors and both values on any reported nonzero row. Some opposite-colored pair has different values there, so its exchange changes the answer. This completes the proof with absolute constants, including when the algorithm chooses the reported rows after every read.

For example on four labels with $S$ carrying $00,01$, $X=01$. Exchanging $01$ with $11$ leaves the reported bit on row $01$ unchanged but changes the one on $10$. A certificate for two bits can report zero and $01$ by reading $01$ at the two active positions. The general result concerns named exact reports. It does not control a rule allowed to make undetected mistakes.

## Unrestricted check at four

Run `python3 -B artifacts/hs-safe/targets.py`. This separates the permutation promise above from a game on **all** 768 labelled order-four tables. It reports minimax probe depths by number of rows requested. For the product, the input is the indicator of the indicated set. The signed policy can choose the signs after seeing the replies.

| Active columns | Task | One row | Two | Three | All four |
|---|---|---:|---:|---:|---:|
| First two | Fixed product | 2 | 4 | 6 | 7 |
| First two | Signed product | 2 | 4 | 6 | 6 |
| First two | Parity | 2 | 4 | 6 | 6 |
| All four | Fixed product | 4 | 6 | 8 | 9 |
| All four | Signed product | 4 | 4 | 4 | 4 |
| All four | Parity | 4 | 4 | 4 | 4 |

At each node the fixed answers for each word are precisely those constant across surviving tables. If no single word certifies enough rows, minimize over all nonconstant reads the worst child depth plus one. This includes inactive columns. Row permutations and negations preserve all three games up to relabelling outputs and possibly complementing their parity bits. The replay uses these symmetries to normalize histories. On full support reading one row permits copying it for the signed task, or reporting its parity everywhere. The coincidences between the signed and parity columns at four supply no general equivalence.
