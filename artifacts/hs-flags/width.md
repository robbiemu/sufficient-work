# A limit even for nonlinear decoding on coupled coefficient sets

The [coefficient budget](budget.md) treats arbitrary errors absorbed by a fixed synthesis map. One might impose further linear equations on its coefficients, take many simultaneous lifts of the same hidden vector and use a nonlinear decoder that detects inconsistent reports. Here is a related obstruction that covers all three changes at once. It does not assume expansion, sparsity, a constructive encoder, or a linear decoder.

## Model for one refinement

Let $V$ be **any** linear subspace of $\mathbb R^M$, let $P:V\to\mathbb R^n$ be linear, and put
$$
          \mathcal B=P(V\cap [-1,1]^M),\qquad
          [-1,1]^n\subseteq\mathcal B\subseteq[-G,G]^n .
$$
The hidden data may have many representations. Even the rule choosing one representation in the proof can be nonlinear.

A single call reports magnitude flags at $M$ affine values $a_i+w_i$, where $w\in V$ is boxed and $a$ is fixed. The band is clear at magnitude at most $\tau$ and set at magnitude at least $2\tau$. At most $E$ additional errors are allowed, $1\le E\le M$. Given the bits, output a center whose translate of $\gamma\mathcal B$ contains $Pw$, for **every** allowed $w$ and **every** legal report. The center may depend arbitrarily on the bits and on all public data. The only hidden information received is the report.

A change of variables allows a common known scalar factor on the measurements, with the corresponding change in $\tau$. If the target is $Pw/t$ and the desired new radius is $1/2$ at an allowed scalar $t>0$, take $\gamma=t/2$ in the statement for $Pw$. Independent linear measurements whose values all fit the box can be included as further coordinates of $V$. For example simultaneous representations $P_j w_j=y$ are imposed by taking the subspace on the concatenated $w_j$ defined by these equalities. Then $\mathcal B$ is an intersection. Differences at several centers can be measured on the same input by using tied copies.

For integer $b\ge2$ let $h=\lfloor\log_b n\rfloor$. For every $0<\gamma<1$ a necessary condition is
$$
            1\ \le\ G\left(\gamma+\sqrt{\frac{112 M}{b E\tau^2}}\right)^h.
                                                                    \tag{1}
$$

Consequently, if $G$ and $1/\tau$ are at most polylogarithmic in $n$ then

* for any fixed $\gamma<1$, $E/M$ cannot be as large as an inverse polylogarithm,
* for $\gamma\le(\log n)^{-a}$ with fixed $a>0$, $E/M\le n^{-\epsilon'}$ for some fixed $\epsilon'>0$.

For the first assertion use the smallest integer $b\ge2$ and $b\ge448 M/((1-\gamma)^2E\tau^2)$. The factor in parentheses is at most $(1+\gamma)/2$ and if $M/E$ were polylogarithmic, $h$ would be $\Omega(\log n/\log\log n)$. For the second weaken the guarantee to $\gamma=(\log n)^{-a}$, then take $b$ the smallest integer at least two and at least $112 M/(\gamma^2 E\tau^2)$. The factor is at most $2\gamma$, so $h$ is bounded. Now $b>n^{1/(h+1)}$, forcing the power saving.

## A short vector cannot move the center far

Whenever $w\in V$ is boxed and $\|w\|^2\le E\tau^2/16$, there is a common report for $w$ and $-w$. Indeed off at most $E$ indices the two values differ by at most $\tau/2$. Their magnitudes cannot force opposite answers. On the remaining indices allow errors. Thus
$$
             \|w\|^2\le E\tau^2/16,\quad w\in V\cap[-1,1]^M
                       \ \Longrightarrow\ Pw\in\gamma\mathcal B.     \tag{2}
$$
This follows by subtracting two points in the translated body and dividing by two. It is essential that the same decoder handle both possibilities. The proof from here on only uses (2).

## How the body is seen by random signs

For $S\subseteq[n]$ and independent fair signs on $S$ let
$$
        f_S(\sigma)=\max_{y\in\mathcal B}\sum_{i\in S}\sigma_i y_i,
        \qquad W_s=\max_{|S|=s}\mathbb E f_S/s .
$$
We have $1\le W_s\le G$ from the two boxes. Also
$$
                     \mathbb E f_S^2\le7(\mathbb E f_S)^2 .          \tag{3}
$$
For completeness let $R$ be the largest Euclidean norm on the specified coordinates of a point of $\mathcal B$. For a fixed point attaining $R$, its signed sum $Z$ has second moment $R^2$ and fourth moment at most $3R^4$ by expansion. Thus $\mathbb E f_S\ge\mathbb E|Z|\ge R/\sqrt3$ by symmetry and Hölder. Let $\sigma^i$ flip bit $i$. Expanding in Walsh characters gives
$$
 \operatorname{Var} f_S\le\tfrac14\sum_i\mathbb E(f_S(\sigma)-f_S(\sigma^i))^2
     =\tfrac12\sum_i\mathbb E(f_S(\sigma)-f_S(\sigma^i))_+^2 .
$$
Indeed each nonconstant character's squared coefficient is counted at least once, and each difference has symmetric law. Evaluate a maximizing point $y(\sigma)$ also at $\sigma^i$. The positive difference is at most $2|y_i(\sigma)|$, giving variance at most $2R^2$. This proves (3).

## Restricting to a random block

Take $S$ of size $bs$ and split into $b$ disjoint blocks $I_j$ of size $s$. For each sign choice take a boxed $w(\sigma)\in V$ realizing the maximum in $f_S$ under $P$. We can take $w(-\sigma)=-w(\sigma)$, so the mean is zero. Write
$$
                      w_j=\mathbb E[w\mid\sigma|_{I_j}].
$$
Each conditional expectation is still a boxed member of $V$. They are pairwise orthogonal as random vectors in mean square, since they depend on disjoint signs and have mean zero. Moreover $\mathbb E\langle w,w_j\rangle=\mathbb E\|w_j\|^2$. Expanding the square of $w-\sum_j w_j$ therefore gives
$$
                 \sum_j\mathbb E\|w_j\|^2\le\mathbb E\|w\|^2\le M .
$$
Call a block bad at a sign choice if $\|w_j\|^2>E\tau^2/16$, with probabilities $p_j$. Then $\sum_j p_j\le16M/(E\tau^2)$. By linearity,
$$
 \mathbb E f_S
   =\sum_j\mathbb E\sum_{i\in I_j}\sigma_i (Pw_j)_i
   \le\sum_j\left(\gamma\,\mathbb E f_{I_j}
                  +\mathbb E[1_{\text{bad }j} f_{I_j}]\right).
$$
Here we used (2) on good blocks. Cauchy–Schwarz and (3) bound the final expectation by $\sqrt{7p_j}\,s W_s$. Dividing by $bs$ and maximizing over $S$ gives
$$
            W_{bs}\le\left(\gamma+\sqrt{112 M/(bE\tau^2)}\right)W_s .
$$
Iterate from $s=1$ through $b^h$ to get (1).

## What this excludes

For the simple cube itself with $P=I$ and $E\ge1$, a single undetected coordinate can already defeat every contraction. Nonlinear choices of representations might seem to prevent this example by making each coordinate expensive separately. The conditional expectations above test many such choices jointly, without requiring a linear choice of representation.

The result concerns a **uniform, report-only** refinement for arbitrary hidden data in the body. In the [power-saving proof](lift.md), one can also have a restriction $y\in\mathcal F$ specific to the supplied table. A decoder may draw additional information from that table, exploit the geometry of $\mathcal F$, or bypass the requirement for all hidden points by moving to a different feasible point. The proof does not preclude any of those strategies. In particular it is no lower bound on HS. The [fixed-action experiment](fixed.md) permits a polynomial $G$ and draws a conclusion about a fixed quantity, so is consistent with this obstruction.
