# Knowing every score can be worth almost nothing for the direction verdict

Here the readout top 16 and full top 16 can differ by **one exchange**. Give the predictor all scores, all memberships, the exact readout gradients, true query vectors and true candidate lengths. On every completion considered here, all update cosines are either **above 0.998 or below 0.15**. Could the predictor certify cosine at least 0.8 on a substantial fraction of every good panel by inspecting 63 of the 64 full gradients?

**No.** With false assurance bounded by $\alpha$ on every bad panel, the best uniform approval probability over good panels in this class is $\alpha$ at every cap below 64. This is a minimax result over a union of finite libraries. The finite version is quantitative. Even with only three possibilities on each of the first 63 rows and 129 on the last, $\alpha=5\%$ limits the guarantee to $7.08\%$. With 257 possibilities on each of the first 63, the limit drops below $5.0004\%$. The predictor may know the whole library except which panel is in force.

The wide gap concerns **angles**. The centered updates can be very small, and the construction uses exact real coordinates. No uniform lower bound on update lengths is imposed. The [local theorem](no-early.md) has a different tradeoff. It fixes one public state and allows arbitrarily small angular gaps.

## What the predictor sees

Use the [three-query score construction](three-queries.md) at $n=64,k=16,C=4096$ with the score scale specified below. There are 63 attainable sets $S_j$. Each pair can arise as the readout and full selections of one mixture, with strict cutoff. Fix any distinct pair and call one endpoint $a$. The pair and the actual request can be announced before any probing. Other requests are incidental. Write $c_{ij}=\mathbf1_{i\in S_j}-1/4$, $V=(c_{ij})$ and $A=(V^+)^\top$. Then $V^\top A=I$, every column of $V$ sums to zero and
$$
                \max_i\sum_j|A_{ij}|=1923/16<121.
$$
The [integer inverse](three_check.py) verifies the last identity. The prescribed block $P_i$ consists of the readout and query coordinates of candidate $i$ from §3 there. Its squared length is at most $2\epsilon^2$. All of $P$ can be given for free. A probe returns one whole candidate gradient. A sum over unseen gradients or reading their generating weights directly is outside this protocol.

For any integer $R\ge1$ choose
$$
 B=2^{-42}/R,\quad \kappa=2^{-54}/R^2,\quad M=\kappa/8,\quad
 \epsilon=2^{-80}/R^2,\qquad
 t_j=\begin{cases}M&j=a,\\ B&j\ne a.\end{cases}
$$
Add three orthonormal hidden axes $e,u,w$ to the prescribed block. For an integer $z_i$ with $|z_i|\le R$ return
$$
 g_i(z_i)=P_i+(At)_i e+\kappa\,\frac{z_i}{c_{ia}}u+\sqrt{1-D_i}\,w,\qquad
 D_i=\|P_i\|^2+(At)_i^2+\kappa^2 z_i^2/c_{ia}^2 .
$$
All candidate norms are one. Each response determines just its local integer and depends only on that integer and public data. The added axes are orthogonal to the readout and all queries. The same-function logistic realization from §3 applies, with twice the logit scale for exact unit gradients. Explicitly on input $i$ use logit $2r^\top(h_i+(w_0^\top b_i)e_*)$ where $h_i$ is the readout, $b_i$ the rest, $e_*$ a spare readout coordinate, $r=e_*$ and $w_0=0$. With label zero the gradients in $r,w_0$ are exactly $h_i,b_i$. The same holds for the three fixed queries. The table is hidden and its parameter gradient is zero. Every assignment has the same zero logits.

## The geometric reason

Let $x_j=\sum_i c_{ij}g_i(z_i)$ and $S=\sum_i z_i$. Then
$$
 x_a=M e+\kappa S u+\eta_a,\qquad
 x_j=B e+\kappa\sum_i c_{ij}(z_i/c_{ia})u+\eta_j\quad(j\ne a).
$$
The errors $\eta_j$ are orthogonal to $e,u$. The constant part of the $w$ coordinate cancels and $1-\sqrt{1-D_i}\le D_i$. Using $\sum_i |c_{ij}|=24$,
$$
  D_i\le 2\epsilon^2+(121B)^2+16\kappa^2 R^2<1,\qquad
  \|\eta_j\|\le E=24(2\epsilon+2\epsilon^2+(121B)^2+16\kappa^2 R^2)<M/300 .
$$
For $j\ne a$ the whole transverse part has length at most $96\kappa R+E <0.024B$. Thus all comparisons away from $a$ have cosine at least $(1-0.024^2)/(1+0.024^2)>0.998$. When $S=0$ the same lower bound holds on the incident comparisons. Otherwise the normalized $e$ component of $x_a$ is at most $M/\kappa=1/8$. Every incident cosine is then less than $1/8+0.024<0.15$ by Cauchy–Schwarz. There are no zero updates. In particular the announced request passes exactly when $S=0$.

A single squared norm $\|x_a\|^2$ separates the two answer strings at $\kappa^2$. Acquiring such an aggregate may touch all 64 rows. Counting **individual** rows is essential here.

## The finite experiment

Let $L\ge1$ be an integer and $R=63L+1$. For $i<64$ take $z_i$ in $[-L,L]\cap\mathbb Z$ using one-based row numbers. Let $z_{64}=s-\sum_{i<64}z_i$ with $s=0$ on good inputs and $s=\pm1$ on bad inputs. These are all the promised panels. For a cap $b$ let $p_b$ be the supremum, over rules with the given risk bound, of the minimum probability of approval over good panels.

For $0<\alpha\le1/4$ and $2\le b\le63$ we have
$$
 \boxed{\displaystyle
 \frac{\alpha}{1-(126L+1)^{-2}}
 \ \le\ p_b\ \le\
 \min\!\left(1,\frac{\alpha}{\cos(\pi/(2L+2))}\right).}
$$
Thus the advantage over blind approval has order $\alpha/L^2$ uniformly in these caps. The upper bound works for every $\alpha\in[0,1]$. Also $p_0=p_1=\alpha$ and $p_{64}=1$. Taking all $L$ gives the sharp minimax claim, even if $L$ is announced. Conversely when $L$ is fixed, two probes already buy a strictly positive advantage.

**Upper bound.** Give the first 63 integers independent masses proportional to
$$
       h(j)=\cos(j\theta),\qquad \theta=\pi/(2L+2).
$$
Use this law with $s=0$ on one side and with an independent fair sign $s$ on the other. Set $h(\pm(L+1))=0$. The average of $h(j-1),h(j+1)$ is $\cos(\theta)h(j)$ throughout the interval, including the endpoints.

Fix the private coins and pad the probes to exactly 63 distinct IDs, preserving the decision. A realized stopped path fixes the omitted ID and the 63 observed values. Matching those values reproduces the path. If the last ID is omitted, the probability of the path is identical under the two laws. If ID $i<64$ is omitted, a good path determines its integer $j$ via the zero sum. The corresponding two possible bad inputs need $j-1,j+1$ there. Out-of-range choices contribute zero. Thus on every good path the bad law puts at least $\cos(\theta)$ times its probability. Sum over approval paths and average over the coins. A worst-case false assurance cap on individual bad inputs also caps this bad average. The good average upper bounds the minimum good approval. This proves the result even for numerical adaptive policies. In particular the worst two-sided error is at least $\cos(\theta)/(1+\cos(\theta))$.

**Lower bound.** Set $r_i=L$ for the first 63 IDs and $r_{64}=R$, with $H=\sum r_i=126L+1$. Draw two IDs independently with replacement proportional to $r_i$. Probe a repeated ID once. With $T_i=z_i/r_i$, approve with probability
$$
              \frac{\alpha}{1-H^{-2}}(1-T_iT_j).
$$
This lies in $[0,1]$ in the stated range. The expectation of the product on any fixed input is $S^2/H^2$. Therefore every bad input has risk exactly $\alpha$ and every good one receives the displayed guarantee.

**One probe.** Set all coordinates except 1 and 64 to zero. Give equal mass to $(0,0),(1,-1)$ for these two entries on good inputs and to $(1,0),(0,-1)$ on bad inputs. Their individual marginals coincide. A coin attains the common bound. Reading everything decides the sum.

## Cost and scope

Truncating any rule to count approval **only before** its 64th row gives the same upper bound on worst-case guaranteed early approval. Thus over the union, coverage $\beta$ on every good panel costs at least $(\beta-\alpha)_+$ in worst-case probability of reading all 64 on a good panel. A blind coin plus an exact full test attains this, and the optimal worst expected count is $64(\beta-\alpha)_+$. For $\beta=1,\alpha=1/20$ this is 60.8. The stronger requirement of always approving direction-good **distinct-list** cases explains the difference from [perfect-set coverage](../probes/same-function.md).

This is a controlled obstruction to distribution-free direction diagnosis after scoring. No lower bound on the prevalence of small updates, the cost of learning scores, or the performance of a method on pretrained gradients follows. The decision changes if one can rule out tiny centered sums before the audit.

[Checker](wide_gap.py) · [Output](wide-gap.txt). Run `python3.11 -B artifacts/tc-followup/information/wide_gap.py`. The checker verifies the geometry bounds uniformly in $R$, rational bounds on the numerical ceilings and small finite omission examples.
