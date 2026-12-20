# Half a column label suffices and is necessary on a flat input

Let $G=\mathbb F_2^K$, $d=2^K$, $\chi_t(y)=(-1)^{t\cdot y}$. Give a deterministic algorithm the row labels, the single all-ones bank row and scalar access to $A[t,i]=\chi_t(\pi(i))$ for a hidden column permutation. It must always return signs $s_i$ with
$$
 \max_t\left|\sum_i s_i\chi_t(\pi(i))\right|\le T=\lambda\sqrt d,\qquad
 \lambda=\sqrt{2\ln(4d)}.
$$

**The leading cost is $dK/2$.** Some absolute $C$ works for all sufficiently large $K$. Every correct algorithm, even with unrestricted computation, uses at least
$$
 dK/2-Cd\log_2 K
$$
probes with probability at least $1-\exp(-\Omega(d/K))$ on a uniform permutation. This holds also for the zero-fixing promise under its uniform distribution. A simple algorithm always uses at most
$$
 dK/2-\tfrac12d\log_2 K+O(d)
$$
probes and $O(dK)$ work. Thus the saving from half the bits is of order $d\log K$. The lower bound applies also to an [H1 selector on arbitrary raw inputs](../../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md), without contradicting its near-linear target. The upper bound uses this family.

The [positive ramp](permutations.md) has typical leading cost $dK$ and [identity cost](identity.md) with leading term $dK/4$. Its separated amplitudes help count compatible permutations. Here there are only two possible signed values. The main difficulty is charging columns that the algorithm chooses adaptively to resolve almost completely. A direct independent-label count can lose a factor $e^d$, more than all the information in the two colors.

## Upper bound

Take $h=\lceil K/2-\log_2\lambda\rceil$ and split a label into $a,b,c$ of lengths $h,h,K-2h$. Read the $h$ bits of $a$ and then the character giving $(-1)^{a\cdot b}$ in that column. Use that character value as the sign. At a row frequency the sum over $b$ is zero except for one $a$. The sum over $c$ has magnitude zero or $2^{K-2h}$. Thus the peak is $2^{K-h}\le T$. This takes at most $d(h+1)$ probes, without learning the full permutation.

## Augmenting a transcript

It suffices first to prove the bound for arbitrary permutations. On independent uniform labels, answer probes consistently, without imposing bijectivity yet. At every column $i$ the compatible labels form a nonempty affine set $C_i$. A new reply cuts it in half or leaves it unchanged. Set
$$
 M=2^{\lceil10\log_2 K\rceil},\qquad N=\sqrt d\,K^3 .
$$
When the set first reaches size $M$, reveal that column's actual label **to the counting argument only**. Call the column exposed. The algorithm still receives just its requested replies. A repeated exposed label permits us to drop the path. Use $S$ for the set of exposed labels and $h_0=|S|$ for their count. At a terminal node call a remaining column cheap if $n_i=|C_i|\ge N$, and write $l$ for their number. The other remaining columns have $M<n_i<N$.

Only count paths up to the proposed probe cutoff, discarding impossible paths and those that do not terminate by then. One can restrict throughout to nodes reached by a true permutation. Under independent labels, conditional on a node, the unrevealed labels are still independent uniform choices from their current sets. The exposed ones are fixed. The extra revelation draws a uniform point of a set of size $M$. A terminal node has independent-label probability
$$
 p_{\rm node}=d^{-d}\prod_{i\ {\rm remaining}} n_i .
$$
These products count labelled assignments even if they do not extend to permutations. The augmentation and all branch choices are deterministic functions of the assignments. If $Q$ probes were used, then
$$
 Q\ge h_0(K-\log_2 M)+(d-h_0-l)(K-\log_2 N)
 \ge \tfrac d2K+\tfrac12(h_0-l)K-O(d\log K). \tag{1}
$$

## Charging the revealed labels

All logs in the counting argument are natural. Define
$$
 t_0=\ln2-1/2,\qquad a=\eta=K^{-2}.
$$
We construct a real function $V(S)$ with $V(\varnothing)\le0$ and terminal weights $0\le f_y\le t_0$. For every affine set $C$ with $|C|\ge M$ we will have
$$
 \begin{aligned}
 \sum_{y\in C\setminus S}\exp(V(S\cup\{y\})-V(S))&\le (1+O(K^{-2}))|C|,\\
 \sum_{y\in C\setminus S}\exp(f_y)&\le (1+O(K^{-2}))|C|,\\
 V(S)+\sum_{y\notin S} f_y &\ge h_0/2-O(d/K^2).
 \end{aligned} \tag{2}
$$
The weights can depend on $S$. This is an existence argument about the count. The algorithm need not evaluate them.

Use price vectors $z\in[0,1]^d$ and put
$$
 F_S(z)=\sum_y(1-e^{-z_y})-\sum_{y\notin S} z_y.
$$
Generate a price vector by a finite word of operations starting at zero. For every affine $C$ include the letter that replaces each $z_y$ in $C$ by $\max(0,z_y-a e^{z_y})$, leaving other coordinates unchanged. One more letter moves each price by $a g(z_y)$, where
$$
 g(z)=1/2-(z-t_0)_+ .
$$
The latter lies in the box after the move, since on $z\ge t_0$ it moves toward $\ln 2$ and on $z<t_0$ it adds $a/2$. There are $D$ letters with $\ln(2D)=O(K^2)$ by listing offsets and generators. Give each length-$j$ word mass $(2D)^{-j}/2$, so the masses sum to one. Define
$$
 V(S)=\eta^{-1}\ln\mathbb E_{\rm word}e^{\eta F_S(z)}.
$$
Indeed $V(\varnothing)\le0$. Write $\mathbb E_S$ for expectation under this word law tilted proportionally to $e^{\eta F_S}$. For any one letter $L$, appending it is injective **on words**, with new mass $1/(2D)$ times the old mass. Thus
$$
 \mathbb E_S e^{\eta(F_S(Lz)-F_S(z))}\le 2D,\qquad
 \mathbb E_S [F_S(Lz)-F_S(z)]\le \eta^{-1}\ln(2D). \tag{3}
$$

For a letter decreasing prices on $C$, Taylor's inequality gives
$$
 F_S(Lz)-F_S(z)\ge
 a\left(\sum_{y\in C\setminus S} e^{z_y}-|C|\right)-O(a^2|C|).
$$
The second derivative has magnitude at most one. At a clamped coordinate in $S$, the linear loss is at most $a$. At a clamped coordinate outside $S$, the function increases and $a(e^{z_y}-1)=O(a^2)$. Hence by (3) the expected sum of $e^{z_y}$ on $C\setminus S$ is at most $(1+O(K^{-2}))|C|$, using $\ln(2D)/(a\eta M)=O(K^{-4})$.
For $y\notin S$,
$$
 V(S\cup\{y\})-V(S)=\eta^{-1}\ln\mathbb E_S e^{\eta z_y}
 \le\mathbb E_S z_y+O(\eta)
$$
by boundedness, giving the first line by Jensen.

Use a second tilt $\eta'=K^{-4}$ for the terminal weights, denoting its expectation by $\mathbb E'_S$. Set $f_y=\mathbb E'_S\min(z_y,t_0)$. The same bound for the expected sum holds under this tilt, since $\ln(2D)/(a\eta' M)=O(K^{-2})$. This gives the second line of (2) by Jensen. Using two tilts matters. Convexity of $\ln\mathbb E_{\rm word}\exp(v F_S)$ as a function of $v$ gives
$$
 V(S)\ge (1-\eta'/\eta)\mathbb E'_S F_S
          +\eta^{-1}\ln\mathbb E_{\rm word}e^{\eta' F_S}
       \ge\mathbb E'_S F_S-O(d/K^2)
$$
because $|F_S|\le d$. With just one tilt the inequality between the log average and the tilted expectation would go the wrong way.

Use the last letter in (3) at $\eta'$ and Taylor's inequality again. With $I_y=1_{y\in S}$,
$$
 \mathbb E'_S\sum_y (e^{-z_y}-1+I_y) g(z_y)
 \le O(ad)+\ln(2D)/(a\eta')=O(d/K^2).
$$
For $0\le z\le1$ and $I=0,1$,
$$
 1-e^{-z}-(1-I)(z-t_0)_+-I/2
 \ \ge\ -(e^{-z}-1+I)g(z). \tag{4}
$$
The difference between the two sides is $(1-e^{-z})/2-e^{-z}(z-t_0)_+$. This is nonnegative because the tangent to $(e^z-1)/2$ at $\ln2$ is $z-t_0$. Summing (4) and taking expectations proves the last line of (2).

At each exposure the first inequality in (2) bounds the expected multiplier for $e^{V(S)}$ by $1+O(K^{-2})$ under independent sampling, with paths of repeated labels dropped. There are at most $d$ such draws. At all other branches this factor is unchanged. Equivalently divide by this upper bound once per exposure to get a nonnegative supermartingale. Stopping at the cutoff therefore gives
$$
 \sum_{\rm counted\ nodes} p_{\rm node}\exp(V(S))
 \le \exp(O(d/K^2)). \tag{5}
$$

## Counting at a terminal node

Fix a node reached by a permutation $\pi$. There are $N_0=d-h_0$ unexposed sites and as many unused labels. Let $B$ count perfect matchings between them allowed by $y\in C_i\setminus S$. Each such matching, with the exposed labels reinserted, has exactly the same augmented transcript and returned signs.

Color every label $y$ by $b_y=s_{\pi^{-1}(y)}$. Since the reference permutation passes, the unnormalized Walsh transform of $b$ has all entries bounded by $T$. Hence on every affine flat $C$,
$$
 \left|\sum_{y\in C}b_y\right|\le T. \tag{6}
$$
Indeed its indicator is a signed character expansion with sum of absolute coefficients one. At a cheap site there are at most $(n_i+T)/2$ labels of its own color in the full $C_i$. We must handle transitions that change color as well.

### Walks of compatible matchings

Use the assignment potentials from [the ramp proof](permutations.md#2-the-common-mask-gives-potentials-on-allowed-edges) on the unexposed sites, allowing arbitrary bijections instead of fixing zero. The contribution of the exposed sites is constant for a fixed row, so differences of matching scores are at most $2T$ as before. Concretely, for each row frequency $t$ take dual potentials majorizing $s_i\chi_t(y)$ on allowed edges, tight on an optimal matching. Let $e_{iy}$ be the mean slack over all $t$. Every perfect matching has total $e$ at most $2T$. A Walsh coefficient of each nonnegative slack has magnitude at most its mean. Subtracting the coefficients for edges $i\to\pi(j)$ and $j\to\pi(j)$ gives vectors $U_i$ satisfying
$$
 \|U_i-U_j-(s_i-s_j)\mathbf e_{\pi(j)}\|_\infty\le 2\tau
$$
whenever both slacks are at most $\tau$. Here $\mathbf e_y$ denotes a coordinate vector, and the label potentials cancel. Call such transitions $i\to j$ good. Take $R=K^3$, $\tau=1/(10R^2)$. Each matching has at most $4T/\tau$ bad transitions, counting also the slacks of the reference.

For any good walk of length at most $R$ from $i$ to $j$, the difference $U_i-U_j$ equals the sum of the main terms on the walk up to $2R\tau<1$ in each coordinate. Each main term is zero or has a single entry of magnitude two. Any return to a target already visited (including the start) has zero main term. Telescope from the preceding visit to it and inspect its coordinate. Only the last edge can contribute there.

Consequently, for a good continuation from a site $i$ to a specified endpoint $j$, there is **at most one possible next target of the opposite color**. If it is $v$, then $|(U_i-U_j)_{\pi(v)}|>1$. Every continuation must visit $v$. If another continuation took the first edge across colors to $w\ne v$, truncate its continuation at the first visit to $v$. It would force $|(U_i-U_v)_{\pi(w)}|>1$, contrary to the single good edge $i\to v$.

Give each ordered list of $R$ compatible matchings one walker starting at every remaining site. At each layer the walkers use that matching to move to their next sites. Record their endpoints and which walkers ever take a bad edge, at cost at most $d(K+1)$ bits. At most $4RT/\tau$ walkers are flagged. The choices at each layer must themselves be a perfect matching. Once the preceding layers have been reconstructed, at any unflagged cheap site the choices lie in the labels of its own color plus at most one other label. This follows from the known endpoint and the preceding uniqueness argument. At other sites we may allow all compatible labels.

### The factorial correction

In a layer give each allowed edge into label $y$ the weight $e^{f_y}$. Denote its row sums by $w_i$. Every perfect matching has the same weight $\exp(\sum_{y\notin S} f_y)$. All edge weights are at most $e^{t_0}$.

For clarity, the number of matchings in this layer is at most
$$
 \exp\left(-N_0-\sum_{y\notin S} f_y\right)
 \prod_{i\ {\rm remaining}}\left(w_i+O(\ln(2d))\right). \tag{7}
$$
Independently retain each possible edge with probability its weight divided by $e^{t_0}$. For a zero-one graph of row degrees $r_i$, Brégman's inequality bounds its number of matchings by $\prod_i (r_i!)^{1/r_i}$, with zero factor for degree zero. To see this, reveal a uniform perfect matching in a uniformly random row order. The entropy at each reveal is bounded by the expected log number of unused neighbors. Given a matching, the row's place among the rows matched to its neighbors is uniform, giving the log of the claimed factor. The graph with no matching already satisfies the bound. By integration of $\ln x$, each factor is at most $(r_i+O(\ln(2d)))/e$. Take expectations, using independence between rows. Each matching of the original graph survives with probability $\exp(\sum_{y\notin S} f_y-N_0t_0)$, proving (7).

By (2) every row sum is at most $(1+O(K^{-2}))n_i$. For an unflagged cheap site, (6) gives the stronger
$$
 w_i\le e^{t_0}\left((n_i+T)/2+1\right)
 \le e^{-1/2}(1+O(K^{-2}))n_i.
$$
The factor $e^{-1/2}$ follows from the specific cap $t_0$. Since every remaining $n_i>M$, the logarithmic additions in (7) cost at most $O(d/K^2)$ in the log. The flagged sites cost at most $O(RT/\tau)=o(d/K^2)$ in missed improvements per layer. Multiply the bounds for the layers for each endpoint record. There are $B^R$ lists, so after taking logs and dividing by $R$, the endpoint record adds at most $O(d/K^2)$. Thus
$$
 \ln B\le
 \sum_{i\ {\rm remaining}}\ln n_i-N_0-\sum_{y\notin S} f_y-l/2+O(d/K^2).
$$
This holds also when there are no remaining sites.

## Finishing the count

The uniform permutation probability of the node is $B/d!$. Using $d!\ge(d/e)^d$, (2) gives
$$
 \frac{B}{d!}\le p_{\rm node}
 \exp\left(V(S)+(h_0-l)/2+O(d/K^2)\right).
$$
For $Q\le dK/2-Cd\log_2 K$ with sufficiently large $C$, (1) gives $l-h_0\ge d/K$. Sum the last display with (5) to get at most $\exp(-\Omega(d/K))$. In the zero-fixing version we may reveal column zero first with $K$ probes on the unrestricted family and count only the branch where its label is zero. Conditioning costs a factor $d$, absorbed by the exponential bound.

An upper bound for the promised family uses the row meanings. The lower bound uses correctness on every permutation consistent with a transcript, including rare ones. It places no requirement on randomized selectors with a failure probability. The analytic weights are only in the counting proof.
