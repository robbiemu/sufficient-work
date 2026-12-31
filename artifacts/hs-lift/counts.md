# An adaptive tree of real comparisons can see the same answers on every table

Use one [initial flat packet trial](marginals.md#the-physical-request) with public layout, the same public bin and $\lfloor N^{3/4}\rfloor$ extra errors. Consider **all** supplied tables for which this trial is promised, possibly after the same prior scalar transcript. A deterministic decoder can ask adaptive questions about the $N$ physical bits of a single reply. It has free computation but gets no other access during this test.

At sufficiently large orders there is a path of answers realized on **every** such table, in each of the following models.

* Fewer than $N^\alpha$ exact subset counts, for any fixed $0<\alpha<1/8$. Arbitrary integer linear forms with polynomially bounded coefficients work too.
* Fewer than $N^\alpha$ comparisons of **arbitrary real linear forms** to thresholds, for any fixed $0<\alpha<1/16$. Either tie convention is allowed at each node.

The word and witness can differ between tables. All answers along the path use the same legal word per table. In fact we construct a distribution of paths with probability $1-o(1)$ of this simultaneous property. We also give a [consequence for interleaved raw reads](#eliminating-the-comparisons-even-when-raw-reads-interleave). It does not give an inexpensive way to find a valid word, or handle arbitrary processing of all the flags.

The [class rounding argument](marginals.md#a-common-transcript-of-counts) allows about $\tfrac12\log_2 N$ worst-case counts. Here we arrange the bit errors so only a short list of real directions requires careful rounding, even for highly overlapping sets. We first give the common calculation for bounded integer coefficients. The final section explains how to treat comparisons of unrestricted precision.

## A reference experiment

Write $n=N$ in this proof and put $p=n^{-1/4}/16$. For each table use the [Gaussian experiment](marginals.md#a-common-transcript-of-counts), with formal bit vector $Y$ defined on every draw. All that is needed is
$$
 \mathbb E Y=\mu\quad\text{common},\qquad
 \operatorname{Cov}(Y)\preceq B I,\quad B=\operatorname{polylog}n,\qquad
 \Pr(\text{feasible})=1-o(1).                                      \tag{1}
$$
Indeed the public bits depend on at most two independent inputs each, with at most polylogarithmically many overlapping dependencies per bit. The test bits have the same property using independent row Gaussians. Each of these two covariance matrices has absolute row sums bounded by a polylogarithm. For a linear form on both parts, use $\operatorname{Var}(U+V)\le2\operatorname{Var}U+2\operatorname{Var}V$.

Use as reference a vector $X$ of **independent** bits with means $\bar\mu=(1-p)\mu+p\mathbf1/2$. The reference need not itself be legal.

Consider a fixed list of at most $\exp(K)$ measurement systems, each specified by

1. a set of $o(n^{3/4})$ coordinates to copy from the reference, uniformly in the list,
2. an integer matrix $A$ with $r$ rows, entries bounded by $M\ge1$ in absolute value, and $100r\ln(100nM)\le K$.

Here $\ln n\le K\le n^{1/8-\epsilon}$ for fixed $\epsilon>0$. **With probability $1-o(1)$ over $X$, every system separately admits on every table a legal word $Z$ agreeing on the specified coordinates and satisfying $AZ=AX$.** The word may depend on the system. Using one system per path includes all the queries made along that path. An exact integer tree with $q$ queries and polynomial $M$ has at most $(2nM+1)^q$ paths after padding. Thus $K=O((q+1)\ln n)$ suffices there.

## Which frequencies require matching?

Fix one system, deleting its specified coordinates. Write $a_i$ for column $i$. For $\theta\in[0,1)^r$ let $v_i(\theta)$ be $\theta^\top a_i$ reduced modulo one to $[-1/2,1/2)$. Restrictions of these vectors always use the same representative. Set
$$
 L=100K/p,\qquad e=n^{-4},\qquad
 \eta=10^{-8}/K,\qquad
 \beta=p/(1000\sqrt{BK}),
$$
taking $B\ge1$.

We may discard another $o(n^{3/4})$ coordinates so that on the remaining set $I$ there is a linear space $V$ of dimension at most $K$ with
$$
 \|P_V e_i\|\le 2\beta,\qquad
 \|v_I\|^2\le L\ \Longrightarrow\
    \|v_I\|_\infty\le\eta,\quad \operatorname{dist}(v_I,V)\le e.    \tag{2}
$$
Here $P_V$ is orthogonal projection and $e_i$ denotes a coordinate vector. Take $K$ integral.

Start with no selected frequencies, and let $R$ have as columns the previous selected vectors, always restricted to the currently remaining coordinates. Use the following operations.

* When some $v$ has squared norm at most $L$ on those coordinates and distance greater than $e$ from the span of the left singular vectors of $R$ of singular value at least $e^2$, select it. Append it to $R$ and discard all positions where this new vector exceeds $1/(4K)$ in magnitude.
* After each selection remove positions with
  $$
           [R(e^4 I+R^\top R)^{-1}R^\top]_{ii}>\beta^2
  $$
  one at a time, recomputing after each deletion. This uses the identity matrix of the column dimension.

There cannot be $K$ selections. Otherwise their $2^K$ subset sums as torus frequencies give vectors separated in Euclidean distance modulo one by at least $e/2$, using even the original list of positions. To see this, take the last differing frequency. On the coordinates present at its selection the signed sum of earlier terms has peak at most $1/4$. The new vector has peak at most $1/2$. If the combined vector wraps in any coordinate, the distance at that coordinate alone is at least $1/4$. Otherwise the projection of the earlier sum outside the indicated singular space has norm at most $e^2\sqrt K$, since its coefficient vector has norm at most $\sqrt K$. This proves separation in both cases.

For $r\ge1$ partition the parameter cube into intervals of mesh at most $e/(8rM\sqrt n)$ per coordinate. Two points in the same cell give vectors of distance at most $e/8$ modulo one. Yet at most $(1+8rM\sqrt n/e)^r<2^K$ cells are needed. At $r=0$ the claim is immediate.

The first kind of deletion costs at most $K L(4K)^2=O(K^4/p)$ sites. For the second track
$$
                     \ln\det(I+R^\top R/e^4).
$$
It starts at zero, is nonnegative and increases by at most $\ln(1+L/e^4)=O(\ln n)$ per appended column. This follows by using $RR^\top$ instead and the rank-one determinant formula. Deleting row $i$ of $R$ multiplies the determinant by one minus the displayed diagonal in the deletion test, by the same formula. So the second kind costs at most $O(K\ln n/\beta^2)$ sites. Both totals are $o(n^{3/4})$. At termination use the final singular space for $V$. Its projection diagonal is at most twice the tested diagonal, since every retained singular direction has weight at least $1/2$. Thus every short vector has peak at most $2\beta\sqrt L+e\le 0.02\sqrt{p/B}+e=o(1/K)$ by approximation in $V$, giving also the required bound $\eta$. This proves (2).

## Center the short directions

Use (2) separately on every system, before drawing $X$. With probability $1-o(1)$, simultaneously for all the systems,
$$
                    \|P_V(X_I-\bar\mu_I)\|\le 10\sqrt K .
$$
Indeed take a Euclidean $1/2$-net of the unit sphere of each space with at most $5^K$ points by packing disjoint balls of radius $1/4$. A norm above the bound gives an inner product above $5\sqrt K$ on the net. The independent bounded-variable tail bound and union over the list suffice.

Fix any such reference word, system and table. By (1) there is a feasible draw $Y$ with
$\|P_V(Y_I-\mu_I)\|\le 2\sqrt{BK}$, since the squared norm has expectation at most $BK$. Set
$$
        w=(1-p)Y_I+p\mathbf1/2,\qquad
        b=w+P_V(X_I-w).
$$
The change in any coordinate from $w$ to $b$ is at most
$2\beta(10\sqrt K+2\sqrt{BK})<p/4$. Thus every $b_i$ lies between $p/4$ and $1-p/4$ and differs from the original bit by at most $3p/4$.

Set all the discarded bits of $Z$ equal to the reference. On $I$ draw independent bits of means $b_i$. We need the probability of
$$
                        A_I(Z_I-X_I)=0
$$
to exceed the probability of spending too many errors. This last probability is $\exp(-\Omega(np))$ by the independent bit tail bound, since the discarded positions cost $o(n^{3/4})$ and $np=n^{3/4}/16$.

## Hitting the exact integer target

Use $\mathrm i=\sqrt{-1}$. By integrating each integer character, the desired probability is the integral over $[0,1)^r$ of
$$
       \Psi(\theta)=\prod_{i\in I}
       \mathbb E\exp(2\pi\mathrm i\,v_i(\theta)(Z_i-X_i)).
$$
The reduction modulo one uses the integrality of the **bits**, including the reference. A single factor has squared modulus $1-4b_i(1-b_i)\sin^2(\pi v_i)$, so
$|\Psi|\le\exp(-p\|v_I\|^2/2)$. Thus frequencies beyond squared norm $L$ can cost at most $\exp(-50K)$.

On the other frequencies the linear phase $2\pi\langle v_I,b-X_I\rangle$ has magnitude at most $2\pi e\sqrt n$ by (2) and the projection defining $b$. For the remaining centered factors the argument of each is bounded in magnitude by $100p |v_i|^3$. Indeed its real part is at least $1/2$ by the peak bound, while $|\sin u-u|\le |u|^3/6$ and $\mathbb E|Z_i-b_i|^3\le b_i(1-b_i)\le 3p/4$ bound the imaginary part. The sum of these bounds is at most $100p\eta L=10^{-4}$. Hence $\operatorname{Re}\Psi\ge0$ throughout this region.

On $[0,1/(100nrM)]^r$ for $r\ge1$ even the sum of the absolute phases of the raw bit differences is at most $2\pi/100$, so the real part is at least $1/2$. This box lies in the short region and has volume at least $\exp(-K)$. Thus the probability is at least $\exp(-K)/2-\exp(-50K)$, also valid for no equations. Since $K=o(np)$, there is an exact match within the bit budget. This proves the assertion on the list of systems.

## Converting any real comparison to a short system

Now the decoder makes $q<n^\alpha$ real comparisons for $\alpha<1/16$. Use $\epsilon_0=2^{-q-1}/n$ and consider one possible query anywhere in its tree. Write its affine score as $\sum a_i X_i-z$, with scalar real $a_i,z$. Take the smallest $\Delta\ge0$ such that
$$
              \Pr\left(\left|\sum a_i X_i-z\right|\le\Delta\right)
                           \ge\epsilon_0 .
$$
This exists on the finite cube. Except with probability at most $\epsilon_0$ the absolute score is at least $\Delta$, also when $\Delta=0$. Union over all nodes gives the latter guarantee simultaneously except with probability $o(1)$.

Call a set of positions separated if all its different choices of subsets give sums of the $a_i$ more than $\Delta/(4n)$ apart. For $\Delta=0$ this just asks that the sums be distinct. We claim that, for
$$
                     m=\lceil 4/p\rceil,\qquad
                     h=\left\lceil10\ln(100n/\epsilon_0)\right\rceil,
$$
there cannot be $m$ disjoint separated sets of size $h$.

Suppose there were. Take $\sigma=\Delta$ when positive, otherwise take $\sigma>0$ small enough that all the separations still exceed $\sigma/(4n)$. Write $S=\sum a_i X_i$ and let $G$ be a standard normal. Gaussian integration, then independence and Hölder, give
$$
 \begin{aligned}
 \epsilon_0\exp(-1/2)
 &\le \mathbb E\exp(-(S-z)^2/(2\sigma^2))\\
 &\le\mathbb E_G\prod_{j=1}^m |\phi_j(G/\sigma)|
 \le\max_{j\le m}\mathbb E_G |\phi_j(G/\sigma)|^m ,
 \end{aligned}
$$
where $\phi_j(t)$ is the expectation of $\exp(\mathrm i t S_j)$ for the sum restricted to set $j$. Other bits contribute factors of modulus at most one.

Every reference mean lies between $p/2$ and $1-p/2$. At a position of this set put $u=\sin^2(t a_i/2)$. Its contribution to $|\phi_j(t)|^m$ is at most
$$
             \exp(-mpu/2)\le 1-\tfrac34 u.
$$
Use convexity on $[0,1]$ for the last bound. The right side is exactly the characteristic function at $t$ of $a_i(B_i-B'_i)$ for two independent bits with mean $1/4$.

Multiplying and integrating, we have the upper bound
$\mathbb E\exp(-(S'_j-S''_j)^2/(2\sigma^2))$ for independent such sums on that set. Fix the second sum. Any interval of length $\sigma$ contains at most $4n+1$ possible first sums, each of probability at most $(3/4)^h$. Summing on both sides in intervals of this length gives at most
$$
            2(4n+1)(3/4)^h\sum_{l\ge0}\exp(-l^2/2)
                         <\epsilon_0\exp(-1/2).
$$
This proves the claim.

Remove disjoint such sets until none are left, marking fewer than $mh$ positions to copy exactly. On the remainder choose one maximal separated set $J$, of size less than $h$. Every remaining weight is a signed sum of weights from $J$ to within $\Delta/(4n)$ with coefficients in $\{0,1,-1\}$. Indeed adding a weight outside $J$ must give two close subset sums, exactly one using it. For weights in $J$ use the exact representation. Matching the at most $h$ integer forms given by these coefficients and copying the marked positions therefore changes the real score by at most $\Delta/4$. This preserves the reference decision including its tie rule, since either $\Delta=0$ and the score is exact or the reference margin is at least $\Delta$.

For each path combine these demands by taking the union of marked positions and stacking the integer forms. The union has size $O(q(q+\ln n)/p)=o(n^{3/4})$. Take $K=O((q+\ln n)^2\ln n)$ with a sufficiently large constant. The system list then fits all bounds since $2\alpha<1/8$. One reference satisfies both the integer matching guarantee and the margin condition. Match the system for **its own path** on each table. Induction on the questions now realizes that path.

## Why the path can be shared

Take columns of weights $1,4,5,9$ in one real comparison. At zero tolerance, $1,4,9$ already form a maximal separated set. Copying the two counts with weights $(1,0,1,0)$ and $(0,1,1,0)$ and the last bit exactly preserves the score. In particular $1100$ and $0010$ are interchangeable. The proof permits approximate relations as well when a nonzero margin is affordable. This example illustrates the compression only. The matching theorem is asymptotic.

In contrast, an **exact** real reply with weights $1,2,4,\ldots,2^{n-1}$ gives the entire word in one step. Nothing here restricts a decoder receiving that much information. No computational efficiency is assumed for the frequency selections, path list or Fourier argument.

## Eliminating the comparisons even when raw reads interleave

Consider a deterministic task on a finite family of tables. For each table specify an arbitrary nonempty set of correct outputs. An HS mask for a fixed bank and exact labelled identification are two examples. Allow any finite library of the above public trials with fresh hidden words that may be chosen independently of one another given the table. Give the algorithm **free access** to each word through the stated number and type of measurements **per word**, with the bounds valid at its order. It must succeed on every choice of legal words. It can revisit a word and interleave the measurements with arbitrary scalar reads. Assume each trial is promised throughout the family, or allow arbitrary words where unpromised.

**The minimum worst-case number of raw probes is unchanged by the whole library.** This conclusion allows unrestricted computation between probes. It also holds with a fixed extra budget of other finite-answer operations on the table, for instance exact products on bounded integers.

To delete one trial, regard the unknown instance as the table together with one fixed legal word for each **other** trial. For any remaining set of these instances and remaining allowances let $D$ be the minimum worst-case further scalar cost when the deleted word is unavailable. At a scalar read some nonempty answer class has new $D$ at least the old $D$ minus one. At an allowed operation on the other words or a budgeted product some nonempty answer class has new $D$ at least the old $D$, after decrementing the applicable budget. Otherwise asking that question first and following the optimal subtrees contradicts minimality. These statements allow a relation of correct outputs, with depth zero possible even without a single output common to every instance if other operations are available.

Simulate any proposed algorithm with the full library. Fix a deterministic rule choosing the above replies to everything except measurements of the deleted word. This leaves a deterministic tree of questions just about that word. Work with a finite tree capped at the original budgets, completing undefined or inconsistent histories by arbitrary leaves. This convention is harmless for an algorithm specified only on legal transcripts, since the input and word sets are finite.

Use the common path theorem for the deleted word. Every remaining instance at its leaf can be extended with a word realizing the path for its table. Independence of the legal choices permits this extension. With that word all the intervening answers agree too. Thus the path was legal, the output works on every remaining instance, and the final $D$ is zero. The initial $D$ cannot exceed the number of scalar reads on that path. Deleting one trial therefore costs no extra reads in optimal worst-case depth. Iterate, then use the fact that the algorithm can always ignore extra access.

This is a statement about the optimal cost, with a proof that need not find a cheap simulation in arithmetic time. It does not require a single reference path for all possible raw transcripts. The adversary first fixes its reply rule. The reference path works against that rule.
