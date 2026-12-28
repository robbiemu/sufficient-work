# Two fixed one-bit sources can agree at every moment order

A source can hide which private signs the weight encoder can predict. That can affect the optimum even on a bounded ternary grid at a fixed rate. In the unbounded-source example below, **the same two laws** have every ordinary joint moment equal, the same individual marginals and the same joint list of specified singular values. They have different optimal distortions. The better law for a joint encoder is the worse law for separate encoders.

There are two different strengths to the statement.

* **Bounded data.** At every finite order there are two finite laws with inputs in $[-1,1]$, matching through that order, whose separate optima are **$7/16$ apart** at the same second budget $1/2$. This is a uniform obstruction even to approximating the first price from those summaries. The pair changes with the order.
* **All moments at once.** With unbounded inputs, but still a one-bit message, fixed finite reconstruction grid and finite moments of every order, a single pair works. The first optima differ under **both** information contracts, in opposite directions. A two-dimensional version matches even mixed moments with the specified singular values.

These strengthen the [finite-order separation](../../tc-overnight/shared/theory/one-bit-moments.md) in different ways. The earlier bounded result also separates **joint** optima exactly at the second floor. The new bounded separation concerns the separate encoder at a larger ceiling.

## The one-bit contract

Let $R$ be a fair sign independent of $(Z,S)$ with $S=\pm1$, $Z\ge3/4$. Put $T=T(Z)\ge Z$ with finite second moment. The three inputs and two products are
$$
 (X,Y_1,Y_2)=(RZ,S,T/Z),\qquad (F,G)=(RZS,RT).
$$
Use three fixed public nonempty books of ternary scalars $\{-1,0,1\}$ with cardinality product at most two, including unused combinations. Optimize all books and allocations. Each draw sends at most one bit. Decode $(UV,UW)$ with the very same $U$. The books need at most four public ternary entries and the split. No transforms, scale, flags, shared decoder randomness or other information. The source amplitudes can exceed the ternary grid in the second experiment. The encoder can observe the original amplitudes. Distortion is against the **unclipped** targets. Forcing clipping before observation or nearest encoding of every input changes this problem.

Measure expected squared errors $D_1,D_2$. Minimize the first under the hard bound $D_2\le B$ on the second expectation. A joint sender sees everything and may use source-independent private coins. Under separate encoding each index sees only its own input, with source-independent private or shared coins. Books cannot vary with the coins. All probabilities are exact. There is no runtime or trained-data claim.

### The law of the sign reversals prices every budget

Set $d_1=\mathbb E(1-Z)^2,\ d_2=\mathbb E(1-T)^2$ and
$$
 \mu=\mathbb E Z,\quad H_1=2\mu-1,\quad H_2=2\mathbb E T-1,\quad
 C=4\mathbb E[Z\mathbf1_{S=-1}],\quad Q=4\mathbb E[T\mathbf1_{S=-1}].
$$
Assume
$$
          0<C\le H_1,\qquad 0<Q\le H_2,\qquad 2C+Q\le4\mu.           \tag{1}
$$
This argument covers arbitrary laws on the stated real inputs and measurable encoders. The least possible $D_2$ is $d_2$, including with separate senders. Write $b=B-d_2$. For $b\ge0$ the joint optimum is
$$
 \boxed{d_1+C-
 \max_{\substack{0\le f(Z)\le1\\4\mathbb E[T\mathbf1_{S=-1}f]\le b}}
                 4\mathbb E[Z\mathbf1_{S=-1} f] .}                 \tag{2}
$$
Spend on the greatest ratios $Z/T$ first among reversals and split a tied level as needed. Take a quantile under the finite measure $4T\mathbf1_{S=-1}\,d\Pr$ pushed forward to the ratio and include the indicated part of its level set. This works even if there is no greatest ratio. The threshold is optimal by multiplying the difference of two spending rules by the difference between the ratio and the threshold. Use all reversals when $b\ge Q$.

For separate senders there are two useful cases.

1. If $S$ is a function of $Z$, the price is again (2).
2. If $S$ is independent of $Z$ with $\Pr(S=-1)=1/8$, the price is $d_1+C$ at every feasible budget.

**Proof.** For magnitude $z\ge3/4$ the best ternary reconstruction has the right sign and magnitude one. A zero costs $2z-1$ extra, a wrong sign $4z$ extra. These facts give pointwise lower bounds for both tasks. Use $U\in\{-1,1\}$ and fixed $V=W=1$. Sending $R$ attains $(d_1+C,d_2)$. Switching the sign on the indicated fraction of reversals gives (2). A uniform fraction $\min(1,b/Q)$ alone guarantees first excess at most $C(1-b/Q)_+$. When $S$ is known from $Z$ the shared sender can perform all switches before seeing either private input.

To prove optimality it remains to exclude every other allocation at $0\le b<Q$.

* A constant first product costs at least $H_1$ extra by symmetry. A constant second product costs at least $H_2$ extra. These alternatives cover a singleton shared book and either private word being zero for a two-word shared book.
* If the two shared words miss a sign, each task loses at least half its $H_i$ since that target sign is unavailable half the time at each magnitude. This requires $b\ge H_2/2\ge Q/2$. The uniform fraction above then costs at most $C/2\le H_1/2$ extra on the first task.
* With both signs and opposite private orientations, the products disagree whenever the targets agree. Since $T\ge Z$, the summed excess is at least $4\mu-C$. Thus the first excess is at least $4\mu-C-b\ge C$ by (1).
* With matching private signs one may always predict the correct common sign on agreements. The only remaining decision is on a reversal. Averaging any switching probability over $R$ gives exactly the variable $f$ in (2).

For separate encoders in case 2, a singleton shared word makes the first prediction independent of $R$ even given $Z,S$, so its loss is at least $\mathbb E Z^2=d_1+H_1$. With a two-word shared book the first prediction sees $X$ and coins alone. Its conditional target mean is $(3/4)X$, whose magnitude is at least $9/16>1/2$. The best ternary decision is $R$. This gives the second claim.

## Two laws from one distribution on magnitudes

Use two disjoint probability laws $P_0,P_1$ for $Z$ matching the powers needed below. Give both experiments the marginal $(7P_0+P_1)/8$. In law **A** take reversal independently with probability $1/8$. In law **B** reverse exactly on the support of $P_1$. Under B the shared encoder therefore knows $S$ from $|X|$. The two laws agree in the marginal of $S$, each input marginal, each product marginal and the joint law of the magnitudes of all five variables, including the singular values of their separate matrices and the two horizontally concatenated products. This uses the fair $R$. There is no assertion that the signed products have the same joint law.

For any matched exponent $j$, $\mathbb E[Z^j\mathbf1_{S=-1}]$ agrees too. With $T=Z$ or $T=Z^2$, every monomial of the input and target entries is a constant times $R^a S^b Z^j$. This is how the needed joint moments follow.

### Bounded example at every finite order

For any requested degree $s$ use $m=\max(3,s+1)$. Let $I$ have binomial law with $m$ fair trials and put
$$
             Z=3/4+I/(4m),\qquad T=Z.
$$
Take $P_0,P_1$ by conditioning on even and odd $I$. They give equal integrals to all polynomials of degree below $m$, since the alternating binomial sum is an $m$th finite difference. The spectra of $[Y_1,Y_2]$ and $[F,G]$ are $\sqrt2$ and $\sqrt2 Z$, so even all mixed moments with these values through degree $s$ agree. The two laws have
$$
 \mu=7/8,\quad H_1=H_2=3/4,\quad C=Q=7/16,\quad
                    d_1=d_2=(1+1/m)/64 .
$$
Thus (1) holds. Jointly the answer in both laws is $d_1+(7/16-b)_+$. Separately A keeps $d_1+7/16$ and B gets the joint answer. In particular at $B=1/2$ the separate optima are $7/16$ apart, so even an approximate price inferred only from these summaries must err by at least $7/32$ on one law. Exact access to the magnitude matters. The atom spacing decreases with the order.

One may even keep a **single bounded marginal law for $Z$** at all orders. Let $Z=7/8+\cos(\Theta)/8$ with a uniform angle on a full period. Reverse in B when $\cos(m\Theta)\ge\cos(\pi/8)$. This is a measurable function of $Z$ by the multiple-angle identity. The event has probability $1/8$. Invariance under shifts by $2\pi/m$ makes its indicator orthogonal to every nonconstant Fourier frequency of absolute value below $m$, by averaging the geometric series. This gives the same moment matching and price gap with $d_1=d_2=3/128$. The indicator changes with $m$. Since all the variables are bounded, matching all polynomial moments on one fixed pair would instead give the same joint law by polynomial approximation on a compact box.

## A single pair at every order, with overload

Take a positive law on the nonnegative integers with probability generating function
$$
 A(x)=\prod_{j=0}^{\infty}\frac{1+2^{-j}x}{1+2^{-j}} .
$$
This uses the classical discrete moment construction in [Ostrovska and Turan, equations (2.3)–(2.5)](https://arxiv.org/pdf/1808.03086#page=4). The argument here is short. The unnormalized product converges uniformly on bounded disks since $\sum 2^{-j}<\infty$. Its power coefficients are positive by expansion, and normalization gives total mass one. Equivalently draw independent Bernoulli variables with probabilities $1/(2^j+1)$ and sum them. The sum $I$ is finite almost surely by its finite expectation. For $W=2^I$,
$$
 \mathbb E[(-1)^I W^k]=A(-2^k)=0,\qquad
 \mathbb E W^k=A(2^k)=\prod_{i=1}^k(1+2^i)\quad(k=0,1,\ldots).
$$
The first identity follows from the factor with $j=k$, the second by cancellation. Thus both parities have probability $1/2$ and agree on every power of $W$. This is an instance of moment indeterminacy. The application to the optimum and the information available at one shared bit is the point here.

For any $0<a\le1$ take $Z=1+a(W-1)$ and $T=Z^2$. Define $P_0,P_1$ by even and odd $I$ as above. Now $Y_2=Z$ and all the ordinary joint moments of inputs and products agree between A and B at once. Each law has finite moments of every order. With $a$ fixed this is **one pair**, independent of the requested order. Calculation gives
$$
 \mu=1+2a,\quad \mathbb E T=1+4a+10a^2,\quad
 C=\mu/2,\quad Q=\mathbb E T/2,\quad
 d_1=10a^2,\quad d_2=40a^2+392a^3+1834a^4 .
$$
These obey (1), using $1+4a+10a^2\le6(1+2a)$. The optimal gain per unit of second excess is $1/Z$ on each reversal. In A the first available reversals occur at $Z=1$. In B they start at $Z=1+a$. Both initial levels can absorb $b=1/8$. Indeed if $u=\Pr(I=0)$ in the original generating law, then $u>1/6$ since $\prod_{j\ge1}(1+2^{-j})\le\exp(1)<3$. Also $\Pr(I=1)=2u$ by the linear coefficient. The initial second spending capacities are $7u/8$ in A and $2u(1+a)^2$ in B.

At $B=d_2+1/8$ the optimum first errors are

| Information | A | B |
|---|---:|---:|
| Joint | $d_1+C-1/8$ | $d_1+C-1/(8(1+a))$ |
| Separate | $d_1+C$ | $d_1+C-1/(8(1+a))$ |

At $a=1/16$ the common budget is $13269/32768$. Joint encoding gives **$61/128$ versus $1053/2176$**. Separate encoding gives **$77/128$ versus $1053/2176$**. Thus the ordering reverses. At all other budgets use (2) and the separate rule. The countable laws require exact source observations and ideal probabilities. A finite prefix exhausts every $b<Q$ for this increasing list of magnitudes, while $b\ge Q$ uses the whole reversal event.

### Matching mixed moments with singular values

In the scalar version the concatenated spectrum is a nonlinear function of $Z$. We asserted equality of its **distribution** together with the other singular values, without including arbitrary mixed products of that spectrum and signed entries in the all-orders moment assertion. There is a simple way to include those mixed moments as well. Replace $X$ by $XI_2$ and the two inputs by $S e_1,Z e_2$. Use the public tied diagonal decoder $UI_2$ and the two public coordinate lines for the inputs. This is the same one-bit scalar encoding problem on its nonzero fields. One shared scalar is installed across both diagonal entries. The two targets are $Fe_1,Ge_2$. The singular values of the individual factors and products and the concatenations $[Y_1,Y_2]$ and $[Fe_1,Ge_2]$ are all polynomials in $Z$ on $Z\ge1$, including constants and zeros. Every mixed moment therefore agrees at every order. The loss table is unchanged. This lift specifies a tied shared word and two fixed public lines. Arbitrary matrix codebooks change the class.

## What this excludes

The information lost here is how sign reversals are located at individual magnitudes. For a joint sender the cost-weighted distribution of $Z/T$ on reversals in (2) is sufficient along with the baseline scalars. Separate senders can have less information about that event even with the same magnitude marginal. Matching raw polynomial moments, even augmented in the indicated way, does not replace either dependence calculation. The examples leave open a characterization for other encoders and do not disprove a claim of [Sao et al., OP4](https://arxiv.org/html/2609.05641v1#S10).

[Exact checks](separation.py) · [Transcript](separation.txt). Run `python3.11 -B artifacts/tc-followup/moments/separation.py`. The finite controls enumerate 27 all-singleton choices and $3\cdot3\cdot3^2=81$ choices with one two-word book. They work separately with the two observation rules. For each fixed choice, group draws by what the sender with a nonconstant book sees. In each group that sender can randomize between at most two output pairs, so its weighted cost contribution lies on a segment. Add the groups by taking sums of endpoints and retaining the lower convex chain. This is exact since every group can choose its own switching probability. A convex nonincreasing lower bound valid at each retained vertex holds throughout. One fixed shared book attains the entire predicted chain. No mixing across book installations enters the check. The finite truncations have their own moments and floors. A finite computation does not prove the infinite product identities.
