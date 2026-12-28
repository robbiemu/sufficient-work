# Sending all the decoder randomness for a shared weight

A continuous random offset is a strong resource. Here the sender transmits two bytes of randomness for an entire pair of products, with no other decoder randomness. It also sends the scales, signs and every quantized scalar. We get a sharp rate-dependent noise floor for uniformly translated scalar grids, and an **exact least loss for every budget** under the specified product model. The private choices at the encoder may still require real probabilities. The guarantee is an expectation over the random words and private draws.

## The scalar problem

Use units of one fine step. Fix an even integer $L\ge4$ and an integer $N\ge1$. There are $L$ scalar labels. In each state they select one of the $L$ consecutive points of a translated integer lattice in $[-L/2,L/2)$. A random state, independent of the center $x$, permits at most $N$ translations in total for this field. Its marginal probabilities are arbitrary. Allow the encoder to know the state and to use private randomness. Require the decoded scalar to be unbiased at **every** legal center, with a variance constant over the interval
$$
             |x|\le H_L,\qquad H_L=(L-1)/2-1/(2N).
$$
No restriction to rounding to the two nearest grid points. Write
$$
             v_N=\frac1{12}+\frac1{6N^2}.
$$

**Scalar optimum.** The least possible variance is $v_N$. The lower bound even applies to the worst mean squared error of a biased rule on any interval of length at least one, allowing arbitrary integer lifts of the translations. It does not bound an isolated, known center.

For a center $x$ the squared error averaged over the states is bounded below by
$$
                f(x)=\sum_j p_j\,\operatorname{dist}(x-u_j,\mathbb Z)^2 .
$$
The probabilities $p_j$ and phases $u_j$ are fixed. The period-one average of $f$ is $1/12$. Between consecutive tie locations modulo one there is a quadratic with leading coefficient one. Its chord on an interval of length $\ell$ integrates to exactly $\ell^3/6$ more than the quadratic. If $f\le V$, every chord is at most $V$. Summing the deficits on the circle gives
$$
        V\ge1/12+\tfrac16\sum\ell^3\ge 1/12+1/(6N^2).
$$
Equality requires $N$ equally spaced tie locations with equal values there. The derivative jump at each tie is $-2p_j$ after merging duplicate phases. Equal lengths and constant chord heights force $p_j=1/N$.

### Attaining law

Put $M=(L-1)/2$. Choose a uniform state $h\in\{0,\ldots,N-1\}$ giving the translated points
$$
            -M+r_h,\ldots,M+r_h,\qquad r_h=(h+1/2)/N-1/2.
$$
The ellipsis denotes unit increments. The endpoints lie strictly between the two coarse boundaries. First privately round $y=N(x+M)$ to an integer $K$ independently of $h$. Take $j=\lfloor y+1/2\rfloor$, $f=y-j$. Give $j+1$ and $j-1$ probabilities $(f+1/2)^2/2$ and $(f-1/2)^2/2$ respectively. Give $j$ the rest. These are nonnegative, the mean is $y$ and the variance is $1/4$. The margin $1/2\le y\le N(L-1)-1/2$ ensures $0\le K\le N(L-1)$ with probability one, including the top tie where the outward probability vanishes.

Now transmit the label of the nearest point to $-M+K/N$ in the chosen state. Equivalently send
$$
             c=\lfloor(K+N-1-h)/N\rfloor,\qquad
             \widehat x=-M+c+r_h.                            \tag{24}
$$
There are no nearest-point ties here. Indeed $K$ modulo $N$ is integral and $h+1/2$ is half-integral. All labels lie in $0,\ldots,L-1$. Conditional on $K$, the differences $N c+h-K$ run once through $0,\ldots,N-1$. Thus the conditional error around the mesh point is uniform over the $r_h$, centered with variance $(1-N^{-2})/12$. Adding $1/(4N^2)$ from the private draw gives precisely $v_N$. For $N=1$ this uses half-integer reconstruction with no random decoder state.

At $N=4,L=16,x=0$ the private integer is $30$ with probability $3/4$, and $29,31$ with probability $1/8$ each. The variance is $5/64+1/64=3/32$. The extra private draw matters. Sending only the nearest point to the unmodified center can be biased between mesh points. The stated margin is sufficient for this three-choice construction. At $x=M$, the largest possible average reconstruction for these states, unbiasedness would require always sending the largest label. Its variance would be $5/64$ at $N=4$, too small. A field that is allowed to vary its variance with the center is a different optimization.

## Bits and dependence across coordinates

Use independent random words on the weight and activation sides. For each side one word chooses 64 **pairwise** independent uniform shifts. Reuse the same 64 shifts across all weight rows on that side or across both batches of columns on the other side. Private draws in (24) are independent of the words and of each other. Reuse the same quantized weight for both tasks.

For the primary case $N=4$, index the coordinates by all triples over the four-element field. Evaluate one affine function of the three arguments there, with all four coefficients independent and uniform. This takes eight bits. Two distinct evaluations are independent since the constant coefficient and a coefficient on which the arguments differ can realize every pair exactly once with other coefficients fixed. The field can be represented by $0,1,z,z+1$ with $z^2=z+1$. For $N=2,8,64$ use six, two or one arguments respectively over the corresponding finite field. The two words together cost $14,18,24$ bits in those three cases. At $N=1$ send zero such bits.

These word lengths are minimal for this **pairwise independence requirement**, counting per side in fixed whole bits. The constants and the $64$ spaces of centered functions of single coordinates are mutually orthogonal in the space of functions of the word. Their dimensions add to $1+64(N-1)$. Thus at least that many outcomes are needed. The ceiling of its base-two logarithm matches in each listed case. This is not a bound for arbitrary correlated encoders. It does not count private coins as a message.

## Exact product frontier at fixed header

Use [the paid-rotation model](rotation.md) with two known $32$-column batches and $64$ inner channels. Scale (24) by one for the weight and by the common step $d$ for both inputs. The output transform, associated signs, inner maps and header are chosen before any state word or private draw. One decoder reconstructs the two factors from the labels and the two words, multiplies and applies the inverse output transform. For $N=4$ the cost at $m$ output rows is
$$
                 16+m+64(4m+512)+16\quad\text{bits}.          \tag{25}
$$
The last term pays for both words. There is no side information about the singular frames or encoder maps.

Allow any scalar rule with the stated uniform unbiased constant-variance property on $[-H_L,H_L]$ in fine units and at most $N$ distinct translated grids per field. Its variance may differ across fields. Require the two sides independent and errors uncorrelated within each row or column. The rule and marginal state laws are specified for the entire interval independently of the particular center. Every center must be legal. Reusing fixed states across rows and tasks as above satisfies these assumptions. It generally **does** correlate different output entries, which is harmless for the expected Frobenius losses. Without these assumptions the converse need not hold.

Set
$$
  a=1+2/N^2,\quad p=am/12,\qquad q=32ad^2/12,\qquad
  \sigma=\sqrt{pq},\quad W=H_{16},\quad V=H_{256}.
$$
Use $F,c,u,v$ from [the paid sign test](rotation.md#check-once-before-varying-the-error-budget), and
$$
 \alpha=1/[8(1+W^2/(pu))].
$$
If $\alpha>1/16$ use $pu/(8W^2)$ instead. Take the least available step passing
$$
                \sigma\ge\alpha F,\qquad
                \sigma\ge \sqrt{v}\sqrt{32a/12}\ c/(2V).       \tag{26}
$$
The header is fixed from then on. When none passes abstain. The guarantee holds for **any** passing step.

For a price $t\in[0,1]$, write $\tau_j$ for the singular values of $[\sqrt t C_1,\sqrt{1-t}C_2]$, padded through 64. Then
$$
 h(t)=64\sigma^2+\sum_{j=1}^{64}
       \left(\tau_j^2-(\tau_j-\sigma)_+^2\right).              \tag{27}
$$
At a ceiling $B$ on expected second loss, $B<h(0)$ is infeasible. At every other budget the **least first loss** is
$$
          \sup_{0<t\le1}\{h(t)-(1-t)B\}/t .
$$
A single choice of maps and output signs for the budget, followed by (24), attains it. No randomization over different maps is required. For positive task energies $E_i$, the sufficient quarter test is again $64\sigma\le\min_i\sqrt{E_i}$.

To see the converse let $P$ be the sum of weight error second moments over rows and $Q_i$ the analogous sum over input columns. In unscaled units the scalar lower bound and within-vector uncorrelatedness imply $P\succeq pI$, $Q_i\succeq qI$. With weight and input centers $U,Y_i$ in encoded coordinates and orthogonal output transform $O$, the expected losses are
$$
 \|U Y_i-OC_i\|_F^2+
 \operatorname{tr}(P Y_iY_i^\top)+
 \operatorname{tr}(Q_i U^\top U)+\operatorname{tr}(P Q_i).
$$
Independence between the two sides and zero means remove all cross terms. Each trace is monotone in either positive semidefinite argument, so replacing $P,Q_i$ by their lower bounds can only decrease this quantity. Dropping the boxes and using the [ridge calculation](shrink.md#proof-and-construction) now gives (27). The constructed law realizes the lower second moments exactly. The same balancing argument as in [the continuous proof](rotation.md#proof-of-22-and-23) makes every ridge solution legal. The weight test bounds $pu\sum_j(\tau_j/\sigma-1)_+/64$ by $W^2$, and the input test bounds $\sqrt v c/(2\sqrt p)$ by $Vd$. The continuous sweep of the two expected losses, including endpoint limits, gives the all-budget statement and the same concavity bound gives the quarter test. Continuity here concerns the loss pair, even though discrete sign choices and transmitted words can jump.

## Cost and scope

Count the two products and their checks, header test, Gram and price calculations, lifting the maps, sign trials, scalar rounding and inverse transforms as in [the paid decoder](rotation.md#boundary-and-accounting). Each side also evaluates 64 small affine functions. Each scalar requires one private draw from at most three outcomes. In exact real arithmetic one can reveal fair binary digits until the random interval misses both cumulative boundaries. The probability of continuing after $b$ digits is at most $\min(1,2^{1-b})$, giving at most three digits in expectation. Exact comparisons, their precision and any replanning are encoder work. This gives no fixed bound on private coins and no automatic floating-point implementation guarantee. The decoder uses only transmitted bits and public conventions. Expected scalar law, product clipping limits, and independence between the two sides are substantive restrictions, even with no shared random tape.

[Predeclared comparison](../plans/finite-shifts.md) · [Published question](https://arxiv.org/html/2609.05641v1#S10).
