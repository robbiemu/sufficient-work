# Changing the proposed direction can save the entire comparison

Use the [one-class walk](offset.md) with the smooth phase, large integer cap and its stated parameters. Let $h^2=1/(gL^3B^2)$, $T=128L/h^2$, $\epsilon=1/(10T)$, $\eta=1/(g^2L^4B^2)$. Thus $h,\eta$ are inverse polylogarithmic, $\eta=o(\epsilon)$ and $\epsilon=o(h)$. The ordinary comparison tolerance and the increment allowance are both much smaller than $h$.

**Result.** At every sufficiently large dyadic order there is a common history of legal calls on the original table, with a bank of two real inputs and $O(d)$ paid entries, such that the following additional deterministic scalar depths hold. The survivors are all sign Hadamards consistent with the reads.

| Decision at the same state | Further reads |
|---|---:|
| Obtain a legal direction and an orientation with score increase at most $\epsilon$ on every survivor | 0 |
| Given a particular legal direction, orient it with the same allowance | $\Theta(d)$ |
| Find a step within $\epsilon$ of the best legal step on the true table, even allowing a new direction | $\Theta(d)$ |

The lower bound for the middle decision also applies to solving its actual two-marker comparison request. There is no need to infer which of two trials ranks highest in order to find an affordable step. The direction may be generated from the history itself.

The example concerns legal choices under the oracle contract. It does not say an arbitrary implementation will generate this history, or that a selector must run a walk. In fact both inputs have support at most five so **every mask already passes** at large widths. This separates costs of local policies without a lower bound on HS. The initial linear reads count, so the separation concerns additional work.

## One hidden scalar

Use distinct physical columns labelled
$$
 a=e_1,\quad b=e_2,\quad c=e_3,\quad
 e=e_4,\quad f=e_2+e_3+e_4,\quad j=e_1+e_2+e_3
$$
in binary coordinates. Read the five columns other than $j$ and the paid first row from the [offset calculation](offset.md#recover-the-affine-quadratic-by-restricting-at-most-two-signs). Take ordinary Walsh answers. Consequently $A_{:,b}A_{:,c}=A_{:,e}A_{:,f}$ pointwise for every survivor.

Write $\lambda=\sqrt{2\ln(8d)}$. On $a,j,b,c$ put four entries $1/\lambda$ for input one. On $a,j,e,f$ put the same entries for input two, negating the last. For each vector put $\sqrt{1-4/\lambda^2}$ at column zero to complete the norm. Its walk coefficient is zero by truncation. Set $\theta=\tanh 1$. Averaging orientations kills odd monomials in the relative product. Orthogonality kills the pairs, leaving exactly

$$
 \mu=d^{-1}\sum_p A_{pa}A_{pj}A_{pb}A_{pc},\qquad
 F(s)=1+\tfrac12\theta^4\mu s_a s_j(s_b s_c-s_e s_f).                 \tag{1}
$$

No information about individual unread signs is used. A single sign at column $j$ does not specify $\mu$.

## Which words are legal?

Here every test in the large-cap direction call or comparison is supported on a bounded number of coordinates. The directions, phase targets and guess markers have this property, and the integer encoding can use zero increment when the direction and phase both vanish. Thus every word meets every loose peak by Cauchy–Schwarz for large $d$. All four active coefficients per input are heavy, so there is no light error.

At a state with $s_b=s_e$ of magnitude at most $h$, $s_c=s_f$ and $F=1$, a word $z$ is legal whenever the quadratic coefficient of $F(s+x\delta\odot z)$ is $o(\eta)$. Indeed this coefficient is $C^2/2$ times the $W$-average of $(a_{ip\sigma}^\top z)^2-\|a_{ip\sigma}\|^2$, using $a_{ip\sigma}$ for the scaled derivative in the [walk](offset.md#the-move-and-its-cost). By the exact identity (2) there, the ideal centered excess in the encoded list is precisely that average after restoring the common scale. The ideal weighted norm baseline after restoring scale is at least a constant times $1/C^2$, from $\sqrt{p_*}\,v$ at $b$ or $e$ in each label, where $p_*\ge1/2$ and $|v_b|$ or $|v_e|$ is at least $\theta(1-h^2)/C$. The encoding estimates in that proof apply to any such word with loose peaks and give errors $O(U^{-100})=o(\eta/C^2)$ on both sides before applying the slack. This verifies legality in the needed direction, including a zero quadratic coefficient.

Similarly a marker sign selecting the lower of the two ideal comparison scores is legal. Its restored centered excess is nonpositive up to the same negligible errors and at most $O(d^{-3})$ from dropping a public term. The marker baseline is at least the sum of the two $F$ values up to negligible errors, bounded below here. Either value of the marker sign product can be realized. Conversely any legal comparison must choose within $O(\eta+U^{-100}+d^{-3})$ of the lower score by the comparison proof.

## A common trajectory

Start at zero. Increase every site except $b,e$ together, always taking the positive step. At $b,e$ use the same sign toward zero, using plus at zero. Their common value $u$ stays in $[-h,h]$. Write $S$ for the common value on the other sites. Stop at the first $1-S^2\le h^8$.

Along either orientation of these directions (1) is identically one, even for a variable step size. Thus they are legal. The chosen sign minimizes $J$ of the pair. In fact for $S'=S+h(1-S^2)$,
$$
 \phi(S')/\phi(S)=\sqrt{1-2hS-h^2(1-S^2)}\le \sqrt{1-h^2},
 \qquad \phi(v)=\sqrt{1-v^2}.
$$
Before the stop, $\phi(S)>h^4$. Its decrease pays the inflation factor $1/(1-h^2/8)$ and any cost of the two exceptional sites. The difference from the reverse direction on the common sites is at least $2hS\phi(S)$ per site by concavity of the square root about its midpoint. After the first step $S\ge h$ and $d h^6\to\infty$, so the two exceptional sites cannot reverse this preference. The first step ties. Comparisons can therefore use the same known choice throughout. The stop comes in $O(h^{-1}\log(1/h))$ steps since $1-S'\le(1-h)(1-S)$. This is below $T$ and the accumulated inflation is $1+o(1)$. All the setting, testing and construction of these words uses $\widetilde O(d)$ work including the initial reads.

## The decision

At the stop, a direction with $z_b=z_e$ and $z_c=z_f$ keeps the hidden term identically zero. No further entry of column $j$ is needed. Every move changes $J$ by at most $O(h^5+h/d)=o(\epsilon)$ since $\phi(S)\le h^4$ and each relative change is $O(h)$. Thus a common feasible action costs zero further probes.

For any word, every quadratic term along the line in (1) uses at least one of the slow sites $a,j,c,f$, because $b,e$ never occur together. Their step coefficients are at most $h^8$. Hence every word is now legal. Absorb the orientation into $z$. Uniformly over the cube of words the score increment is
$$
          h\mu\,\theta^4 S^3(1-u^2)(z_b-z_e)/2+O(h^5+h/d).
$$
A presented word with $z_b=-z_e$ needs the sign of a substantial $\mu$ to select an affordable orientation. Even allowing a completely new word, achieving the best increment to within $\epsilon$ forces opposite choices of $z_b-z_e$ at $\mu\ge1/2$ and at $\mu\le-1/2$.

Both possibilities survive fewer than $d/16-1$ more reads on a Walsh path. Multiply every Walsh column having both first bits one by the same arbitrary sign function of the last $\log_2d-2$ row bits. Within that set dot products are preserved. Against any other column orthogonality follows by summing over the first two bits. This leaves all five observed columns fixed and fixes the first row if the function starts with $+1$. Now $\mu$ is exactly the function's average. Each additional read fixes at most one of its $d/4$ signs, leaving the required extremes. Conversely reading all of column $j$ determines (1) and suffices for all decisions. The lower bounds concern guaranteed choices, even if no one run ever evaluates $\mu$ explicitly.

## The same separation before a final mask is available

One can keep all three conclusions **and require $\Omega(d)$ additional probes to terminate directly with a mask**. Use $B=L^2$ and three inputs, replacing $\lambda$ everywhere by $\sqrt{2\ln(12d)}$. In particular $g=\lceil\log_2 L\rceil$, $U=L^3$, $h^2=1/(gL^7)$ and $\eta=1/(g^2L^8)$. Reuse the same five columns and paid row. In the third input use two new sites $p,q$ and a disjoint tail $I$ of $k=d/8$ sites, all outside the earlier supports. Put

$$
 u_p=1/\lambda,\qquad u_q=U^{-11}/\lambda,\qquad
 u_l=3\lambda/k\ (l\in I).
$$

Again put the remaining norm at column zero. It is truncated for all sufficiently large $d$. In the prefix move $p$ with $b,e$, and $q$ with the common increasing value $S$. The tail will move slowly, allowing every table to pass the earlier tests. Its total absolute mass is three times the final threshold.

### A public schedule on the tail

Let $N$ be the stopping time above and $P$ the least dyadic integer greater than $N$. Eventually $P\mid k$. Give each $P$-ary label $x$ equally many tail sites. At times $i=0,\ldots,N$ use the word on the tail

$$
 z_i(x)=(-1)^{\sum_l i_{2l}i_{2l+1}+i\cdot x}
$$

with absent high bits set to zero. These words are orthogonal. Every prefix sum for every label has modulus at most $C_0\sqrt P$ for an absolute constant. Decompose the prefix into aligned dyadic intervals of different lengths. On an interval of length $2^l$ the low bits are free, and the sign factors over pairs of free bits, with a possible linear term on a last single bit. Each pair sums to $\pm2$ and the single bit contributes at most two. Sum the resulting geometric bound.

Put $r_0=h\sqrt P=O(\sqrt{h\ln(1/h)})$. In the coordinate $v=\operatorname{atanh}s$, one update by sign $z$ adds $\operatorname{atanh}(hz/(1-hzs))=hz+O(h^2|s|+h^3)$. The prefix sum bound gives $\max|v|=O(r_0)$, since $Ph^2=o(1)$ allows absorbing $O(Ph^2\max|v|)$. Thus uniformly on the tail before step $i$,

$$
          s_i(x)=h\sum_{l<i} z_l(x)+O(r_0^3),\qquad
          \operatorname{avg}_x s_i(x) z_i(x)=O(r_0^3).
$$

The proposed $J$ component on the tail has nonpositive increment for **both** orientations. Indeed
$$
 \phi(s\pm h\delta z)/\phi(s)=\sqrt{1\mp2hsz-h^2\delta}.
$$
The linear term averages to $O(hr_0^3)$ even with factor $\phi(s)=1+O(r_0^2)$. The quadratic decrease is at least $(1-o(1))h^2/2$ in the mean before inflation. Also the difference between the two inflated tail components is $O(hr_0^3+h^3)=o(\eta)$ by Taylor expansion and $h=L^{-7/2}/\sqrt g$. Thus either orientation on these sites is compatible with the earlier public choices. For an arbitrary test word instead of $z_N$ the change is $O(hr_0+h^2)=o(h)$.

### Uniform control of the actual calls

In the third input the average product omitting the tail is identically one by orthogonality on $p,q$. At any prefix state and for **any** proposed word evaluate the product at the complex states $s+x\delta\odot z$ for $|x|\le h$. On the tail the sum of absolute factor increments from one is $O(Lr_0)=o(1)$, since $\sum_{l\in I}|t_l|\le3\lambda^2$. Their squared absolute sum is $O(L^2r_0^2/k)$. For the linear sum with row signs, the mean absolute value over rows is $O(Lr_0/\sqrt{k})$ by orthogonality. The logarithm differs from that sum by at most a constant times the squared absolute sum. Exponentiating therefore gives a mean absolute error $O(Lr_0/\sqrt k)$ from one. The two other factors are bounded. Hence the entire third contribution before bank averaging is $1+O(Lr_0/\sqrt k)$ uniformly on the disk. Its quadratic coefficient is $O(Lr_0/(h^2\sqrt k))$ by Cauchy's estimate. Both errors are smaller than every inverse log power.

The encoded loose tests also hold uniformly. There is only one heavy site $p$ in this label. For the direction vector $v$, $|v_p|\asymp1/C$ and $\|v\|_1=O(L/C)$. The heavy correction in the singleton term relative to $\sqrt{p_p}|v_p|$ is at most $O(Lh)$ since $|s_p|\le h$ and $p_p=\theta^2/(2\lambda^2)$. Thus this term and the term without a correction have absolute sum at most $O(L)$ times their norm. All nonzero norms here are at least inverse polylogarithmic, also after rescaling.

For the paid-row light test, after the first move the magnitude at $q$ is at least a constant times $U^{-22} h^9/C$. Indeed $S\ge h$ and $1-S^2\ge(1-2h-h^2)h^8$ even at the stopping step. The absolute sum from the other light sites is $O(L^2/(Ck))$. At the initial step this whole test is zero with zero phase. Thus it too is loose for every word. The other inputs retain their sparse support. In the marker comparisons the normalized directions have unit norm and two-site support. All the bounds with nonzero inverse-polylogarithmic norms survive the $d^{-2}$ absolute-sum encoding error. In particular $B=L^2$ dominates the $O(L)$ ratios.

Dropping the third label's light part in the energy calculation costs $O(B^2U^{-10})=o(\eta/C^2)$ as in (1) of the [offset proof](offset.md). The original two labels still supply the norm baseline. Consequently the scheduled words and **all** test-step words are legal direction answers. The comparison can still choose the prescribed orientation throughout the prefix, since the extra disagreement is $o(\eta)$ and the comparison baseline stays bounded below. The common prefix is affordable step by step.

### Four different costs on one history

At the decision keep $z_N$ on the tail. Choosing $z_b=z_e$ and $z_c=z_f$ still gives a common affordable action. In fact one can supply a legal marker word selecting the public $J$ minimum since the remaining disagreement is smaller than the relative slack. For $z_b=-z_e$ the earlier leading hidden term is multiplied by $2/3$ and still forces the same orientation on each extreme of $\mu$. Even an arbitrary replacement word changes $J$ by only $o(h)$, so seeking a best step to within $\epsilon$ still forces the sign of the hidden scalar at the extremes. Reading column $j$ suffices for both decisions by ignoring the uniformly negligible third contribution and optimizing the remaining public formula. The affordable orientation exists since the better of the two has increment at most $o(\epsilon)$ at this state with the scheduled tail.

Finally a direct mask common to the survivors requires $\Omega(d)$ more probes. Stay on the Walsh path. After fewer than $k/8$ new reads, permute labels among the untouched columns outside the paid five, also fixing $p,q,j$ and column zero. Preserve any column touched by a new probe. The previously read first row is constant. On a fixed nonconstant row, enough unused labels of each sign remain to make all untouched tail entries reinforce the proposed mask. The tail alone then contributes at least $3\lambda(1-2/8)$ in that row. The other entries have total absolute mass less than two. This violates the target for the third input for large $d$. The argument concerns the same paid prefix and it covers off-support observations.

Thus a change of direction, even on a walk with only two orientations per word, can matter while the final signing problem still requires information. This yields no uniform bound on how often the saving is available.
