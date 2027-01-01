# A near-linear decoder using only flat inputs

For the [two public templates](invariant.md) a polylogarithmic bank of **flat sign inputs** suffices for deterministic $\widetilde O(md)$ decoding of a fixed candidate's eligibility. Use only the unhalved test flags of one common promised initial trial. The result allows arbitrary signed row permutations and $\lfloor N^{1-\epsilon}\rfloor$ extra bit errors for fixed $0<\epsilon<1$. The bank and candidate can be fixed existentially. We neither acquire the flags nor construct a selector for general HS.

The [diffuse decoder](blind.md) recovers relative magnitudes using linear combinations of two sign words. Here we partition a signing into groups and flip whole groups. At a fixed row these probes measure signed sums of the group contributions. The clear flags reveal many sign vectors nearly perpendicular to the contribution vector. They determine its direction up to reversal on most rows. To compare the directions we use **all** Walsh projections on the groups, averaging over those projections to control the error.

## Bank

Use $d=L^3$, $A,B$, the shift characters $\chi$ on $x$ including the identity, and $t=\operatorname{pow2ceil}((\ln d)^{18+2\lceil c\rceil})$ from [the matching test](invariant.md#one-bank-and-all-matchings). Set
$$
 \eta=1/\operatorname{pow2ceil}((\ln d)^{61+12\lceil c\rceil}),
 \qquad p=\eta^{-64},\qquad J=\eta^{-40},\qquad D=p^5 .
$$
These large fixed powers simplify the estimates. Partition the columns into $p$ equal groups by the first $\log_2 p$ binary coordinates of $z$, possible eventually since $p\le L$. Write $g(j)$ for the group of column $j=(x,y,z)$.

Independently draw $Jt$ uniform sign words $S_{rl}$ on columns and $D$ uniform sign words $e_s$ on groups. Use $1\le r\le J$, $1\le l\le t$, $1\le s\le D$. Add $e_0=\mathbf1$. Include all normalized inputs
$$
             d^{-1/2}\chi_j S_{rl,j} e_{s,g(j)}
$$
for all shifts, repetitions $r$, labels $l$ and $0\le s\le D$. Pad to a power of two $m$ by repetitions.

Use the [flat trial](bank.md#the-flat-bank-really-reaches-this-call), including its promised bin. Thus $u=v/\|v\|$, $\sigma=\|v\|/\sqrt d\ge a/\sqrt{32}$, $k=da^2/32$ and $\|u\|_\infty\le1/\sqrt k$. By the [parameter sizes](blind.md#inputs-and-the-initial-call),
$$
   \eta=o(\tau),\quad k/d\ge\eta,\quad t\le1/\eta,\quad
                     t\tau/(a\sqrt\eta)=o(1).
$$
Indeed the exponent of $\ln d$ for the last expression is $-7+8\lceil c\rceil-11c<0$.

In row $i$ of template $T$, for shift $\chi$, repetition $r$ and label $l$, form the following vector **in the analysis**.
$$
              w_g=\sum_{j:g(j)=g}T_{ij}\chi_j S_{rl,j} u_j .
$$
The physical test signal at $s$ is exactly $b\sigma\langle e_s,w\rangle$, with $b\sim e^{-4}$. Call this vector good when
$$
                 1/2\le\|w\|\le2,\qquad \|w\|_\infty\le\eta^5/2.
$$

## A common set of probes recovers every good direction

With probability tending to one over the group probes, for all orthogonal unit vectors $x,y$ in $\mathbb R^p$ with $\|x\|_\infty\le\eta^5$,
$$
       D^{-1}\sum_{s=1}^D 1_{\{|\langle e_s,x\rangle|\le\eta\}}
                         \langle e_s,y\rangle^2\ \ge c_1\eta .       \tag{1}
$$
Here and below $c_i>0$ are absolute constants. To see this, replace the indicator by a fixed nonnegative smooth bump $\phi(\langle e_s,x\rangle/\eta)$ of positive integral, bounded by one and supported inside $(-1,1)$ in its scalar argument. For a standard normal probe the mean of the product is at least $c_2\eta$ by independence of the projections.

Replace the signs one at a time by normals. At coordinate $j$ the function of the changed entry $z$ has the form
$$
                    \phi((X+x_jz)/\eta)(Y+y_jz)^2
$$
where $X,Y$ omit this coordinate. Terms through degree two in Taylor expansion cancel in expectation. The third derivative differentiates the bump at least once. Using $\mathbb E Y^2\le1$ and bounded moments through order five of $z$, the total error is at most a constant times
$$
 \sum_j\left(\eta^{-3}|x_j|^3+
             \eta^{-2}x_j^2|y_j|+\eta^{-1}|x_j|y_j^2\right)
               \le 3\eta^{-3}\|x\|_\infty=O(\eta^2).
$$
The smoothed summand on sign probes is bounded by $p$ and is $O(p^{3/2}/\eta)$-Lipschitz in the unit pair. Apply Hoeffding's inequality at a sufficiently small constant times $\eta$ on a net of radius $\eta^2/p^2$ in the allowed pairs. The log cardinality is $O(p\ln(p/\eta))$ and the tail exponent is $\Omega(D\eta^2/p^2)$. This proves (1), with **no** peak hypothesis on $y$.

For a good vector with no corruptions let $x=w/\|w\|$. Construct from the flags
$$
                 C=D^{-1}\sum_{s=1}^D 1_{\{\text{clear at }s\}}e_se_s^\top .
$$
Every term counted by (1) is clear since $2b\sigma\eta\le\tau$. Conversely every clear flag has $|\langle e_s,x\rangle|=O(\tau/a)$. Therefore
$$
       x^\top Cx=O((\tau/a)^2),\qquad
       y^\top Cy\ge c_1\eta\quad(y\perp x,\ \|y\|=1).
$$
The second smallest eigenvalue is at least $c_1\eta$ by the codimension-one bound. The first eigenvector is within $O(\tau/(a\sqrt\eta))$ of $x$ up to sign, by decomposing $x$ in the eigenbasis.

Compute $(C+\tau^2 I)^{-\log_2 p}$ by elimination and multiplication, and normalize a column of greatest Euclidean norm. This is defined even on arbitrary flags. On good data the ratio of the two smallest eigenvalues after the shift, smaller over larger, is below $1/2$. The largest column norm of the inverse power is at least its operator norm divided by $\sqrt p$, and its action orthogonal to the first eigenvector has norm at most $1/p$ times its operator norm. Hence the returned unit vector $\widehat x$ has, up to sign, error
$$
                 \rho=O(\tau/(a\sqrt\eta)+1/\sqrt p)=o(1/t).
$$

For example with four equal nonzero contributions and all sixteen group probes, suppose just the six probes having two plus signs are clear. Then $C$ has diagonal $3/8$ and off-diagonal $-1/8$, so the kernel is the correct line and the three other eigenvalues are $1/2$. With just one nonzero contribution every probe has the same absolute value, and all may be set. This illustrates why we need to control concentration on groups.

## Most vectors are good uniformly

With probability tending to one over the column signings, for every allowed direction $u$, either template and each shift, at most $Jtd/t^2$ of the $Jtd$ vectors are bad.

For fixed $u,i,r,l,\chi$, the group sums are independent with variances $\gamma_g=\sum_{j:g(j)=g}u_j^2$ summing to one. Each variance is at most $d/(pk)\le1/(p\eta)$. Their fourth moments are at most $3\gamma_g^2$. Thus $\operatorname{Var}(\|w\|^2)$ and $\mathbb E\sum_g w_g^4$ are $O(1/(p\eta))$. Use a function $H(w)$ in $[0,1]$ equal to one on bad vectors and zero on $\{3/4\le\|w\|\le3/2,\ \|w\|_\infty\le\eta^5/4\}$ with Lipschitz constant $O(\eta^{-5})$, for example by taking the maximum of linear ramps in the two norms. Its mean is $O(1/(p\eta^{21}))=o(t^{-2})$ by the moment bounds.

Average $H$ over the $Jtd$ vectors. For each signing, changing $u$ to $u'$ changes the array of group sums by squared norm $d\|u-u'\|^2$ by column orthogonality applied to the groups separately. Hence the average is $O(\eta^{-5})$-Lipschitz in $u$. For changing the sign array the same argument bounds the difference by
$$
       O(\eta^{-5})\left(\sum_{rlj:S_{rl,j}\ne S'_{rl,j}}
                                      u_j^2/(Jt)\right)^{1/2}.
$$
Use the [weighted Hamming distance argument](ordering.md#one-bank-for-all-witnesses-and-layouts) for the event that the average exceeds $1/(2t^2)$. Its expected weighted distance is at least $c_3\eta^{10}/t^4$ by the mean bound and Jensen, unless the event is empty. The squared weights sum to at most $1/(Jtk)$. Bounded differences give a tail at most
$$
                \exp(-\Omega(Jtk\eta^{20}/t^8)).
$$
The exponent in magnitude is at least a constant times $d\eta^{-12}$. Sum over templates, shifts and a net of sufficiently small constant times $\eta^5/t^2$ radius within the cap, of log size $O(d\ln(t/\eta))$. The Lipschitz bound transfers the result. In particular only $O(Jd/t)$ row and repetition pairs have **any** bad label for a given shift. Even discarding all physical rows touched by any additional bit error costs only $o(Jd)$ more pairs.

## Sorting Walsh projections

Let $F$ be the raw Walsh matrix of order $p$. For each shift and $(r,i)$ the decoder has $t$ estimated directions. For projection row $f$ of $F$ use the list of $t$ numbers $|\langle f,\widehat x_l\rangle|$. On a good uncorrupted label the root mean squared error from $|\langle f,x_l\rangle|$ over the $p$ projection rows is at most $\rho$ by orthogonality, regardless of reversal.

For every nonidentity shift compare the identity and shifted lists. For each repetition $r$, projection row $f$ and one of $t^2$ equally spaced common offsets over a grid width $1/8$, round each component to its interval index. Sort and count the multiset intersection as in [the relative magnitude decoder](blind.md#extracting-and-sorting-the-lists). A comparison passes when the intersection size is at least $d/2$. Accept $A$ if a majority of these $Jpt^2$ comparisons pass for **each** shift.

On $A$ a shift permutes the true group vectors up to signs. Only $o(Jd)$ matched row and repetition pairs have a bad or corrupted label on either side. On the remainder the fraction of projections and offsets splitting a given matched list is at most
$$
                 t(16\rho+1/t^2)=o(1).
$$
Indeed the mean absolute difference per coordinate across projections is at most $2\rho$, and the fraction of offsets splitting two numbers at distance $z$ is at most $8z+1/t^2$. Thus the mean number of missing matches is $o(d)$ and a majority pass.

On $B$ use the [shift of small correlations](invariant.md#a-small-family-of-shifts-that-cannot-all-be-hidden) for the actual $u$. For every fixed $r,f$, the words $S_{rl,j} f_{g(j)}$ over $l$ are again independent uniform signings. The [uniform partial matching estimate](invariant.md#one-bank-and-all-matchings) holds simultaneously for all $Jp$ choices by its exponential tail. This is an additional event on the original column signings. It requires no independence between projections.

On either list only $o(Jpd)$ row, repetition and projection triples have any bad or corrupted label or any estimated coordinate error exceeding $1/16$. This follows from the squared error bound and $t\rho^2=o(1)$. For all but $o(Jp)$ pairs $(r,f)$ fewer than $d/8$ rows in total across both lists are exceptional. An intersection of size $d/2$ would leave a partial matching of size at least $d/4$ on nonexceptional rows. The uniform estimate gives a label at a matched pair with
$$
             |\langle f,w\rangle|>1,\qquad
             |\langle f,w'\rangle|<1/256.
$$
After division by the respective norms in $[1/2,2]$, the gap exceeds $1/2-2/256$. Errors of $1/16$ apiece and interval width $1/8$ cannot cover this gap. Thus a majority fail at this shift.

All auxiliary dimensions $J,p,D,t$ are polylogarithmic. The group probes are public, and reading or constructing their bank takes $\widetilde O(md)$ operations given the chosen signs. The matrices of order $p$, the list calculations and the comparison sorts fit the same bound. The projected magnitudes are at most $\sqrt p$, so binary search suffices for interval indices. No table probes or matching subroutine enter this decoder.

## A mask whose eligibility changes

Use the [candidate construction](invariant.md#which-mask-changes-status) with $S_1=S_{11}$. For its cross-correlation bound the only new factor is $e_{s,g(j)}$. Conditional on $S_{11}$ and the group probes all other signings obey the same independent sign tail as there. For $S_{11}$ itself the extra factor depends only on $z$. Summation over $y$ in the nonzero bilinear term leaves at most one $z$, so the normalized bias is still at most $1/L$. Input $S_{11}/\sqrt d$ is present by $e_0$. Thus a mask passing on $A$ and failing on $B$ exists for this bank.
