# A singleton and a full address decoder can leave the direction undetermined

Consider the [two-set test](../../docs/hs-pair.md#next-investigation)
at $n=16^d$, $r=\sqrt n$. We give the **complete product transcripts**
of the [mixed clipping procedure](mixed.md) and the
[address trials](universal.md), including the products at unscored
labels. Both orders of the panels can be given. Even with these
transcripts, on the family below the sharp additional cost in whole
rows is $\Theta(\sqrt K)$, where $K$ is a little smaller than $r$.
This holds for producing just one long direction. Two fresh forward
products and a single row suffice on the same family.

## Statement

Use binary physical labels in order, the usual Walsh signs
$\chi_i(x)=(-1)^{i\cdot x}$, and $H=(\chi_i(x))/\sqrt n$.
In the address trials start on the full set with ordinary binary
addresses, $e=\gamma=p=1$, $\delta=1/4$, and fix the frequency ties
in advance. Round grid ties toward zero. Take the full nonpositive
subspace in the first decoder, so the projector is the identity when
the terminal Gram is strictly below $\alpha n I$. Include both the redundant
code and the short binary code.
Write $C_0$ for the union of their frequencies, including zero.
Let $W$ grow at most polylogarithmically with $W\ge |C_0|+\log_2 n$.
All assertions use sufficiently large orders.

There are fixed disjoint $r$-sets $R,T$, a balanced sign diagonal $D$,
a parameter $K=\Theta(r/W^{13})$ and a family of raw sign Hadamards
containing Walsh with the following properties.

* On every table the mixed search gets a singleton at its first
  stage. Both address algorithms return decoders on **all** sites.
  All queries and answers in these runs are identical across the
  family. For the raw $R$ order take the constant anchor and positive
  attached signs. For the raw $T$ order use a specified character
  $\chi_h$ as anchor and attached signs. Choose the first site in
  the mixed class test.
* No deterministic rule given this information, even with free
  computation, can guarantee
  $$
     |z_x|\le1,\quad \|z\|^2\ge n/W,\quad
     \max\{\|F_Rz\|_\infty,\|F_TDz\|_\infty\}\le n^{3/4}W             \tag{1}
  $$
  with the following **additional** adaptive observations together.
  Set $s=\lfloor\sqrt K/32\rfloor$.

  | Observation | Allowance |
  | --- | ---: |
  | Arbitrary complete rows | $s$ |
  | Arbitrary complete columns | $n^{3/4}W$ |
  | Scattered scalar entries anywhere | $n/W^6$ |
  | Extra mixed class tests $F_A^\top F_A e_j$ for $A=R$ or $T$ | $s$ |

  Counts may be rounded down. The failure occurs on completions
  agreeing with the transcript on Walsh. In particular (1) is
  necessary for the original sign guarantee, and covers bounded
  movements of squared length $n/\operatorname{polylog}n$ and
  normalized squared energy $O(\sqrt n\,\operatorname{polylog}n)$
  by taking $W$ sufficiently large.
* With at most $\sqrt{2K}$ additional whole rows and no other
  observations a deterministic rule gives a **full sign** at the
  original two-set threshold. With fresh products it takes just
  two signed forward products, at most one whole row and
  $O(n\log n)$ other work.

Thus this tests the information in these particular runs, including
arbitrary nonlinear processing of them. It leaves unrestricted
scattered reads, other trial choices and further adaptive products open
on general tables.

## A family that fixes both runs

Choose a coordinate subspace $E$ of frequencies of size $M$, the
largest power of two at most $r/(4W)$. In $E$ take a coordinate
subspace $L$ of size $K$, the largest $2\cdot16^j\le M/W^{12}$.
On the corresponding physical bits $(t,u,v,a,b)$ of lengths
$1,j,j,j,j$ put
$$
                 D_{xx}=(-1)^{t+u\cdot v+a\cdot b}.
$$
It is balanced, its Fourier support is in $L$, and each entry of
$HDH$ has magnitude at most $\sqrt{2/K}$. Indeed the $t$ sum forces
one bit, and summing over $v,b$ forces $u,a$ in each transform.

Take $R$ to be a union of $E$-cosets containing $C_0$. We can take
$T=h+R$ disjoint from $R$. First choose $h$ outside $C_0+C_0+E$,
of size at most $W^2 M<n$. Then fill $R$ to size $r$ taking at
most one coset per pair under translation by $h$. Protect the rows
$$
                 P=(C_0\cup(h+C_0))+L\ \subseteq R\cup T .
$$

Use the [Walsh switch](cone-more.md#the-switch-and-what-a-probe-forbids)
with an extra condition. Choose $0\ne c\in E$, a physical subspace
$U\subseteq c^\perp$, and one frequency coset $B=i+U^\perp$ missing
$P$. Multiply all rows in $B$ by the same sign function $\sigma(x)$,
constant on each coset of $U$ and **equal to one if $c\cdot x=0$**.
Allow all these choices. The span of the rows in $B$ consists of
$\chi_i$ times functions constant on the physical cosets, by dimension
and orthogonality. The switch preserves this span and its orthogonal
basis property. Every row in $P$ is fixed and column zero is unchanged.

For either $A=R,T$, all the entries of $F_A^\top F_Ae_0$ are unchanged
too. In the altered sum, $A\cap B$ is paired by $y\mapsto y+c$.
Wherever the multiplier could differ from one the two terms cancel.
This extra condition is what keeps the mixed class test itself fixed.

In the median rounds each input before applying the anchor is the
indicator of the next binary bit being zero. Indeed the first such
indicator times the anchor is a linear combination of two protected
rows of $A$. Therefore the count is exactly $(n/r)$ times the
indicator, and each site follows its own half retaining rank
$n/(2r)$. This proves the same assertion inductively for each bit.
The **full** forward images are fixed by orthogonality, and the
transpose inputs are supported on protected rows. Every final group
is a singleton, so the test at site zero extracts $e_0$ up to sign.
The column, the class product just proved invariant and the final
response are all fixed.

For either ordering, write $G=[F_A;F_{A'}D]/\sqrt{2n}$ with the
other panel denoted by $A'$. Every public trial $v$ is a protected
row in $A$ and $Dv$ is in the span of protected rows of $A$.
Hence $G^\top Gv=v/2$. In the first address procedure every update
halves $v$ or its current multiple. The squared change is half the
current energy, so no slow direction is recorded. Clipping is
inactive and the dyadic multiples lie on the stated grid through
the first successful test, since that test occurs before $\log_2 n$
halvings. The terminal squared lengths are at most twice the energy
threshold, $O(\sqrt n)$, below the positive-index cutoff
$\alpha n$ of that procedure. Thus its fitted bits are positive
multiples of the requested bits with margin greater than $1/2$.

For the accelerated version the optimum has residual
$2\tau v/(1+2\tau)$, by substitution in the gradient. Its squared
length is $O(\tau^2 n)=o(\rho n)$ in the parameters of that version.
The stated numerical tolerance preserves the short length and all
bits. In the actual iterations the measured vectors remain supported
on the single trial row, and physical clipping and grid rounding
preserve scalar multiples of $v$. In both versions even the
unrestricted forward outputs on $v,Dv$ are fixed, as are the full
transpose outputs used on protected rows. These facts give the
claimed identical transcripts.

## Where any candidate must have mass

Fix the additional observations on Walsh and its proposed $z$ satisfying
(1) there. Let
$$
  k_0=\text{least dyadic integer at least }W^2,\qquad
  k_1=\text{least dyadic integer at least }sW,\qquad k=k_0k_1 .
$$
In particular $k=\Theta(n^{1/4}/W^{7/2})$. Add to the list $S$ of
complete row probes every row with more than $n/(kW)$ scattered reads.
At most $k/W^5=o(s)$ rows are added. Write $Q=P\cup S$ and let
$J$ be the union of the column indices in the extra class tests.

Use $\widehat w=Hw$. Since $P\subseteq R\cup T$ and $D$ preserves
each of these Fourier panels, the squared mass of $\widehat z$ on
$P$ is at most $2|P|\sqrt n\,W^2=o(\|z\|^2)$ by (1), using
$|P|\le 2WK$. More explicitly, $P$ is itself a union of $L$-cosets,
so its $T$ part has exactly the same mass for $z$ and $Dz$.
The operator $HDH$ preserves $P$ and its complement, and its
restriction from $S\setminus P$ to $S\setminus P$ has norm at most
$2s\sqrt{2/K}<1/8$ by the Frobenius bound. Consequently for some
$w=z$ or $Dz$,
$$
                    \|1_{Q^c}\widehat w\|^2\ge \|w\|^2/16 .         \tag{2}
$$
Otherwise the mass outside $P$ of $\widehat{Dz}$ would have norm
at most $(1/8+1/4+1/4)\|z\|$, a contradiction.
Use $A=R$ for the first choice and $A=T$ for the second.

## A switch that retains mass after the observations

Draw $c$ uniformly from $E\setminus\{0\}$. Form $U$ as the span of
$\log_2 k_0$ independent uniform vectors in $(L+\langle c\rangle)^\perp$
and $\log_2 k_1$ independent uniform vectors in $c^\perp$.
Use the list of scalar products with these vectors as the label of
a frequency. Equal labels mean the same coset of $U^\perp$.
Require that $E$ realizes every label. Failure has probability
$O(k_0K/M+k/M)=o(1)$. Indeed for a nonzero combination involving
the second list the sum is uniform in $c^\perp$, with probability
$2/M$ of lying in $E^\perp$. For a combination of only the first
list the probability is at most $2K/M$. Take a union bound.
On success $|U|=k$ and every label occurs in each panel since each
contains a whole $E$-coset.

Discard every frequency coset meeting $Q$. A given $y\notin Q$ is
discarded with probability at most
$$
      \frac{|Q|}{M-1}+\frac{2|C_0|}{k_0}+\frac{|S|}{k_1}=o(1).
$$
First exclude $y+c\in Q$. Then for each protected $L$-coset the
first list separates $y$ from that entire coset except with
probability $1/k_0$. For each member of $S$ use the second list.

Let $w_B$ be the orthogonal projection of $w$ onto the Walsh span of
a coset $B$ and put $v=H1_{Q^c}\widehat w$. The restriction to
$c\cdot x=1$ commutes with every such projection since it mixes only
the two frequencies $y,y+c$. Before discards the expected squared
length of $v$ on this half is at least
$(\|v\|^2-\|1_{E^\perp}v\|^2)/2$. Also
$$
        \|1_{E^\perp}v\|\le\sqrt{n/M}+\sqrt{|Q|/M}\,\|w\|
                           =o(\|w\|).
$$
Use boundedness of $w$ and the Frobenius norm of the indicated
Fourier submatrix. Discards and rank failures lose $o(\|w\|^2)$
in expectation by the preceding probabilities applied to $v$.
On retained cosets $v_B=w_B$. By (2) there remains expected squared
length at least $\|w\|^2/40$, summed over the retained cosets on
the allowed half, counting failures as zero.

We must also keep the multiplier positive on some physical cosets.

* Each requested whole column blocks its coset of $U$ for all $B$.
  Each $j\in J$ blocks $j+E^\perp+U$ for all $B$. Indeed $A\cap B$
  is a union of cosets of $E\cap U^\perp$, so the altered part of
  $F_A^\top F_Ae_j$ vanishes off that set by character cancellation,
  and the multiplier is fixed on it, including at $j$. The same
  applies to the other panel. These blocked sites cost at most
  $k n^{3/4}W+skn/M=o(n/W)$ in total squared length, since on any
  union of physical cosets the projections are orthogonal and $|w|\le1$.
* A remaining scalar read at $(y,x)$ blocks only $x+U$ for the
  frequency coset containing $y$. Its lost squared length on success
  is bounded by
  $$
            k^{-1}\left|\sum_{u\in U}\chi_y(x+u)w_{x+u}\right|^2 .
  $$
  The expectation, counting failures as zero, is
  $O(k_0+k|\widehat w_y|^2/n+k/M)$. To see this use the same sum
  over the $k$ binary coefficient strings, counting repetitions
  even on failure for an upper bound. Condition on $c$ and the
  first list. Average over its $k_0$ strings in each of the $k_1$
  groups indexed by the second string. The nonzero groups are
  pairwise independent bounded averages, since the second list is
  sampled uniformly and distinct nonzero binary strings give linearly
  independent pairs of forms. Their common mean is
  $(\widehat w_y+\chi_c(x)\widehat w_{y+c})/\sqrt n$ by averaging
  over $x+c^\perp$. The zero group has magnitude at most one.
  Bounding the variance of the overall average by $1/k_1$ and
  using $\mathbb E_c|\widehat w_{y+c}|^2\le n/(M-1)$ gives the claim.
  Summing over the scattered reads outside $S$ now costs at most
  $O((k_0+k/M)n/W^6+\|w\|^2/W)=o(\|w\|^2)$ by the row count cutoff.

Thus some successful draw and one retained $B$ leave squared length
at least $\|w\|^2/(80k)$ on free cosets. Pick $i\in B\cap A$.
On each free physical coset $w_B$ is $\chi_i$ times the average
of $\chi_i w$ there, of magnitude at most one. The sum of the
absolute raw subtotals therefore dominates that squared length.
Choose the free multipliers to align those subtotals with the fixed
part of the response. This preserves every observation but gives
$$
             |(Fw)_i|\ge n/(80Wk)>n^{3/4}W ,
$$
contradicting (1).

## Matching row cost and an escape by fresh products

Pick $y\notin R\cup T$. The sign $z_x=\chi_y(x)(-1)^{u\cdot v}$
and its modulation $Dz$ each have $4^j$ Walsh frequencies, all in
$y+L$ outside both panels. Read these $2\cdot4^j=\sqrt{2K}$ rows.
If unchanged, the sign gives zero by orthogonality. Otherwise any
changed row divided entrywise by its Walsh prediction gives $\sigma$.
With fresh products instead, try $\chi_y$ and test it by both forward
products. On failure a nonzero tested row must have changed, so read it
to get the same multiplier.

Once $\sigma$ is known, try the characters $\chi_l$ for
$l\notin R\cup T$. Unchanged rows contribute zero. Upper bound the
energy by charging **every** tested row as switched. Over all $n$
characters these upper scores sum to $2rn^2$ by Parseval, so the
minimum outside the panels is at most $2rn^2/(n-2r)$, within the
target. All upper scores use two Walsh convolutions of the squared
raw transforms of $\sigma,D\sigma$ with $1_R,1_T$ respectively.
This costs $O(n\log n)$ work after reading the multiplier.

## Small factors and a failing word

Take $n=2^{20}$, the low six bits for $E$ and the low five for $L$.
Use just the short binary code. The row with label $192=64+128$
is in $R$, outside the code. Switch rows whose four bits of values
$64,128,256,512$ agree with $192$. Flip where bits $32,1024$
are both set. The pairing by $32$ fixes the class test at zero,
while the switch moves half the amplitude of the previously untested
character at $192+1024$ into row $192$.

This checks the code and modulated code supports, the two entire
class products by their Walsh coefficients, and the exact raw
responses using transforms of orders 32 and 4. The parameter choices
illustrate the mechanism below the asymptotic sizes.

~~~sh
python3 -B - <<'PY'
from collections import Counter
n=1<<20
E=range(64)
h=n-64
C={0}|{1<<j for j in range(20)}
R={v^i for v in C|{192} for i in E}
T={h^i for i in R}
assert len(R)==len(T)==1024 and not R&T
def switched(i):
    return (i&960)==192
def walsh(axes,values):
    return {i:sum(x*(-1)**((i&j).bit_count()) for j,x in zip(axes,values))
            for i in axes}
D=walsh(range(32),[(-1)**((x&1)+((x&6)==6)+((x&24)==24)) for x in range(32)])
S=walsh([0,32,1024,1056],[1,1,1,-1])
assert D[0]==0 and max(map(abs,D.values()))==8 and sum(S.values())==4
for A,anchor in [(R,0),(T,h)]:
    protected={anchor^i^f for i in C for f in range(32)}
    assert protected<=A and not any(map(switched,protected))
    image=Counter()
    for i in A:
        for j,a in (S if switched(i) else {0:4}).items():
            image[i^j]+=a
    assert image==Counter({i:4 for i in A})
y=192^1024
assert not {y^i for i in range(32)}&(R|T)
def response(i,d):
    coeff=S if switched(i) else {0:4}
    return sum(t*coeff.get(i^y^j,0) for j,t in d.items())*(n//128)
energy=sum(response(i,{0:32})**2 for i in R)+sum(response(i,D)**2 for i in T)
assert response(192,{0:32})==n//2 and energy==n*n//2
print(len(R),len(T),response(192,{0:32}),energy)
PY
~~~

Expected output is `1024 1024 524288 549755813888`.
The remaining issue is to use fresh responses to change direction
without assuming all erroneous rows share one multiplier.
