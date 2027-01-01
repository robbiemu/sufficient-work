# What a dense signing oracle lets a selector avoid

The [previous update](../hs-pair/mean.md) needs a local weighted
second-moment bound. The [possible histories](../hs-pair/focus.md) by
themselves impose no obligation to visit an expensive request. Here are
three distinctions about this issue.

* A **sharp global indicator solver** already handles the flat pair in
  one call, including fully mixed pairs. This observation uses the full
  peak guarantee.
* With **local near-mean replies**, whole lines and bounded products by
  the relative action, even choosing the weights and order freely can
  leave a polynomial cost. The example has two disjoint sets of exactly
  $\sqrt t$ heavy labels. The local helper supplies exact reports as
  well and can use a fixed rule on the whole example family.
* Allowing the helper to work on **every prescribed half** changes the
  available products. Exact reporting on those supports alone recovers
  bounded integer products through the physical table.

The second statement tests what a strategy can guarantee from that
interface. It does not establish a lower bound for a particular
implementation of dense signing, for unrestricted scattered reads, or
for physical forward and transpose products.

## A sharp half indicator already gives the pair

For a raw order-$d$ sign Hadamard $A$ and a prescribed relative sign
diagonal $D$, use the raw sign Hadamard
$$
                 \begin{pmatrix} A&A\\AD&-AD\end{pmatrix}.
$$
The two row groups are orthogonal by cancellation. Take the normalized
indicator on the first $d$ columns. Its signed raw images are $Az/\sqrt d$
and $ADz/\sqrt d$. The one-input threshold at order $2d$ is exactly
$\sqrt{2\ln(8d)}$, the two-input threshold at order $d$. Absorb the first
input's signs into the returned word. This is the two-table instance of
the stacking in [the mixer](../hs-pair/mixer.md#a-table-carrying-successive-private-tests).
Each simulated scalar probe costs one original sign read. A forward or
transpose product on the lift costs two products of the corresponding
orientation on $A$, with at most doubled input height, and $O(d)$ other
work. There is no requirement on the block layout.

The same argument allows two independent tables and signed supports of
equal size $a$ when a normalized indicator of density $a/(2d)$ is
available. Give the common sites the same latent names and pair the
remaining sites bijectively. Permute and sign each table's columns to
put its support at the same $a$ names in the first half. Pull the output
signs back along these names, filling unused sites arbitrarily. A shared
physical site receives just one sign. This costs $O(d)$ setup.

These implications use the indicator premise itself on a larger
matrix. A near-mean guarantee on a single set of weights gives no such
peak bound. For example, uniform weights make every full word attain
the mean by Parseval, including a copied row of peak $\sqrt d$.

## A steering obstruction for the local guarantee

Take the [two-set construction](../hs-pair/reached.md) with
$p=2^\ell$, $m=2p^3$, $t=16p^{12}$ and
$$
             q=\left\lfloor p/(64(c+4)\log_2 t)\right\rfloor ,
$$
where $c\ge0$ is fixed. Here $m$ counts latent positions. Use independent
blocks $A$ of order $t$, the same balanced prescribed diagonal $D$ in
each, and the public mixing maps $O_i$ and physical $(b,x)$ labels of
[the hidden positions](../hs-pair/free.md). The relative action is
$C=ADA^\top/t$. One ordinary call returns a whole physical row or column
of $A$, or $Cv$ for an integer vector of maximum magnitude $t^c$ or
less. Strategies are deterministic with worst-case costs and all computation between calls is free. In addition allow the following helper
at **one call per request**.

Fix the cap $k$ on edits per request. Choose a set $S$ within $k$ edits (symmetric difference) of the full
set or either sign class of $D$, with $0\le k\le t/4$. Put
$\alpha=|S|/t$. Choose arbitrary nonnegative weights $w_{ir}$ on the two
outputs, normalized by their joint maximum, and let
$\mu=\sum_{i,r}w_{ir}/(2t)$. For tolerance $\epsilon>0$ require
$$
       2\alpha\epsilon\mu\ \ge\
                  2/\sqrt p+4\sqrt{k/t}+2k/t .                    \tag{1}
$$
Allow zero weights separately. Return a signed indicator $z$ on $S$ and
both exact reports $Az,ADz$, with
$$
   L_w(z)=\sum_{i=0}^1\sum_r w_{ir}((AD^i z)_r/t)^2
                       \le (1+\epsilon)2\alpha\mu .
$$
The right side is $1+\epsilon$ times the uniform-sign mean.
Condition (1) permits every fixed positive normalized weight mean $\mu$ and tolerance,
even inverse-polylogarithmic ones, if $k\le t^\delta$ for fixed
$0\le\delta<1/12$ and $t$ is large. Simultaneous presigning by any
diagonal of signs is harmless by undoing it on the answer.

### A public prediction with exact reports

Replace every inner reflection $U_j$ by identity to form $C_0$ via the
public $O_i$. This is orthogonal with only off-diagonal type blocks.
For every completion in the construction and every physical $y$,
$$
                    \|(C-C_0)e_y\|\le1/\sqrt p .                  \tag{2}
$$
Indeed the corresponding row of $O_i$ has one coefficient of absolute
value $1/\sqrt m$ at each $j$. An inner reflection is $I-vv^\top/(2p)$,
with $v$ a signed indicator of $4p$ labels. Its change to any unit
coordinate has norm at most $1/\sqrt p$. Square and sum over $j$, then
use the orthogonal output mix. The estimate needs no observation of
which labels actually changed.

Use a closest unedited set $S_0$ with a fixed tie rule. Try copying row
$y$ restricted to $S_0$. The two true images in units of $t$ are
$$
 (e_y,Ce_y)\quad\text{or}\quad
 (u,\sigma u),\qquad u=(I+\sigma C)e_y/2
$$
for full support or the class $D=\sigma$ respectively. Predict them
with $C_0$ and minimize predicted cost over $y$, breaking ties by index.
The predicted average is exactly $2(|S_0|/t)\mu$. For full support use
orthogonality, and for a class use that $(I+\sigma C_0)/2$ is an
orthogonal projector of diagonal $1/2$. This uses symmetry and zero
diagonal of $C_0$ from its type blocks.

On vectors of norm at most one, a weighted squared norm with weights in
$[0,1]$ changes by at most twice the Euclidean change. By (2), the loss
relative to the prediction is at most $2/\sqrt p$ in total, including
the class case where both vectors change by at most $1/(2\sqrt p)$.
Use the same copied row restricted to $S$. Each image changes by at
most $\sqrt{k/t}$ by orthogonality. The mean changes by at most $2k/t$.
This proves legality by (1). A whole row and $Ce_y$ give the word and
unedited reports. Fetch the at most $k$ changed columns to update both
reports exactly. Thus this fixed helper costs at most $k+2$ ordinary
calls to simulate, independently of how the parameters were selected.

### The cost of an arbitrary final mask

The [two-set adversary](../hs-pair/reached.md#route-both-halves-to-one-position)
gives, for any returned full word on a block with at most $q$ ordinary
calls, a compatible completion with
$$
       \sum_{i=0}^1 \|1_{R_i}AD^i z/t\|^2
                    \gtrsim 1/(m p^2\ell^2),                       \tag{3}
$$
where $R_0,R_1$ are fixed, disjoint and each has size $\sqrt t$.
Use zero background weights there. The mean is $2/\sqrt t$, so the
factor above it is $\Omega(p/\ell^2)$. The simulated helper remains
legal on every completion, including repeated adaptive requests. Thus
even the single concentrated selection costs
$\Omega(t^{13/12}/((k+2)\log t))$ in total call length in this model,
without requiring any final report.

For a global test let $B$ be the least dyadic at least
$t\log_2^6(2t)$, $d=Bt$. Use the outer Walsh of order $B$ as in
[the paired comparison](../hs-pair/profile.md). With at most
$Bq/(2(k+2))$ calls in total, at least $B/2$ blocks use at most $q$
ordinary calls after simulation. Interleave the independent adversaries
in any order and complete those blocks by (3) on their respective
returned words. This uses the online construction of
[the hidden positions](../hs-pair/free.md#reserving-reflections-against-later-probes)
with the two high sets in the cited modification. Blocks exceeding
$q$ can be completed before their next ordinary call.

If the final normalized peak is $\lambda$, Parseval on the outer Walsh
gives $\sum_b ((A_bD^i z_b)_r/t)^2\le (B/t)\lambda^2$ for each $i,r$.
Summing over the two heavy sets forces
$$
           2 B\lambda^2/\sqrt t\ \gtrsim\
                   B/(mp^2\ell^2),\qquad
                    \lambda=\Omega(\sqrt p/\ell).
$$
This exceeds $\sqrt{2\ln(8d)}$ eventually. At $k=0$ the resulting
length bound for a sharp pair is
$\widetilde\Omega(d^{1+1/24})$. The power loss persists for
$k\le t^\delta$ with any fixed $\delta<1/12$. This argument puts
no update rule on the strategy and requires no particular weight
profile to be reached. In particular it also covers strategies that
discard all supplied words when forming the final mask.

## When every half can be requested

Suppose instead that on **any** specified half of an even order-$t$
table $A$ we may obtain a signed indicator on that half together with
its exact image. Uniform weights suffice. Give the strategy one column
$Ae_a$. Then any bounded integer $Av$, $\|v\|_\infty\le M$, takes at
most $2\lceil\log_2(2tM+1)\rceil$ such requests in addition. This is a
same-table version of [the parity iteration](../hs-safe/align.md).

At each digit let $S$ be the odd coordinates of the current $v$.
If $|S|$ is odd use $S'=S\mathbin{\triangle}\{a\}$, otherwise $S'=S$.
Split $S'$ into two equal parts. Add the same $t/2-|S'|/2$ outside
coordinates to both, possible since $|S'|\le t$. Request the two halves.
Their reported words sum to a vector of odd set exactly $S'$. Add
$e_a$ if the original size was odd. The resulting $u$ and $Au$ are
known, so continue at $(v-u)/2$. This is integral regardless of the
reported signs. The successive images with binary place values give
the original image modulo $2^L$ after $L$ digits. The displayed choice
of $L$ makes the residue unique in $[-tM,tM]$ in each output. The
overhead is $\widetilde O(t)$ short arithmetic for polynomial $M$.
An available odd-size signed report can replace the single column by
toggling its entire known support in the same argument.

For example at $t=8$ the odd set $\{0,2,5\}$ with anchor $0$ gives the
two halves $\{1,2,3,4\}$ and $\{1,3,4,5\}$. Any two reported signs on
a common site add to an even number. At $4\mid t$ the anchor or another
source of odd parity matters to this construction, since every sum of
half indicators has an even number of odd sites.

Thus the negative result for full or nearly designated supports leaves
the dense lemma on all prescribed supports open as a route to
selection. Repeating the conversion on the transposed table gives
transpose products if that orientation of the helper is supplied.
Already [forward products](forward.md) carry more information on the
actual examples. The remaining test is how to exploit physical
products on arbitrary tables, including ones with no known layout.

## Exact check

Use an order-32 two-type proxy with one reflection on eight Walsh
frequencies. Its column perturbation attains (2) with $p=2$. This
checks the sharp lift and the parity recurrence with freely varying
signs. It does not simulate the reservation adversary or its asymptotic
call budget.

~~~sh
python3 -B - <<'PY'
from math import log
def W(x,y):
    return 1-2*((x&y).bit_count()&1)
def mv(A,x):
    return [sum(a*b for a,b in zip(r,x)) for r in A]
n,p=16,2
t=2*n
A=[[W(y,x)*W(i,b)*(-1 if i and y<4*p and x%(4*p)==0 else 1)
    for b in range(2) for x in range(n)] for i in range(2) for y in range(n)]
D=[1]*n+[-1]*n
B=[[a*d for a,d in zip(r,D)] for r in A]
H=[r+r for r in A]+[r+[-a for a in r] for r in B]
assert all(mv(H,r)==[2*t*(i==j) for j in range(2*t)] for i,r in enumerate(H))
z=[(-1)**(((x&1)*((x>>1)&1))+(((x>>2)&1)*((x>>3)&1))) for x in range(t)]
out=mv(H,z+[0]*t)
assert out==mv(A,z)+mv(B,z) and max(a*a for a in out)<=2*t*log(8*t)
deltas=[sum((a-t*(k==(y^n)))**2 for k,a in enumerate(mv(B,r)))
        for y,r in enumerate(A)]
assert max(deltas)*p==t*t
v=[((j*j+7*j+4)%31)-15 for j in range(t)]
v[0]+=sum(v)%2==0
x=v[:]
L=(2*t*max(map(abs,v))).bit_length()
got=[0]*t
for k in range(L):
    S={i for i,r in enumerate(x) if r%2}
    odd=len(S)%2
    if odd: S^={0}
    half=len(S)//2
    pad=sorted(set(range(t))-S)[:t//2-half]
    u=[int(odd and i==0) for i in range(t)]
    for a,T in enumerate((sorted(S)[:half],sorted(S)[half:])):
        assert len(T+pad)==t//2
        for i in T+pad: u[i]+=W(k+a,i)
    assert all((a-b)%2==0 for a,b in zip(x,u))
    x=[(a-b)//2 for a,b in zip(x,u)]
    got=[a+(b<<k) for a,b in zip(got,mv(A,u))]
assert all((a-b)%(1<<L)==0 for a,b in zip(got,mv(A,v)))
print(max(map(abs,out)),max(deltas),L)
PY
~~~

The maximum raw output, maximum squared perturbation in units of
$t^2$ times the normalized one, and digit count are `16 512 10`.
