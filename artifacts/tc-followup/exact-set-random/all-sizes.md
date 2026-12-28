# A matching policy at every cut

Use the [same model, notation and lower bound](README.md). Fix the
names of the two sides even when their sizes tie. For all $1\le a\le b$
the sharp expected factor is
$$
  1+r,\qquad
  r^{-1}=\frac b{C_a}+\frac a{C_b},\qquad
  C_a=\frac{a+1}{2},\qquad C_b=\max\left(\frac{b+1}{2},b-a\right).
$$
The bound includes arbitrary common ordered block prices as in the
single-switch proof. The extra step is to let the large-side branch
return once if it learns enough after switching.

Throughout this note $x$ is optional mass on side $a$ and $y$ on side
$b$. Completing $a$ costs $n-y$, completing $b$ costs $n-x$. For
example if $x>y$, starting on $a$ risks paying $x-y$ extra. If the
reader starts on $b$ and changes its mind, it may still run up to $x$
extra. A return will reduce the latter bound.

## Procedure

Start with the same probabilities $p_a=rb/C_a$, $p_b=ra/C_b$.
For starting side $s$ put
$$
 H_s=s-C_s,\qquad D_s=\frac{C_s(C_s-1)}{2s}.
$$
Use the [single switch](README.md#a-single-switch) with a uniform
threshold on $[H_s-D_s,H_s]$. A negative threshold prevents a switch.
When $s=1$ use the constant zero. Write $F_s(v)$ for the probability
the threshold reaches $v$.

Only when switching from $b$ to $a$, use the [sampling lemma](sampling.md)
again on $a$, drawing fresh labels from all $a$ positions, including
full ones. Test the observable upper bound $\bar z$ on $y$ at each
completed $a$ round including zero. If $\bar z\le C_b$, return to
finish $b$. Otherwise complete $a$. Preserve all paid prefixes.

The single-switch estimate used below is
$$
               (s-z)_+-F_s(z)J_s(z)\le C_s.
$$
Indeed $D_s\le J_s(H_s)=s^{-1}\sum_{j=1}^s(C_s-j)_+$ by summing the
progression, so the previous argument applies. At $s=1$ the estimate
is immediate. The quantity $z$ always refers to the starting orientation
of the estimate.

## When $x>y$

For the $a$ orientation the sign argument in the
[savings bound](README.md#an-observable-bound-on-savings) gives
**$z=y$**. Its alternative $y<z$ would force $x\le y$ since $a\le b$.

Starting on $a$, the expected excess is at most
$$
                           C_a-\frac{a-x}{4}.
$$
To see the improvement, let $u_i\in[0,1]$ be each winner's optional
tail charge, of sum $x$. In the unswitched uniform order the pivot
rank $T$ is that of the weakest winner. If the threshold misses $y$,
the excess is $a-y-(a-x)$. If the threshold reaches $y$, then
$y\le H_a$. Put $h=\lfloor a-y\rfloor\ge a/2$. A switch occurs by
$\min(T,h)$ if it occurs at all, and it must occur if $T\le h$.
Thus the excess is at most
$$
      \min(T,a-y)-\sum_{i\text{ in first }\min(T,h)}(1-u_i).
$$
On switching this follows by charging only the designated winners.
Without a switch use $T>h$ and the full deficit $a-x$. The pivot is
in this sum with probability $h/a$. Each other winner is in it with
probability $h(2a-h-1)/(2a(a-1))\ge1/4$, by placing it before the
pivot. This subtracts at least $(a-x)/4$ in expectation from the
single-switch estimate.

Starting on $b$, a switch requires the threshold to reach $x$, hence
$y<x\le H_b\le C_b$. In the fresh $a$ rounds the return occurs by
the pivot because $z=y$ there. The only possible excess is optional
work on $a$ through that pivot. Conditional on the history at the
switch, its expectation is at most $(x+u_{\rm pivot})/2$, as every
other winner precedes the pivot with probability one half. The
unconditional bound is $(x+1)F_b(x)/2$.

To combine, divide by $r$. The needed inequality is
$$
  \frac{x+1}{2C_b}F_b(x)
  \le \left(1+\frac{b}{4C_a}\right)\left(1-\frac xa\right).
$$
It suffices to treat $0<x\le H=H_b\le a$. The left side is at most
one and also at most
$$
       \frac{H-x}{2D_b}
       \le \frac b{C_b}(1-x/H)
       \le \left(1+\frac b{2(H+1)}\right)(1-x/H).
$$
Here $x+1\le H+1\le C_b$ and $b\le2C_b$. The right side of the needed
inequality is at least the convex combination of one and this last
bound with weights $1-H/a,H/a$, since
$(a-x)/(a+1)\ge(H-x)/(H+1)$. This proves total expected excess at
most $r(n-x)$.

## When $y\ge x$

Starting on $b$, the excess is at most $y$ on every path by the total
price cap $n$. If $y>C_b$, returning is impossible because the bound
used to return is always at least $y$. Hence expected excess on this
branch is at most $\min(y,C_b)$. Starting on $a$, the switch costs
at most $y$ extra and requires the threshold to reach $y$.

After dividing by $r$ it remains to check
$$
  \frac b{C_a}yF_a(y)
  \le b-y+\frac a{C_b}(C_b-y)_+ .
$$
Only $y\le H_a$ needs checking. Put $f=F_a(y)$. Since
$C_b\ge C_a$ and $1-yf/C_a\ge0$, replacing $C_b$ by $C_a$ and then
$b$ by $a$ makes the inequality harder. It now asks for
$y(1+(a/C_a)(1+f))\le2a$. The uniform threshold gives
$y\le H_a-fD_a\le a(1/2-f/8)$. Therefore the left side is at most
$a(1/2-f/8)(3+2f)\le15a/8$ on $[0,1]$. This proves total expected
excess at most $r(n-y)$ and completes the match.

## Why keep the return

Deleting the return from **this particular policy** can break the bound.
Take seven of 22, query $(1,1,1)$, visible first coordinate and prices
1 then 99. Use six rows $(1,1,1)$, one $(1,0,-1)$ and fifteen
$(-1,0,-2)$. The weakest winner has score zero. The best outsider
has score $-3/\sqrt5$, strictly between $-\sqrt2$ and $-1$.
Every winner needs the first block, every loser both. Thus $x=6.93$,
$y=0$ and the optimum costs $15.07$ in full-row units.

Starting on seven, the bound on $y$ stays at 15 through ordinary
winners, then falls to zero when the weak one finishes. Its mean rank
is four, giving expected excess $3.96$. Starting on fifteen, the first
finished loser forces all seven first blocks and cuts the bound on $x$
from 7 to $6.93$. It stays there. This triggers a switch with probability
$0.07/(28/15)=3/80$. Once switched, finishing the seven outright would
cost $6.93$ extra. Returning at the weak winner instead costs $3.96$
extra on average. The start probabilities are $30/37$ and $7/37$.
The [exact regression](general.py) gives
$$
  \frac{123169}{101380}<\frac{45}{37}<\frac{493243}{405520}
$$
for the policy with return, the target and the shortcut respectively.
Whether a different one-switch policy attains every cut remains open.
