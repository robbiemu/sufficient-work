# Two weaker reports suffice for exact row sums

Let $A$ be an arbitrary raw sign Hadamard of dyadic order $n$, supplied
entry by entry. Consider two deterministic tasks on this class.

* **Few mistakes.** Return the row sums, with at most $K$ wrong entries.
  They can be anywhere, unmarked and arbitrarily wrong.
* **Coarse values.** Approximate every row sum within absolute error $B$.
  All entries may be wrong.

The tasks may use unrelated algorithms. The first one may miss the
same rows every time, even on adaptive inputs. Set $l=1+\log_2 n$ and
take known integers $K,B\ge 1$ with
$$
                      8 K(2Kl+B)\le n .                               \tag{1}
$$
**Same-order theorem.** Exact row sums take $O(l^2)$ calls to each task
at order $n$ and $\widetilde O(n)$ additional charged work. More precisely,
the first task is needed once on $A$ and then on column signings of
$A^\top$. Only the second task is needed on column signings of $A$.

For example one can take $K=\lfloor n^{2/5}\rfloor$ and
$B=\lfloor n^{11/20}\rfloor$ at sufficiently large orders. A single
reporter satisfying both requirements also suffices. Below we replace
the second task by **one bit per row**, correct only when the magnitude is
larger than $\sqrt n$ times any fixed power of $\log(2n)$, using orders
up to $n\,\mathrm{polylog}(2n)$. This gives a near-linear equivalence with
exact sums, in either charged work or scalar probes, for the combination
of that bit task and the first task with $K=o(\sqrt{n/l})$.

The [earlier two-sided repair](../hs-safe/path.md) uses two estimates
with unmarked errors and scalar access, with $\widetilde O(nK)$ charged
work in its stated range. Here the extra information comes from calling
the reporters again. A large error in a transposed prediction can be
capped because the vector it should represent is the image of a sparse
residual. One coarse forward product then certifies an interval for
**each** correction. No uncertain row needs a full scan.

## Correcting the sparse error

For integer input $u$, $\|u\|_\infty\le M$ with $M\ge1$, take
$b=1+\lfloor\log_2 M\rfloor$ signed binary digits, each in
$\{-1,0,1\}^n$. Write each digit as the average of two sign words.
Each sign word means a column signing followed by row sums. Consequently

* using the first task, the product is exact off at most $2Kb$ coordinates
  by a union bound,
* using the second, the error is at most $(2^b-1)B\le 2MB$ on every
  coordinate.

Initialize $y$ by rounding and clipping the first report to integers
in $[-n,n]$. Maintain
$$
 e=A\mathbf1-y,\qquad |\operatorname{supp} e|\le K,\qquad
 \|e\|_\infty\le R .
$$
Start with $R=2n$. At each step form an estimate of
$$
                 v_*=A^\top e=n\mathbf1-A^\top y
$$
using the first task on $A^\top$ as above. Round the result to integers
and clip to $[-KR,KR]$, obtaining $v$. Since $\|v_*\|_\infty\le KR$,
at most $h=2Kl$ entries differ and $\|v-v_*\|_1\le2hKR$.

Use the second task on $A$ with $M=KR$ to obtain $w$ estimating $Av$.
All entries of $A$ have magnitude one and $Av_*=ne$. Thus
$$
           \|w-ne\|_\infty
           \le 2BKR+\|v-v_*\|_1
           \le 2(B+h)KR\le nR/4 .                                    \tag{2}
$$
For each $i$, take the integer closest to zero in
$[w_i/n-R/4,w_i/n+R/4]$. This interval contains the true $e_i$. The
chosen integer lies between zero and $e_i$, with distance at most $R/2$
from $e_i$. Add it to $y_i$. This preserves every exact entry, keeps
$y$ in $[-n,n]^n$, and allows halving $R$. Stop at $R<1$.

For a single correction with $R=8$, if $w_i/n=5.25$ the integer
possibilities are $4,5,6,7$. Adding four leaves an error from zero
through three. With $w_i/n=-1.5$ the interval includes zero so the
estimate is left alone. Even if all other entries change their error
locations in every report, a correct entry of $y$ stays correct.

There are $O(l)$ steps with $O(l)$ calls each. All signs of the supplied
tables require one physical read each on demand. One can clip before
rounding, and search for the bounded integers and their digits by binary
search. All bounds on the integers used outside the reporters are
polynomial in $n$. This pays for the reduction in the
[charged model](../kh-sprint-2026-12-19/h1/scan.md#statement).

## Just the sign of sufficiently large sums

For the bit task at order $m$, return a sign on every row. Its only
obligation is the true sign when the absolute row sum exceeds
$\tau(m)$. We show that $\tau(m)=O(\sqrt m\log^a(2m))$, for any fixed
$a\ge0$, suffices to obtain the coarse report at order $n$ with
$B=2g$, where
$$
                    g=2^{\lceil(\log_2 n)/2\rceil}.
$$
Write $s=A\mathbf1$. Its squared norm is $n^2$. We first construct a
simultaneous comparison to thresholds $t_i$ that are nonnegative
multiples of $g$ at most $n$, with $\sum_i t_i^2\le8n^2$. Given
arbitrary row signs $\sigma_i$, the answer is the sign of
$\sigma_i s_i-t_i$ whenever its magnitude exceeds $g/4$.

### A public offset for each row

For any power of two $g\le T\le n$, set $h=n^2/T^2$. An order-$n$
Walsh table can be column signed to have row sums of magnitude $T$ on
exactly $h$ rows and zero elsewhere. In binary indices take
$2r=2\log_2(n/T)$ of the column bits, sign by
$$
                 (-1)^{x_1x_2+\cdots+x_{2r-1}x_{2r}},
$$
and leave the other bits unused. Each pair has Walsh sums $2,2,2,-2$.
Each unused bit requires zero row frequency and contributes a factor
two there. This gives the stated support and amplitude.

For each $T$ take the set of indices with bit $T$ present in $t_i$.
It has size at most $8h$. Partition it into at most eight chunks of
size at most $h$. Extend each chunk to $h$ positions and move the
nonzero Walsh sums there by a row permutation. Use two copies with
row signs chosen so both give $-T$ on the chunk and cancel on the
extra positions. Together all the pairs give row sums $-2t$.
For instance at $n=16$, $T=8$ the unsigned support size is four.
A desired offset on three rows uses one cancelling fourth row.

Take a dyadic $D$ and the least dyadic $L\ge 2D(1+8l)$. Use $2D$
copies of the private table with rows signed by $\sigma$, and $D$
copies of the whole public list. Fill remaining slots with cancelling
pairs. Denote the resulting $L$ tables by $F_b$. Supply the single
order-$Ln$ table
$$
         H[(u,i),(b,j)]=W_L[u,b] F_b[i,j],
$$
where $W_L$ is raw Walsh. Summing the row inner products over $j$
first proves $HH^\top=LnI$. At $u=0$ the row sums are exactly
$2D(\sigma_i s_i-t_i)$. Hence one bit call works if
$\tau(Ln)\le Dg/2$. For example $D$ the least power of two at least
$l^{\lceil 2a\rceil+2}$ works for all sufficiently large $n$ since
$L=O(Dl)$ and $\log(2Ln)=O(l)$. A scan handles bounded orders.

### Finding the thresholds

With zero thresholds and all row signs positive obtain signs $\sigma_i$
and put $a_i=\sigma_i s_i$ for the analysis. Then $a_i\ge-g/4$.
Start all rows active. Compare to $T=g,2g,\ldots,n$ on the active
rows, setting all inactive thresholds to zero and ignoring those replies.
Keep only the positive replies active. The first squared threshold sum is
$ng^2\le2n^2$. At a later level an active index has
$a_i\ge T/2-g/4\ge3T/8$, so the squared threshold sum is at most
$(8/3)^2 n^2$.

Let $p_i$ be the largest accepted level or zero. For $p_i=0$ we have
$-g/4\le a_i\le5g/4$. For $p_i=n$ we have $n-g/4\le a_i\le n$.
Otherwise
$$
                   p_i-g/4\le a_i\le2p_i+g/4 .
$$
Set $q_i=p_i$. For $T=n/2,n/4,\ldots,g$ test $q_i+T$ on indices with
$T<p_i<n$, ignoring all others with zero threshold. Increase $q_i$
by $T$ on positive replies. Every tested threshold is at most
$2p_i\le(8/3)a_i$, so the energy bound still holds. Before a test on
that row the upper endpoint is $q_i+2T+g/4$ and the lower endpoint is
$q_i-g/4$. After the test the same bounds hold with the updated $q_i$
and $2T$ replaced by $T$, even for an arbitrary reply in the tolerance
interval. Thus $|\sigma_i q_i-s_i|\le5g/4$ everywhere.

This uses $O(l)$ calls at order $Ln$. One may store the permutations,
orientations and signs explicitly in $\widetilde O(n)$ work. Each
requested table entry needs at most one physical read and polylogarithmic
work on the binary indices. This also applies under column signings of
the private table. The construction and comparison algorithm therefore
give the claimed coarse report. With $K=o(\sqrt{n/l})$, (1) now holds
eventually. The reverse implication simply uses exact sums for both tasks.

## Where the correction stops

Take $n=q^2$ for dyadic $q$ and $A=W_q\otimes W_q$. Switch the all-plus
rectangle in rows $(0,i)$ and columns $(b,0)$ to minus, obtaining $A'$.
For a changed and an unchanged row the dot-product change vanishes
because $\sum_b W_q[a,b]=0$ at $a\ne0$. Pairs both changed or both
unchanged keep their dot products. The two tables give different row
sums. For **every** sign input and either orientation their answers
differ in at most $q$ entries, by at most $2q$ each. A reporter always
returning the products of $A$ is therefore valid on either table for
$K=q$, $B=2q$. At $q=4$ it can hide four errors of size eight on the
all-ones input. This obstructs correction from just those same-order
signed-product answers at the square-root boundary. A physical read
inside the rectangle distinguishes this pair.

The two premises of the reduction are open for unrestricted tables
at the indicated near-linear costs. The [two-flat-input
test](../../docs/hs-pair.md#the-two-input-test) already requires cheap
exact sums in probes. The reduction separates which information must
be supplied to recover them with a charged algorithm. It gives neither
an unrestricted lower bound nor an HS mask. Can the few-mistakes
reporter by itself supply the large-sum signs at comparable charge?

## Finite checks

This checks the Walsh amplitudes and **all** ambiguous one-row comparison
paths through order 256. At order 4096 it tests (2) with changing
transpose errors at the full union bound and simultaneous forward errors
at the full magnitude bound. The latter test starts from products computed
by a fast Walsh transform. It can inject more error than the digit calls
would actually produce. It does not implement either assumed reporter.

~~~sh
python3 -B - <<'PY'
def walsh(v):
    a = v[:]
    h = 1
    while h < len(a):
        for j in range(0, len(a), 2*h):
            for i in range(j, j+h):
                a[i], a[i+h] = a[i]+a[i+h], a[i]-a[i+h]
        h *= 2
    return a

for b in range(9):
    n, g = 1 << b, 1 << ((b+1)//2)
    levels = [1 << j for j in range((b+1)//2, b+1)]
    for T in levels:
        r = b-(T.bit_length()-1)
        w = [(-1)**sum((j >> (2*i)) & (j >> (2*i+1)) & 1
                       for i in range(r)) for j in range(n)]
        assert [abs(x) for x in walsh(w) if x] == [T]*((n//T)**2)
    def bits(d):
        return [u for u in (-1,1) if 4*u*d >= -g]
    for s in range(-n,n+1):
        for sign in bits(s):
            a = sign*s
            states = {(0,True)}
            for T in levels:
                states = {(T,True) if u == 1 else (p,False)
                          for p,on in states for u in (bits(a-T) if on else [-1])}
            pairs = {(p,p) for p,_ in states}
            for T in reversed(levels[:-1]):
                pairs = {(p,v+T if u == 1 else v)
                         for p,v in pairs for u in (bits(a-v-T) if T<p<n else [-1])}
            assert all(4*abs(a-v) <= 5*g for _,v in pairs)

n,K,B = 4096,2,128
h = 2*K*n.bit_length()
assert 8*K*(B+h) <= n
x = [(-1)**((j & (j >> 1)).bit_count()) for j in range(n)]
s = walsh(x)
y = s[:]
y[0],y[-1] = -n,n
R = 2*n
while R:
    e = [a-b for a,b in zip(s,y)]
    assert sum(v != 0 for v in e) <= K and max(map(abs,e)) <= R
    v = walsh(e)
    for j in range(h):
        i = (j+R) % n
        v[i] = -K*R if v[i] >= 0 else K*R
    for i,w in enumerate(walsh(v)):
        w += (1 if w >= n*e[i] else -1)*2*B*K*R
        assert 4*abs(w-n*e[i]) <= n*R
        step = max(0,(4*abs(w)-n*R+4*n-1)//(4*n))
        y[i] += step if w >= 0 else -step
    R //= 2
assert y == s
print('Walsh amplitudes, threshold paths and clipped corrections passed')
PY
~~~
