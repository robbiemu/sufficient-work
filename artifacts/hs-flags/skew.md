# A miss on every large predicted row at minimum distance

The [sparse bank argument](hot.md) at $b=1$ uses more than distance
$n$. Here a single unit input and a proposed mask satisfy its threshold
test and even have small exponential sums at both exponents. The
predictor and the actual table agree on every tested row throughout
the support. A [weighted panel](panel.md) can also miss, yet the peak
on the actual table is too high. This tests what follows from those
conditions on a proposal. We make no claim that the circuit walk
returns it.

## A small skew Hadamard

Number from zero. Starting at $[1]$, iterate
$U\mapsto\left(\begin{smallmatrix}U&U\\-U^\top&U^\top\end{smallmatrix}\right)$
four times to obtain $Q$. Let $B$ be binary Walsh of order 16 with
row $i$ negated when bit $i$ of 247 is one, low bit first. Set
$$
 P=\begin{pmatrix}Q&B\\-B^\top&B^\top Q^\top B/16\end{pmatrix},
 \qquad
 y=(-3,5,-4,12,5,5,-4,-4,-15,13,4,20,13,13,4,4,36,0,\ldots,0)^\top.
$$
Then $P$ is sign Hadamard, $P+P^\top=2I$ and $\|y\|_2^2=2752$.
For $L=\{0,\ldots,16\}=\operatorname{supp}y$,
$$
       \|(Py)_L\|_\infty=32,\qquad \|Py\|_\infty=80,\qquad
                         ((P-2I)y)_{16}=-104.                         \tag{1}
$$
In particular the last magnitude exceeds three times the first.
Here is a complete integer check of the finite data with Python 3.

~~~sh
python3 -B - <<'PY'
def tr(A):
    return list(map(list, zip(*A)))
def mv(A,v):
    return [sum(a*b for a,b in zip(r,v)) for r in A]
def mul(A,B):
    return tr([mv(A,c) for c in tr(B)])
Q = [[1]]
for _ in range(4):
    Q = [u+u for u in Q]+[[-x for x in u]+u for u in tr(Q)]
B = [[(-1)**((i&j).bit_count()+((247>>i)&1))
      for j in range(16)] for i in range(16)]
F = mul(mul(tr(B),tr(Q)),B)
assert all(abs(x)==16 for r in F for x in r)
P = [u+v for u,v in zip(Q,B)]
P += [[-x for x in u]+[x//16 for x in v] for u,v in zip(tr(B),F)]
assert all(abs(x)==1 for r in P for x in r)
assert all(x==32*(i==j) for i,r in enumerate(mul(P,tr(P)))
           for j,x in enumerate(r))
assert all(P[i][j]+P[j][i]==2*(i==j) for i in range(32) for j in range(32))
y = [-3,5,-4,12,5,5,-4,-4,-15,13,4,20,13,13,4,4,36]+[0]*15
assert sum(x*x for x in y)==2752
z = mv(P,y)
print(max(map(abs,z[:17])),max(map(abs,z)),z[16]-2*y[16])
PY
~~~

The output is `32 80 -104`.

## An input of growing support

Let $d$ tend to infinity through powers of two, $t=d^8$, $n=32dt$.
In $W=W_d\otimes W_t$ with raw binary Walsh factors, take rows
$R=\{(a,0)\}$ and columns $J_0=\{(0,b)\}$, leaving the other label
free in each case. Set $M=1_R1_{J_0}^\top$ and
$$
              C=P\otimes W,\qquad D=I_{32}\otimes M,\qquad A=C-2D .
$$
The switched entries were positive. Since $MW^\top=MM^\top=t1_R1_R^\top$
and $P+P^\top=2I$, one has $DC^\top+CD^\top=2DD^\top$. Thus $A$ is
sign Hadamard at distance $n$ from the fast circuit $C$.

Choose $d$ distinct $t$-labels in a set $E$ on which every nonconstant
Walsh character has absolute average at most $1/16$. Such a choice
exists since independent uniform draws fail the character conditions
with probability at most $2t\exp(-d/512)$ and collide with probability
at most $d^2/(2t)$. Only existence is used.

Put $\lambda=\sqrt{2\ln(4n)}$, $\beta=\lambda/100$ and
$\eta=2752\beta^2/d=o(1)$. Take the mask all positive. The unit input
$v$ has entries $\beta y_i/d$ at $(i,0,b)$ for $b\in E$, and two
further entries of opposite signs and magnitude $\sqrt{(1-\eta)/2}$
at $(17,1,0),(17,1,1)$. All other entries vanish. Its support $S$ has
size $17d+2=O(n^{1/9})$. In the notation of (1) in [the sparse bank
argument](hot.md), $|I(S)|\,|J|=(17d)(32t)=17n$.

On rows $(i,a,0)$ the extra two terms cancel. There the predicted
output $z=Cv$ equals $\beta(Py)_i$ and the actual output equals
$\beta((P-2I)y)_i$. Everywhere else both outputs have magnitude at
most $80\beta/16+\sqrt2<\lambda/8$ eventually. Thus

* The predictor peak is $0.8\lambda$ and the actual magnitude at
  $(16,0,0)$ is $1.04\lambda$.
* If $|z_j|>\lambda/3$ then the block index is outside $L$. In such
  a block the changes avoid $S$, so all the proposed checks pass.
* The changed mass in every row is at most $\eta$. Equal sampling of
  just the two extra columns matches all row product means under
  $v_j^2$ within $2\eta$, since they carry all but $\eta$ of the mass.
  These untouched columns therefore meet the [weighted panel](panel.md)
  accuracy for any fixed inverse log power eventually. This describes
  a valid panel, without predicting which columns the sampler chooses.

For either $a=\lambda$ or $a=\lambda/3$ even the sum over all rows
and both signs satisfies
$$
     \sum_j\sum_{\sigma=\pm1}\exp(\sigma a z_j-a^2/2)=o(n).
$$
Indeed outside the $32d$ special rows the exponent is at most
$-\lambda^2/72$. On the special rows it is at most $3\lambda^2/10$,
and $d n^{3/5}=o(n)$. These are bounds on the exponential tests.
They say nothing about intermediate weights of a walk or about
additional probes a verification algorithm could choose.
