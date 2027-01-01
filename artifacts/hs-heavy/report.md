# A sharp mask, a short product list and an expensive missing label

Here is a distinction between three costs after observations of an unknown table. A valid signing is the **entire HS output**. We study the price of asking for something extra to see which proposed reductions could cost information.

Let $A$ be a known order-$n$ raw sign Hadamard. The physical table $M$ is obtained by a hidden permutation of its columns, optionally allowing unknown column signs as well. A scalar observation transcript leaves exactly all signed assignments matching the observed entries, using each label once. Work between reads is free. Consider a flat input, absorbing the common normalization into the raw peak threshold $T$. Let a fixed word $z\in\{\pm1\}^n$ satisfy $\|Mz\|_\infty\le T$ on every surviving table.

* The number of different products $Mz$ on this transcript is at most $\exp(O(T\log(2n)))$. This sharpens the [product count](flat-list.md#exact-products-for-a-flat-input). At the HS threshold $T=\sqrt{2n\ln(4n)}$ the log count can have this order.
* In the same example, certifying the correct product at **each fixed completion** needs only $O(T\log n)=o(n)$ additional entries for the exhibited word. Nevertheless, identifying the correct product with no reference for the hidden permutation takes $\Theta(n)$ **additional** reads in the worst case. This holds even if the solver can change the word, provided it returns one valid word **and its exact product**. All rows are labelled. Just unsigned permutations suffice.

The initial transcript is part of the statement. Including that cost, the example takes linearly many probes for either task with the indicated explicit template.

## Record paths by total slack

Fix any reference completion, relabelling and signing $A$ to equal it. For a surviving permutation write $i\to j$ with sign $\eta$ if physical position $i$ takes $\eta$ times reference column $j$. In the unsigned case $\eta=1$. A loop of sign one is always allowed.

Use the [assignment potentials](../kh-sprint-2026-12-19/h1/permutations.md#2-the-common-mask-gives-potentials-on-allowed-edges) for maximizing the signed sum in each row $t$. For clarity the matching costs at that row are $\eta z_i A_{tj}$. Keep a best signed matching and choose potentials $u_i(t),v_j(t)$ such that
$$
          u_i(t)+v_j(t)\ge \eta z_i A_{tj}
$$
with equality on the best matching. Multiple signs between the same endpoints only require the larger of the two lower bounds. The potentials exist by the maximum-walk proof in the link. Let $e_{ij\eta}$ be the mean of the nonnegative slack over $t$. On any surviving matching the total of these means is at most $2T$, by subtracting its row score from the optimum. This applies also to the reference matching.

Take as coordinates of $U_i,V_j$ the inner products of $u_i,v_j$ with each reference column divided by $n$. All are fixed from the transcript and the chosen reference. Orthonormality after normalization and the pointwise slack sign imply
$$
              \|U_i+V_j-\eta z_i {\bf e}_j\|_\infty\le e_{ij\eta}.
$$
Subtract the corresponding formula on the reference loop at $j$. For any arc give it length $l_{ij\eta}=e_{ij\eta}+e_{jj,+}$, so
$$
         \|U_i-U_j-(\eta z_i-z_j){\bf e}_j\|_\infty\le l_{ij\eta}.
$$

Route a surviving matching as directed cycles, of total length at most $4T$. On any path of length strictly less than one, the total change in the vector of coefficients in the reference basis is determined by the **two endpoints**. Round their potential difference coordinatewise to the nearest even integer. The rounded vector is exactly the telescoped sum of the indicated changes since every change is even. In particular a cycle of length below one makes zero change.

There are at most $4T$ other cycles. On those, cut out every arc of length at least $1/2$ and record it with both indices and sign. There are at most $8T$ such arcs. In each remaining run, choosing a start also on cycles with no removed arc, accumulate arcs until the length reaches $1/2$. Record those endpoints and restart. Every such path has length below one. Include the two endpoints of the final leftover path in each run if needed. There are $O(T)$ paths in total, since each completed path costs at least $1/2$ and the number of runs is bounded by the number of cuts plus cycles considered.

Adding the decoded vectors and the recorded single-arc changes to $z$ gives all the coefficients of the physical product in the fixed reference. Thus $O(T\log(2n))$ bits suffice. This argument uses no affine structure. It describes the answers given the matching. It does not provide a cheap way to **locate** the endpoints from scalar entries.

## A label can be missing anywhere

Take $n=2^{2a+2}$, $a\ge1$. Index columns by $(x,t,b)$ where $x=(u,v)$ is a pair of $a$-bit strings and $t,b$ are bits. Set $p(x)=u\cdot v$ in bits. The two groups of rows, indexed by $(y,d)$ with $y$ of length $2a$ and $d$ one bit, have exponents
$$
                       y\cdot x+dt,\qquad
                       b+y\cdot x+d(t+p(x)).
$$
This is a sign Hadamard by the two Walsh bases in $(x,t)$ and the last-bit cancellation between groups. The three rows with signs $1,(-1)^t,(-1)^b$ all occur. The label word $f=(-1)^{t+b}$ has raw peak exactly $2\sqrt n$. On the first group the sum over $b$ vanishes. On the second group $d=1$ is necessary, and then every magnitude is $4\cdot 2^a$ by summing the bilinear sign over $v$ first. This is $2\sqrt n$.

Write $m=n/4$. Let $1\le r\le\min(m-1,\lfloor (T-2\sqrt n)/2\rfloor)$ and take only unsigned column permutations. Designate disjoint sets $L,H$ of **physical** sites of sizes $m-r,m$. In both sets read the rows for $t$ and $b$, observing respectively the pairs of **bits** $10$ on $L$ and $01$ on $H$. Take no readings in the remaining set $J$ of size $2m+r$. Only this particular transcript is under consideration.

Sign $L,H$ negatively and $J$ positively. Relative to $f$ on labels there are exactly $r$ changes, the $10$ labels placed in $J$. Hence every surviving table passes with raw peak at most $2\sqrt n+2r\le T$. Call the set of changed labels $E$. Every $r$-subset of the $m$ labels of type $10$ can be $E$. Each gives a different exact product by invertibility. At $r=\lfloor(T-2\sqrt n)/2\rfloor$ and the HS threshold, $\log\binom mr=\Theta(T\log n)$ as $n$ grows, proving sharpness of the transcript count in order.

For each actual completion, a certificate with knowledge of that completion merely fixes the labels at its $r$ exceptional positions in $J$. This takes $r(2a+2)$ queries for the basis rows of $x$ and the two bits. All other $10$ labels must then be in $L$, so the product is determined. Without that knowledge one can scan $J$ for the two bits, then read the $r$ labels at cost $O(n+r\log n)$. At the stated thresholds this is $O(n)$. The exact product can also be formed in $O(n\log n)$ charged arithmetic by the two public Walsh transforms.

## Even changing the output word costs extra

The following argument applies also to $r=1$, when the exact list has size $m$ and the certificate costs just $2a+2$ reads. Run a deterministic algorithm after the specified observations. On the first new query in a column, assign an entire unused label, consistently thereafter. In $J$ use only $00$ or $11$ labels. Use distinct $10$ labels in $L$ and distinct $01$ labels in $H$.

Suppose it terminates after $q$ additional entry probes with
$$
                    q < (n/2-T)/2 .
$$
There is room for all assignments, since $q<m$, and the transcript always has a completion. There is an untouched position in $J$ to take each of the $r$ remaining exceptional labels, with room to spare. Here untouched means receiving no **additional** query.

An exact word and product must put the same sign at every untouched site of $J$. Within a completion one may exchange any two of their labels. Invertibility distinguishes different coefficient vectors. Similarly any untouched site of $L$ must carry this same sign, since one can exchange its label with an untouched $10$ site of $J$ in a completion. Consequently at least $3m-q$ sites carry one sign. The constant row has magnitude at least $2(3m-q)-n=n/2-2q>T$. This contradicts feasibility. The argument even works if one extra query reveals the entire label at that site.

This uses a reachable transcript with free processing. It gives a linear lower bound for the remaining reads. It leaves open the cost of acquiring a useful initial transcript on arbitrary tables. No reporting requirement is part of [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md).

## A small instance

At $n=64$ the unmodified label word has peak 16 and $T$ is about 26.64. Taking $r=5$ gives 4,368 possible products on one transcript with the same mask passing throughout. One can test the count using the change on the five labels, without enumerating permutations.

~~~sh
python3 -B - <<'PY'
from itertools import combinations
from math import log, sqrt
n=64
T=sqrt(2*n*log(4*n))
def dot(x,y): return (x&y).bit_count()%2
labels=[(x,t,b) for b in range(2) for t in range(2) for x in range(16)]
rows=[]
for g in range(2):
    for d in range(2):
        for y in range(16):
            rows.append([(-1)**(dot(x,y)+d*t+g*(b+d*dot(x&3,x>>2)))
                         for x,t,b in labels])
assert len(rows)==n and all(sum(x*y for x,y in zip(r,s))==0
                            for r,s in combinations(rows,2))
f=[(-1)**(t+b) for x,t,b in labels]
a=[sum(x*y for x,y in zip(r,f)) for r in rows]
assert max(map(abs,a))==16
goods=[i for i,(_,t,b) in enumerate(labels) if (t,b)==(1,0)]
for k in (1,5):
    outputs={tuple(p+2*sum(r[i] for i in E) for r,p in zip(rows,a))
             for E in combinations(goods,k)}
    peak=max(max(map(abs,v)) for v in outputs)
    assert len(outputs)=={1:16,5:4368}[k] and peak<=16+2*k<=T
    print(k,len(outputs),peak)
PY
~~~
