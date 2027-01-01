# What one can avoid learning by choosing the signs

Here is a stronger universal consequence of the [two-axis question](trace.md). At a transcript we may search for a few summaries of each column that still detect every substantial remaining change. We may even choose the easier orientation after the reads. This can be expensive in a precise sense, although the **same hard instances** admit cheap complete signing for a fixed pair of orthogonal flat inputs.

## The test

Consider the family of labelled raw sign Hadamards of dyadic order $d$. A scalar probe costs one. Allow arbitrary computation between probes. After the observations, **all** survivors must admit the same list of real functions $f_j$ and the same choice of axis. We require only that they exist. For fixed $0<\delta<1$, let
$$
 \sum_j\big(f_j(A)-f_j(B)\big)^2\ge\rho\|A-B\|_F^2
       \quad\text{whenever}\quad \operatorname{Ham}(A,B)\ge d^{2-\delta}.
                                                               \tag{1}
$$
Here $0<\rho\le1$ may depend on $d$. We bound the sensitivity of the summaries in one of two ways.

* **Supporting linear forms.** At each survivor $A$, for each $j$ there is a matrix $g$ of Frobenius norm at most $L_j$ supported on at most $w_j$ columns with
  $f_j(A)-f_j(B)\le\langle g,A-B\rangle_F$ for every survivor $B$. On the row axis interchange rows and columns. The form and support can depend on the survivor. This covers a linear measurement, its absolute value, or the maximum over arbitrary lists of such measurements without paying for list length. For example, the peak for a fixed signed unit input has $w=L=1$ on the row axis.
* **Lipschitz functions.** Each summary can instead be any function of a fixed set of at most $w_j$ columns, with Lipschitz constant $L_j$ for the Frobenius metric on these columns. Again the row version interchanges axes. No convexity is needed.

Put $C=\sum_j w_j L_j^2$. In the mixed case below the axis can be chosen separately for every function, even for every supporting form. In the common case either axis is permitted but it must apply to the whole transcript.

**Claim.** For any one entry $p$ of the following table, universal acquisition of (1) with $C/\rho\le d^{p-\delta}$ in $\widetilde O(d)$ deterministic probes is equivalent to near-linear deterministic identification of arbitrary labelled Hadamards across dyadic orders.

|Allowed summaries|Common axis|Mixed axes|
|---|---:|---:|
|Supporting linear forms|$2$|$3/2$|
|Lipschitz functions|$3/2$|$5/4$|

One consequence uses a different subspace for each column, arbitrary overlaps and **no** leverage assumption. Use the coordinates in an orthonormal basis for each subspace. Then $C$ is the total dimension. On the common axis even average dimension $d^{1-\alpha}$ and retained fraction $\rho=d^{-\beta}$ force the implication if $0\le\beta<\alpha\le1$ and the ignored radius in (1) has any fixed polynomial saving. Take $\delta$ small enough for both inequalities. This includes acquiring the [small components sufficient for flat inputs](commute.md). The earlier two-axis bound still gives a **local** conclusion for one particular transcript, including regimes where neither dimension has a fixed polynomial saving. Here only a **universal** algorithm gives the implication, and it may choose the axis. The reverse implication uses no summaries at a singleton.

## The elementary estimate

Consider $m$ independent fair bits specifying a cube of surviving tables. Changing one bit changes signs only within its own set of cells, disjoint from the sets for other bits. Suppose that on the allowed axis each individual line meets each bit's set in at most $b$ cells. Write $X$ for the random table and $Y$ for the table at the complementary bits.

For a supporting form write $X^i$ for one bit reversed. At $X$,
$$
 \sum_i (f_j(X)-f_j(X^i))_+^2
   \le 4 b w_j\sum_i\|g|_{\text{set }i}\|_F^2
   \le 4 b w_j L_j^2 .
$$
The uniform cube variance is at most a quarter of the sum of expected squared one-bit differences, by expanding in Walsh characters. The two directions of each edge have the same distribution after reversal. Hence $\operatorname{Var}f_j(X)\le2 b w_j L_j^2$. Centering at the mean and using the same law at complementary bits gives
$$
          \mathbb E\sum_j(f_j(X)-f_j(Y))^2\le 8 b C .                \tag{2}
$$

For a Lipschitz summary use a median. Let $h_i$ count cells from bit $i$ meeting its $w_j$ relevant lines. Thus $\sum_i h_i\le w_j d$ and $\sum_i h_i^2\le w_j^2 b d$. Take weighted Hamming distance $D$ in the bit cube to the set where the value lies at or below the median, with bit costs $h_i$. Flipping bit $i$ changes the distance by at most $h_i$, so $\operatorname{Var}D\le\sum_i h_i^2/4$. At least half the mass has $D=0$, whence Cauchy gives $(\mathbb E D)^2\le\operatorname{Var}D$. Squared excess above the median is at most $4 L_j^2D$ by taking a nearest point in that set. Repeat with the upper median set for values below. Thus expected squared deviation from the median is at most $4 L_j^2w_j\sqrt{bd}$. Using the same median on both sides gives in place of (2)
$$
             \mathbb E\sum_j(f_j(X)-f_j(Y))^2\le16 C\sqrt{bd}.
$$

## Hide the unknowns in both orientations

Fix large dyadic $n$ and choose a fixed integer $k>8/\delta$, $d=n^{2k+1}$. Write $I(n)$ for the optimal worst-case identification depth at order $n$. Answer each private probe independently so that its table's remaining depth falls by at most one. This is possible by the decision-tree recurrence. A simulation may read two private entries to answer one cell. Keep the two replies separately so the possible private tables still form a Cartesian product. Their images all survive the actual transcript even if the simulation knows more than it returned.

Take $U=d/n^2$ and use the crossed layout
$$
 M[(u,a,i),(v,j,b)]=P_{u,a}[i,b]\,W_U[u,v]\,Q_{v,b}[a,j].
                                                               \tag{3}
$$
Here $a,i,b,j$ each have $n$ positions. The $Un$ matrices of each letter are independent order-$n$ sign Hadamards. Row orthogonality follows for distinct $a$ by the $j$ sum, then for distinct $u$ by the $v$ sum, then for distinct $i$ by the $b$ sum. This is a special case of the [two-family construction](../hs-transcripts/bilinear.md).

If the acquisition costs less than $(d/n)I(n)/4$ reads, **each** letter still has at least $d/(2n)$ variable private tables, whatever axis is chosen. On the column axis fix all $Q$ and choose two distinct surviving values of every variable $P$. This gives the independent bits of (2). Their cell sets are disjoint and each column meets each bit in at most $b_*=n$ positions. On the row axis just interchange the letters. Every single changed private entry is repeated $Un=d/n$ times. Different order-$n$ Hadamards differ on at least $n$ entries by the [minimum-distance calculation](lists.md#one-piece-of-acceptable-mean). Thus every complementary pair differs on at least $d^2/(2n)\ge d^{2-\delta}$ cells.

For supporting forms, (2) and (1) now require
$$
                2\rho d^2/n \le 8n C.
$$
For Lipschitz functions replace the right side by $16n C\sqrt{d/n}$. Each contradicts its common-axis budget for large $n$.

For mixed axes put $r=n^k$, so $d=r^2 n$. Place independent order-$n$ Hadamards $H_{a,b}$ in
$$
        M[(a,y,u),(v,j,b)]=W_r[a,v]\,H_{a,b}[y,j]\, W_r[u,b].
                                                               \tag{4}
$$
Here $a,b,u,v$ have $r$ positions. Sum first in $v$, then $j$, then $b$ for orthogonality. One probe uses one private read. At the same cost cutoff at least $d/(2n)$ private tables are variable. Again the changed sets are disjoint and a private cell repeats $d/n$ times. This time **either** a row or a column meets a single bit's set in at most $rn=\sqrt{dn}$ cells. Thus the lower bound $2\rho d^2/n$ on squared separation must be at most $8\sqrt{dn}\, C$ for supporting forms, or $16 C d^{3/4}n^{1/4}$ for Lipschitz functions. Both contradict the stated budgets since $n^2=o(d^\delta)$. Thus each task incurs at least $(d/n)I(n)/4$ probes. Since $\ln d=O_\delta(\ln n)$, this proves the equivalences.

## The same layouts permit a cheap final answer

Take the all-positive flat input and another unit flat input, using their relative sign pattern below. The task is one shared sharp mask. The two displays below give the crest $\sqrt d\, |(H\operatorname{diag}(s)x)_i|$ for $H=M/\sqrt d$ and a unit flat input $x$. In (3) take any relative pattern $D(v,b)$ constant in $j$. To copy the $b$-th row of $Q_{v,b}$ up to sign, read on $(u,a,i)=(0,b,0)$ across $j$. The unwanted sign $P_{0,b}[0,b]$ is independent of $v$. Multiply the word by a sign $\xi_b(v)$. At a row $(u,a,i)$ only $b=a$ survives, with magnitude after normalization given by
$$
 \left| U^{-1/2} \sum_v W_U[u,v]\xi_a(v) \right|
$$
on the first input and the same expression with $D(v,a)$ inserted on the second. Choose each word by ordinary [shared Walsh signing](../../drafts/deterministic-walsh-sign-selection.tex). This costs $d$ reads and $O(d\log(2d))$ operations. The private factors can still be almost entirely unknown.

In (4) take any relative pattern $D(j,b)$ constant in $v$. Set the mask on $(v,j,b)$ to $W_r[b,v] \xi_b(j)$. Only the slice $a=b$ survives. Its magnitude is
$$
                    |(H_{b,b}\xi_b)_y|/\sqrt n
$$
or the analogous value on the second input. Only $r$ of the $r^2$ private tables are needed. Read them on $u=v=0$ and use the [general scan](../kh-sprint-2026-12-19/h1/scan.md) for the two inputs in each, costing $\widetilde O(rn^2)\le\widetilde O(d)$ including preprocessing. Returning the mask takes $O(d)$ more work. These are complete selectors under public layout promises, with proof of the final threshold since the smaller problems use the same bank size. Both support any bank of flat vectors with the indicated relative patterns by the same argument.

In each display choose the pattern balanced in its first argument at each fixed $b$. A single public column permutation thus gives **the very same prescribed pair** at these orders, even with half the signs different in every prescribed coarse block. For example, in the displayed column orders with the last index fastest, bit $\log_2 r$ counted from the low end is in $v$ in (3) and in $j$ in (4) for $k\ge2$. Interchange it with the low bit for an alternating pattern. With the permutation supplied, it can just be undone. The lower argument did not depend on these signs. It even applies to a preparatory algorithm allowed to tailor its summaries to the pair.

At $r=n=2$ in (4), taking the second input with sign $(-1)^j$ gives a small check. For either input, $\xi_b=(1,1)$ gives raw peak four at order eight. One may negate the entire $H_{0,1}$ without changing these outputs. In contrast, letting the relative sign vary as $(-1)^v$ in both blocks sends the second input to the off-diagonal tables. A method restricted to the original diagonal would then be missing data.

The lower implications charge a universal method of preserving information. They do not show that identification is difficult, that a single HS mask would give identification, or that almost all intermediate choices made by some signing algorithm must carry any such information. For example, taking one common uniform sign word divided by $\sqrt d$ and reporting its inner product on each row captures a $1/d$ fraction of squared differences in expectation for a fixed pair. The hypothesis for supporting forms with $C=d$ and a common axis demands a polynomial improvement over that energy scale in the worst case. It is not an assumption on the accuracy of computing one particular product.
