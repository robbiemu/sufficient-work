# Which placements force products? A parity test on the input

Consider the [three-stage family](swap.md) at the same dyadic orders, with public indexing, all setup counted and the $A_{a,b}$ independent **unknown** raw order-$n$ Hadamards. Thus
$$
  M[(a,y,u),(v,j,b)]=W_r[a,v]\, A_{a,b}[y,j]\, W_B[u,b],
  \quad k=\log_2 r,\quad d=Brn,
$$
where $n\log_2^4(2n)\le r\le n^{O(1)}$ and $B$ is the first power of two at least $rn\log_2^6(2rn)$. Absorb the first flat input's signs in the mask. The second input relative to the first is $D(v,j,b)=(-1)^{f_{bj}(v)}$. Its balance is optional. Set $L=\lceil\log_2(2d)\rceil$. In particular $L=\Theta(\log n)$. We need **one final mask**, including both inputs at the sharp bound.

This note gives two tests. The first lower-bounds the cost of **any** selector from the binary degrees of the input alone. The second constructs a mask using sparse Walsh spectra, even when neither input would give such spectra with the obvious first choice. The tests can both apply to the same pair with small corrections.

## A rank-one example

Let $D(v,j,b)=c_j(-1)^{f(v)}$, with $c$ any balanced sign word and $f$ any balanced Boolean function on the $r$ addresses. Every row and column of every relative pattern is balanced, the rank is **one**, and even the full column Gram is always $rcc^\top$.

* For an affine $f$, $O(Bn^2)$ matrix entries and $\widetilde O(d)$ charged work suffice.
* If the bitwise XOR of the $r/2$ negative positions of $(-1)^f$ is nonzero, every deterministic algorithm needs $\Omega(d\log^2 d/\log\log d)$ scalar entries in the worst case. A near-linear probe algorithm across these orders would give near-linear probes for arbitrary exact Hadamard row sums.
* The second case holds for a fraction $1-(1+o(1))/r$ of all balanced $f$. There is **no** average over the hidden tables in the guarantee. The same conclusion holds if every column uses its own sign on this $f$.
* Starting with the low bit of $v$, interchange $0$ and $1$ as addresses of $f$. This changes only $2/r$ of the second input and preserves both margins and the Gram. Its XOR is now one. Here near-linear probes for products also **suffice**. For a second example make the same interchange in just $s$ columns $j$ per block, split evenly between the two signs of $c$. This preserves all margins. For any fixed $0<\alpha<1$, take $s$ the next dyadic at least $n^\alpha$. Only $2s$ input sites per block change, and the same equivalence and unconditional lower bound hold.

The XOR of the negative addresses is the list of parities $\sum_v f(v)v_i$. For a balanced word a nonzero one implies algebraic degree exactly $k-1$, since summation in the binary field extracts the coefficient of the full monomial. The fraction with **zero** XOR at $k\ge3$ is
$$
   \frac1r\left(1+(r-1)\binom{r/2}{r/4}/\binom r{r/2}\right).
$$
Indeed average all binary characters of the XOR. For a nonzero character sum its products over subsets of size $r/2$ by taking that coefficient in $(1-x^2)^{r/2}$. The ratio is exponentially small, by the central binomial bounds. Interchanging $0,1$ in the low bit moves exactly one negative from $1$ to $0$, from initial XOR zero.

## A lower test, with almost any subset of the columns left free

Fix an integer $l\ge1$, constants $0<\alpha\le1$, $\delta>0$. Suppose in at least $\delta B$ blocks, at least $n^\alpha$ indices $j$ have
$$
                   \deg_{\mathbb F_2}(f_{bj})\ge k-l+1.              \tag{1}
$$
A constant factor reduction in the count $n^\alpha$ is harmless. Use multilinear polynomials on the binary cube. Every pattern may be prescribed, also on the other sites.

**Claim.** The unconditional lower bound and row-sum implication of the rank-one example hold. For the implication assume a pair meeting (1) is given at each sufficiently large dyadic $n$, with $r$ chosen in the displayed range. Only the forward mask algorithm is required to be efficient. The reduction uses scalar probes with computation free.

### One small set of output frequencies controls the parities

Choose $l$ independent linear forms on the $k$ bits, uniformly among ordered independent lists. Write $S$ for their span in the Walsh frequency space, $g=2^l$. A column is useful if the parity of the number of its negatives in $t+S^\perp$ can take **both** values as $t$ varies.

Any column of degree $h$ as in (1) is useful with probability at least $1/4$. Write $q=k-h<l$. For $q$ forms $w_1,\ldots,w_q$ use the multilinear functional over $\mathbb F_2$
$$
       \omega(w_1,\ldots,w_q)
          =\sum_v f(v)\prod_i(w_i\cdot v).
$$
It is nonzero by taking the missing variables of a degree-$h$ monomial. It is alternating, since a repeated factor reduces the total degree below $k$. For $q=0$ the value is one. For $q>0$ a nonzero alternating form of order $a$ has radical of codimension at least $a$, since a tuple giving value one is independent modulo the radical. Thus contracting successively on independent uniform random draws **with replacement** gives a nonzero scalar with probability at least $\prod_{a=1}^q(1-2^{-a})\ge1/4$. For the bound use the first factor $1/2$ and $\prod_{a\ge2}(1-2^{-a})\ge1-\sum_{a\ge2}2^{-a}$. Success implies independence, so conditioning the first $q$ draws to be linearly independent only helps. Extend the list to $l$. If all fiber parities were constant, their sum on the $2^{l-q}$ fibers with first $q$ bits one would vanish. This contradicts $\omega=1$.

Consequently there is one common $S$ with at least $n^\alpha/8$ useful columns per block in at least $\delta B/8$ blocks. To see this, keep just $\lceil n^\alpha\rceil$ tested positions per qualifying block and average their counts. Call the retained blocks good, numbering them $B_0$. All public choices, including $S$, can be made by enumeration.

Fix a coset $K=a_*+S$ in the output axis. Repeat one unknown table $G_{K,b}$ across the $a\in K$ slots of each good block, but with **separate signs per physical column**,
$$
               A_{a,b}[y,j]= W_r[a,t_{K,b,j}]G_{K,b}[y,j].
$$
This is a legitimate choice, including when the $t$'s all differ. In the raw outputs take the half-difference of the two inputs, fix $u=0$ and average over $a\in K$. For any returned mask $z$ the coefficient on column $j$ of this $G_{K,b}$ is
$$
     x_j=\sum_{v\in t_{K,b,j}+S^\perp}
                f_{bj}(v) W_r[a_*,v+t_{K,b,j}]\,z(v,j,b).           \tag{2}
$$
Here the bit $f$ in the sum is an integer indicator. Translation is binary addition. At each useful position the parity of $x_j$ is **freely prescribed before the mask is chosen**. This is why even identical relative words across all $j$ work. The bound on the averaged raw output is $T=\sqrt{2d\ln(8d)}$.

### Share the parity controls across the whole width

Use dyadic $p\le n^\alpha/8$, $U=n/p$. In each good block permute physical columns to $(v',j')$ of lengths $U,p$, with one designated useful position at every $j'$. Take
$$
      G[(w,y'),(v',j')]= W_U[w,v']\, H_w[y',j'] .
$$
The $H_w$ can be independent order-$p$ Hadamards. Sum in $v'$ first to check orthogonality for distinct $w$, then use $H_w$ at equal $w$. The coefficient
$$
                x_{w,j'}=\sum_{v'}W_U[w,v']x_{(v',j')}
$$
can have either prescribed parity at $j'$, the same parity for every $w$. Choose all translations except the designated one first, then set that one to give the desired parity. The values may differ across $w$ and depend on the entire returned mask.

**Exact products.** Take $p=2P$ for any large dyadic $P$ in range. Set half the $p$ parities odd and half even. Use
$$
      H_w=\begin{pmatrix} \Pi F & W_P\\ \Pi F & -W_P\end{pmatrix}
$$
up to an arbitrary public permutation of these $p$ columns. Give each $(K,b,w)$ an independent unknown order-$P$ sign Hadamard $F$ and public row permutation $\Pi$. Other blocks are public. The separate column permutations let different private factors request different odd sets.

Each selector read costs at most one private read. For each $F$ start a pass with target $v_0=\mathbf1$. In call $i$ place each private column at a slot of the same parity as the corresponding entry of $v_i$. For the effective coefficients $z_i$ restored to private order, put $v_{i+1}=(v_i-z_i)/2$. After $s_0=\lceil\log_2(2P+1)\rceil$ calls the digit products with weights $2^i$ determine the original product modulo $2^{s_0}$, hence in $[-P,P]$ uniquely. Large intermediate targets do not affect parity placement.

At a leaf the surviving private choices factor, public terms are fixed, and at each $K,w,y'$ in the first $P$ rows, private ranges across $b$ add to width at most $2T$. Each nonconstant contribution costs at least two by parity. Hold $\Pi$ fixed for a pass. At most $s_0 T$ private original outputs can still vary at each position afterwards. [Realign](../hs-safe/align.md#repeat-on-the-unresolved-rows) the remaining variable rows separately into a prefix of length $u'$, starting at $P$. Discard factors with more than $u'/2$ still variable after a pass, losing at most $2s_0 T$ per $(K,w)$, then halve $u'$. Use $J=1+\log_2 P$ passes, restarting the targets in each. Discarded factors can stay in the simulations.

In each private task answer every probe to lower optimal remaining depth by at most one. Thus for mask depth $Q$ and optimal deterministic row-sum depth $P_{\rm sums}$,
$$
   \frac r g\, U\, (B_0-2Js_0T)P_{\rm sums}(P) \le Js_0 Q .
$$
Here $Js_0 T=o(B)$ by the logarithmic overhead in $B$, and $B_0=\Omega(B)$. Choose $n$ the least large dyadic with $n^\alpha\ge16P$. Then $\log d=O(\log P)$ and near-linear probe feasibility transfers. This argument still works at $g=\operatorname{polylog}(n)$, allowing $l$ to grow accordingly.

**Unconditional depth.** Keep $l$ fixed. Choose $R=4^h$ as large as possible with $p=R^2\le n^\alpha/8$, so $h=\Theta(\log n)$. Take
$$
       H_w[(e,y''),(a',j'')]= W_R[e,a'] F_{w,a'}[y'',j''] .
$$
Again these are genuine sign Hadamards with independent $F_{w,a'}$ indexed also by $K,b$. Use (2) and the parity controls at $j'=(a',j'')$ to set the prescribed half parity of the [fixed-input probability bound](../hs-safe/repeat.md#a-probability-bound-for-prescribed-parities) on every $F$. At $e=0$, fixed $(K,w,y'')$, the ranges now add over $B_0R$ factors. At most $T$ can vary there. At most $RT$ can have any variable output for that $(K,w)$, so more than half the factors have entire digit products fixed by **one** call.

Draw the $N_*=(r/g)B_0UR$ private factors independently from that bound. Here $N_*R=\Theta(d)$. Fix $m'=\lfloor N_*/2\rfloor$ factors and a physical mask. It determines their integer input vectors **without knowing the tables**. Simulate the selector, drawing the other factors as auxiliary randomness and reporting any consistent products on those fixed vectors. Whenever it returns this mask and all the specified products are fixed, the report is correct. If the selector used fewer than $c m' R h^2/\log_2 h$ probes this event would have probability at most $2^{-c'm'Rh}$ for absolute $c,c'>0$. Union over at most $2^{N_*+d}$ choices gives less than one eventually, a contradiction. This proves the unconditional lower bound. Counting all possible integer inputs independently would lose the point of using a single mask.

### What degree tells us about sparsity

For $h=\deg f\ge2$ and **every** sign word $s$ on the $r$ addresses, at least one of $s,(-1)^fs$ has Walsh support of size at least $2^h$. Restrict to the $h$ variables of a leading monomial, setting the others to zero. On this face the product has an odd number of minuses, so one word also does. Every character on the face has an even number of minuses. Every unnormalized Walsh coefficient of the odd word there is therefore $2\bmod4$. Restriction cannot increase the number of frequencies, proving the assertion. At $h=1$ the constant word and a character are a counterexample. The degree test above gives a probe lower bound even for algorithms that never look for sparse spectra.

## A positive test, including real banks and corrections

Use the same table. Take $m\ge1$ arbitrary real inputs $x_i$ of unit norm or zero, $L=\lceil\log_2(2md)\rceil$, $\eta=L^{-2}$, $H=L^{-5}$. Use a common sign pattern $\psi_{bj}(v)$ at each $(b,j)$. Constant signs are always an available trial. With raw Walsh transforms decompose
$$
   \sum_v W_r[a,v]\psi_{bj}(v)x_i(v,j,b)
                =F_{ibj}(a)+E_{ibj}(a).
$$
All tests below concern only the **known bank**, the chosen phases and this split. Charge the search for any choice used. Exact spectra with $E=0$, keeping the largest coefficients or using a given reference bank are options. Write
$$
    U_{ib}(a)=\sum_j |F_{ibj}(a)|,\qquad V_{ib}(a)=\sum_j|E_{ibj}(a)|.
$$
Assume
$$
 \begin{split}
   (1+\eta) U_{ib}(a)^2+(1+\eta^{-1})V_{ib}(a)^2&\le H\quad\text{everywhere},\\
   \sum_{b,j,a} F_{ibj}(a)^2/r &\le 1,\qquad
   \sum_{b,a} V_{ib}(a)^2/r \le \eta^2\quad\text{for each }i.           \tag{3}
 \end{split}
$$

Write $S$ for the number of nonzero $F$ entries. With $E=0$, **sharp deterministic signing** costs $\widetilde O(md+nS)$ work including $O(nS)$ matrix probes, plus any search. In particular $S=\widetilde O(md/n)$ suffices. For general $E$ add $\widetilde O(mBr\,R(n))$ for an arbitrary row-sum routine of cost $R(n)$, or use a direct scan on just the nonzero residual positions. Probe bounds compose with probe bounds, charged bounds with charged bounds. The former can search for arbitrary exact phases by enumeration when $E=0$. There is no claim that searching for them is generally cheap in charged time.

### Choose the shift before reading the private factors

In block $b$ use signs
$$
             \psi_{bj}(v)\,W_r[p,v]\,z_j\,\xi_b
$$
with $p,z$ still to be chosen in this block and one final sign $\xi_b$. For test $t=(i,a,y)$ put
$$
 X_{tb}=(1+\eta)
       \left(\sum_j A_{a,b}[y,j] F_{ibj}(a+p)z_j\right)^2
           +(1+\eta^{-1}) V_{ib}(a+p)^2.
$$
The actual squared coefficient of the block sign before outer Walsh is at most $X_{tb}$, by the scalar square inequality. It lies in $[0,H]$, as does $X_{tb}$. Averaging $X_{tb}$ over fair $z$ removes every private sign and gives the known array
$$
       Z_{ib}(a+p)=(1+\eta)\sum_j F_{ibj}(a+p)^2
                              +(1+\eta^{-1})V_{ib}(a+p)^2.
$$
Averaging also over uniform $p$ gives $\mu_{ib}$ independent of both output indices. By (3), $\sum_b\mu_{ib}\le1+2\eta+\eta^2$.

Start all $mrn$ weights $w_t$ at one and keep the total nonincreasing under
$$
               w_t\gets w_t\frac{1+\eta X_{tb}/H}{1+\eta\mu_{ib}/H}.
$$
To do this, divide by the denominators and choose a shift minimizing the sum of these new weights times $Z_{ib}(a+p)$. Sum first over $y$ and use Walsh convolution for the XOR shifts of $a$. This takes $O(mr(n+\log r))$ work with no private reads. Only now read the length-$n$ columns of $A_{a,b}$ needed by the shifted nonzeros of $F$. Choose the signs $z_j$ one at a time by conditional expectation with these weights. Each square has conditional mean equal to the partial sum squared plus the sum of unassigned coefficient squares. Maintain the partial sums, accumulating the weighted linear term in each sign over its nonzeros, for $O(nS+md)$ total cost. The $V$ term is fixed.

Taking logarithms and using $w_t\le mrn$ and $0\le X_{tb}/H\le1$ gives
$$
    (1-\eta/2)\sum_b X_{tb}
              \le 1+2\eta+\eta^2 + H\ln(mrn)/\eta
              = 1+O(L^{-2}).
$$
Form the actual coefficients of $\xi_b$ for all tests. For nonzero residuals one may round each $E$ entry to within $(2md)^{-4}$ by comparisons on $[-1,1]$, use column signing and bit splitting on the integer numerators, and rescale. This requires $O(L)$ row-sum calls per $(i,a,b)$. Each final raw coordinate changes by at most $Bn(2md)^{-4}$ for **any** mask of the stated form. The error in the norm of each length-$B$ coefficient vector is bounded by the same number. If scanning, direct exact sums work.

Use the [shared Walsh algorithm](../../drafts/deterministic-walsh-sign-selection.tex) on the $mrn$ actual or approximate vectors of length $B$, handling zero vectors directly. The resulting raw peak on the original normalized inputs is at most
$$
    \sqrt{2\ln(2md)}\,(1+O(L^{-2}))+Bn(2md)^{-4}
                    <\sqrt{2\ln(4md)}
$$
for sufficiently large orders. The procedure includes the output signs and uses ordinary exact-real arithmetic.

### Families passing the test

For $E=0$ the energy condition follows from Parseval. For instance the first condition holds when every block of each input has squared norm at most $1/(2rn L^5)$, by Cauchy. For the two flat inputs it holds eventually since $L=\Theta(\log n)$ and $(rn)^2/d=rn/B=O(L^{-6})$.

* If the relative sign is affine in the bits of $v$ at each $(b,j)$, including arbitrary sign changes by $j,b$, take $\psi=1$. Both words have a single frequency, giving $S=2Bn$ and the first read bound in the rank-one example.
* If every relative bit is quadratic or lower, take its polar form $f(v+w)+f(v)+f(w)+f(0)$ and split into hyperbolic pairs. Concretely take two vectors pairing to one, pass to their joint orthogonal complement and repeat until the remaining form vanishes. In the resulting coordinates the quadratic is a sum of disjoint products of two bits plus an affine term, because subtracting those products kills the polar form. Give half the products to each of two phases, with counts differing by at most one. Put the affine term in one. Their product is the relative word, so using the first as $\psi$ gives the second on the other input. Each uses at most $2\sqrt r$ frequencies, since the number of product bits on either side is at most $k/2+1$ and the affine term merely shifts and signs the spectrum. Invertible linear changes permute frequencies. The split, including verifying the input and computing its polar form, takes $\widetilde O(d)$ work. Hence $\widetilde O(d+dn/\sqrt r)$ charged work suffices, near-linear for $r\ge n^2$. For even $k$ the starting relative spectrum itself may have **all** $r$ frequencies, by using a product of disjoint two-bit quadratic signs on all the bits.
* Start from any of the preceding flat pairs and change the second sign at $h_b$ sites in $u_b$ columns of block $b$. Use the original spectra as $F$ and the signed corrections as $E$, with the same phases. Then
$$
     \sum_a V_{2b}(a)^2/r\le4u_b h_b/d
$$
  by Cauchy and Parseval. Thus $u_b h_b=O(rn/L^4)$ in every block suffices. In (3) one may allow any fixed constant times $\eta^2$ as the last bound since it only changes the constant in $1+O(L^{-2})$. Here $V^2=O(r/(B L^4))$ pointwise and $(1+\eta^{-1})r/(B L^4)=o(L^{-5})$, leaving room for the first bound in (3). In the opening examples even $u_b=n,h_b=2n$ meets this condition. For the particular interchanged character or any explicit edit of it, take that character with its prescribed column signs as the known reference. For quadratics the base term $\widetilde O(d+dn/\sqrt r)$ still applies. For arbitrary quadratics supplied as the reference the same calculation permits completely replacing $\lfloor\sqrt n/L^2\rfloor$ entire $v$-words per block, still conditional on cheap products.

### Worked check and limits

For $r=8$ the word negative on the odd positions has XOR zero. Interchanging $0,1$ changes the negative set to $\{0,3,5,7\}$ with XOR one. Use $S$ spanned by the first two bit tests. The fiber counts modulo two are $(1,1,0,0)$ in low-bit order, so two different column translations within the same group of four outputs can insist on opposite parities. The degree-one word has one frequency. Its edited version has degree two, so even choosing a fresh simultaneous phase needs at least four frequencies on one side.

The [exact replay](degree.py) tests the degree, parity and shift calculations. It is not an asymptotic lower-bound proof. The public layout is essential. With arbitrary permutations of all columns the worst-case costs of equally sized disagreement sets coincide. Even here the degree criterion alone is one-sided. It gives no upper algorithm for an arbitrary balanced rank-one pattern, and having low degree need not make a spectrum sparse.
