# One indicator, disjoint groups of four outputs, one comparison

Here is a sufficient problem for unrestricted [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md). There is **one input**, a nonnegative indicator. All arithmetic on the bank is moved to a public pattern of signs in a larger supplied Hadamard and some small integer weights. Each new matrix entry costs one old probe. We need a loose bound on pair differences, and only **one** inequality that uses products of two such differences at a time. It is permissible to return a short list without identifying its good member.

## The problem at order $D$

Use dyadic orders $D\ge4$, raw sign Hadamard $M$, support $S$, and a partition of the output positions into ordered groups of four. For group $l$ let $a_l$ be half the first row minus half the second, restricted to $S$. Let $b_l$ be the analogous difference for the other two. Promise that the ternary vectors $a_l,b_l$ have **disjoint supports or are identical**. Supply the two support counts and the case for each group. If both vectors are zero either case works. Thus $h_l=a_l^\top b_l$ is known, even though the entries and locations need not be. Give nonnegative integer weights $c_l\le D^{20}$. All-zero weights are allowed.

Seek signs $s$ on $S$ with
$$
\begin{split}
  |a_l^\top s|&\le B\|a_l\|,\qquad |b_l^\top s|\le B\|b_l\|
                                    &&(\text{all groups}),\\
  \sum_l c_l\big[(a_l^\top s)(b_l^\top s)-h_l\big]
           &\le \epsilon_D\sum_l c_l\|a_l\|\|b_l\|,\qquad
                  \epsilon_D=\ln^{-10}(2D).                            \tag{1}
\end{split}
$$
These linear forms are pair differences of the outputs on $1_S\odot s$, divided by two. The second line compares one sum with its expectation for fair signs. $B$ is a known polylogarithmic bound.

**Reduction.** If a deterministic $\widetilde O(D)$ scalar-probe algorithm gives a list of polylogarithmically many candidates with one success on the supplied matrix, then all real banks admit sharp HS in $\widetilde O(md)$ probes. If the same task is cheap in charged time and exact bounded-integer products by supplied tables cost $\widetilde O(d)$ in charged time, the conclusion holds in charged time too. The auxiliary counts are computed by the reduction, with their cost included. They are not side information assumed about the original matrix.

This is an existence-compatible request. If $T=\sum_l c_l\|a_l\|\|b_l\|>0$, the centered score has expectation zero and absolute value at most $(D+1)T$ by Cauchy–Schwarz. Fair signs violate some linear bound with probability at most $2D e^{-B^2/2}$. For $B\ge 5\sqrt{\ln(2D)}$ this is below $\epsilon_D/(2D+4)$ for large $D$. If all the other signs missed the second bound, the expectation would be positive. The case $T=0$ is immediate. This argument does not find the mask.

## The lift

Use the [partial integer request](partial-energy.md#the-request) at raw order $d$ with $\rho=1$. There are $n\le d$ integer inputs $x_i$ on a common support set $J$, entries of magnitude at most $d^4$, and an arbitrary subset $P$ of their $nd$ outputs. Here we produce full signs on $J$. Write $L=1+\lfloor4\log_2 d\rfloor$, $T_{ik}$ for positions of bit $k$ of $|x_i|$, $0\le k<L$, and $\sigma_{ij}$ for the sign of $x_{ij}$, taking $+1$ at zero. For a fixed $i,p$ use the linear forms
$$
              Y(U)=\sum_{j\in U}\sigma_{ij} A_{pj}s_j .
$$
The desired signed output is $\sum_k 2^k Y(T_{ik})$.

For each ordered pair $k,k'$ put $C=T_{ik}\cap T_{ik'}$, $U=T_{ik}\setminus C$, $V=T_{ik'}\setminus C$. The corresponding product in its square is
$$
    Y(U)Y(V)+Y(U)Y(C)+Y(C)Y(V)+Y(C)^2.                               \tag{2}
$$
Each term has disjoint sets or identical ones. Give every term weight $2^{k+k'}$ if $(i,p)\in P$, zero otherwise. Keep the linear tests even at zero weight. In particular $k=k'$ tests each individual bit plane.

Let $R$ be the least power of two at least $16 nL^2$, $D=Rd$, and $W_R$ the raw Walsh table. Use
$$
 M[(a,p),(r,j)]=A[p,j]\,\delta_{aj}\,W_R[a,r],\qquad
           S=\{(0,j): j\in J\}.
$$
The signs $\delta_{aj}$ are public. For each $i,k,k'$ allocate four consecutive groups of four different outer row indices, one group per term of (2), using the same allocation for every $p$. On the first pair for $Y(U')$ use $(\sigma_{ij},-\sigma_{ij})$ on $U'$ and $(1,1)$ elsewhere. Treat the other pair likewise. Fill unused groups with ones and give them zero weights. This produces exactly the forms in (2) on $S$. It gives the counts by summing public set sizes, repeated for each $p$. For different $a$ the row inner product vanishes by the sum over $r$. For equal $a$ that sum contributes $R$ and the remaining inner product is that of the original rows. Thus $M$ is a raw sign Hadamard for every supplied $A$. Its full table is never materialized.

## The bounds

Write $z_{ip}$ for the original signed outputs. The diagonal total $\sum c_lh_l$ is exactly $\sum_{(i,p)\in P}\|x_i\|^2$ by taking fair-sign expectations in (2). We have
$$
         \sum_k 2^k\sqrt{|T_{ik}|}
       \le\sqrt L\left(\sum_k4^k|T_{ik}|\right)^{1/2}
       \le\sqrt L\|x_i\|.
$$
For each ordered pair the sum of the four products of norms is at most $2\sqrt{|T_{ik}||T_{ik'}|}$ by splitting the two sets and applying Cauchy–Schwarz on each. Thus any passing option gives
$$
 |z_{ip}|\le B\sqrt L\|x_i\|,\qquad
 \sum_{(i,p)\in P}(z_{ip}^2-\|x_i\|^2)
       \le 2L\epsilon_D\sum_{(i,p)\in P}\|x_i\|^2 .
$$
This is the partial request with full signs on $J$ and zeros off it at large enough widths, since $2L\epsilon_D=O(\ln^{-9}(2d))$ is below the required constant times $\ln^{-3}(2d)$. All weights lie below $D^{20}$. Form the public arrays and all counts in $O(nd L^2)$ work using a scan of the bit sets for each pair. Each new scalar address can be simulated with one probe and logarithmic overhead. List lengths and $B\sqrt L$ are polylogarithmic in the original width. Use [product extraction and the relative walk](partial-energy.md) to finish. For bounded widths use a scan.

## Only pairs if the comparison has no slack

There is a second sufficient primitive. Use just disjoint **pairs** of output positions, with one half-difference $a_l$ per pair, supplying only its support count. Use the same loose bound and replace the second line of (1) by
$$
                   \sum_l c_l (a_l^\top s)^2\le
                           \sum_l c_l\|a_l\|^2 .                       \tag{3}
$$
All coefficients may be required to be zero or **powers of two** up to $D^{20}$. Even here existence follows. An excess strictly above zero is at least one by integrality. Its negative magnitude is at most $D^{22}$. If $B\ge 10\sqrt{\ln(2D)}$, the union of linear failures costs less than $1/(2+D^{22})$ for large $D$, contradicting zero mean if all other signs fail (3).

Double the desired excess in the original integer request. For identical sets in (2) use twice their squared excess. For disjoint sets use
$$
                    2Y(U)Y(V)=Y(U\cup V)^2-Y(U)^2-Y(V)^2 .
$$
This identity also holds with squared terms centered by their support counts, as the added constants cancel. A negative term with weight $-2^{k+k'}$ on the selected outputs $P_i$ becomes a **positive** term with weight $2^{k+k'}$ on the complementary outputs. Indeed for each fixed $i,U$,
$$
                \sum_{p=1}^d\big(Y_p(U)^2-|U|\big)=0
$$
by column orthogonality. Here the subscript shows the output row previously implicit in $Y$. Use a separate outer row pair for each term before selecting its outputs, increasing the outer width by at most a constant factor. Keep both single-set tests even if some weights are zero. This gives exactly twice the original centered subtotal and retains the same bit-plane peak estimate. Replacing a negative term by a complementary positive one could greatly enlarge the allowed error in a *relative* comparison, which is why (3) has no slack.

## Even one prescribed quarter suffices

Both versions above need only the **same** input at every order, the indicator of the first quarter. The original construction has $|S|\le D/2$. Enumerate output rows so each pair is consecutive. Double the order and use raw rows
$$
                  \big(M[i,:],\ (-1)^e W_D[i,:]\big),
                   \qquad e=0,1 .
$$
These are orthogonal by summing the two blocks of columns. In the second block all consecutive pairs of Walsh rows $(2a,2a+1)$ agree on all even columns. Add any $D/2-|S|$ of those columns to the active support. Use the same groups within each copy, with weights zero on the extra copy. Inside every pair all the added positions cancel **for every returned sign choice**. The original support counts and forms stay valid. Permute columns publicly to put this enlarged support first. The resulting order is $2D$ and every scalar query still costs at most one original read.

For a small example take bits of $x=(1,-2,3,0)$. Their sets are $\{1,3\}$ and $\{2,3\}$ in one-based coordinates. The two projections have a common contribution at position 3, and their product has expectation one. Formula (2) has three terms on disjoint singletons and one square on position 3. Choosing all original signs positive on the all-plus row gives projections two and zero, signed output two, and squared excess $4-14=-10$. The added filler signs have no influence on any of these quantities.

The unknown step is the selector for (1) or (3). A bound on the ordinary peak on the quarter indicator alone would not give the required **local** normalization when a half-difference has only a few nonzeros. There is also no argument here deriving the comparison from loose peak control. Both limitations matter even though the matrix representation is entirely standard.
