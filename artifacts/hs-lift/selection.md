# One decision suffices for the mask and costs much less than reporting the rows

Here is one **selection** problem on the [actual initial packet](bank.md#the-flat-bank-really-reaches-this-call). No fixed mask passes the whole promise. The hidden choices are a template, arbitrary signs on column groups and an arbitrary signed row order. The promise does not mention which masks pass. For infinitely many sufficiently large dyadic widths $d$ there is a single bank of $m=\operatorname{polylog}(d)$ diffuse inputs with all the following properties at the sharp [HS threshold](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md).

|Task|Worst-case cost or information needed|
|---|---|
|Select a valid mask from raw entries|Exactly **four scalar reads**, with $\widetilde O(md)$ total work. One product of four entries gives the decision.|
|Report a legal reply with the output rows in unspecified order|The same four reads suffice in $\widetilde O(md)$ work. Fewer cannot suffice.|
|Select from **any** such unordered reply alone|Deterministic $\widetilde O(md)$ work. Just its unhalved test flags suffice, allowing $\lfloor N^{3/4}\rfloor$ arbitrary additional wrong bits.|
|Select using only invariant polynomial values on the reply|All values through $c_1\ln d/\ln\ln d$ can fail together, for some fixed $c_1>0$. Degree $\lfloor\log_2 d\rfloor+1$ suffices with free computation.|
|Report the reply in physical order, even just its unhalved test bits|$d\log_2 d-(9+2c)d\log_2\ln d+O(d)$ scalar reads. Here $c$ is the fixed packet loss exponent.|

The unordered output includes the public bits and one multiset of complete row lists, with all test observations on a row kept together. The tiny internal flags can be cleared by a producer and ignored by a decoder. More formally one can give a full physical word modulo simultaneous permutation of the test rows only. A reported orbit must contain a legal word for the actual table. We distinguish raw entries from bit statistics of an already supplied reply. A degree bound in one model says nothing automatic about degree in the other.

The catalogue of templates, a sign word, the grouping and the bank layout are public. Their size and the work to read them fit the charged upper bounds. We prove that suitable public parameters exist and that the specified random choices work with high probability. We do not give a deterministic efficient search for a hard family. The charged algorithms given these data are deterministic. No circuit for the unknown table is assumed. This separation is on a promise, and contributes no super-near-linear lower bound for general HS.

## Two families of tables

Use [the two Walsh layouts](invariant.md#a-small-family-of-shifts-that-cannot-all-be-hidden) $A,B$ with $d=L^3$, now with $\log_2 L$ even. Write
$$
        K=\operatorname{pow2ceil}((\ln d)^4),\qquad n=d/K .
$$
Partition the columns $(x,y,z)$ by the first $\log_2 K$ binary coordinates of $z$. Denote these bits by $g$ and the other column bits by $j$. Take coordinates dual to the chosen basis for the row labels. The map $f(x,y,z)=(x+yz,y,z)$ leaves $g$ unchanged and permutes the $n$ labels within each group. The two raw table types are, before an arbitrary signed permutation of the rows,
$$
    T^0_{p,r;g,j}=\omega_g\chi_p(g)\chi_r(j),\qquad
    T^1_{p,r;g,j}=\omega_g\chi_p(g)\chi_r(f_g(j))\,\delta_{g,j}.
$$
Here $p,r$ are the outer and inner Walsh labels, $f_g$ is the within-group permutation, $\omega_g$ are arbitrary unknown signs, and $\delta$ is one **public** sign word of length $d$. Public field coordinates can be given as binary tables of basis products and trace pairing, with elementary binary field operations costing polylogarithmic work. For uniform estimates, both $\omega$ and $\delta$ can be absorbed into an unknown unit direction. The row permutation need never be aligned by the selector.

## Two carriers and a bank of small perturbations

Use the base inputs $E=\mathbf1/\sqrt d$ and $F_{g,j}=(-1)^{g_1}/\sqrt d$. Put $\gamma=1/K$ and take the grid step $q$, number $t$ of independent signings, and shifts $\chi$ (including the identity) of [the diffuse construction](blind.md#inputs-and-the-initial-call). These are $t=\operatorname{pow2ceil}((\ln d)^{18+2\lceil c\rceil})$, $q^{-1}=\operatorname{pow2ceil}((\ln d)^{100+20\lceil c\rceil})$, and the $h$ independent nonidentity shifts of [the matching estimate](invariant.md#one-bank-and-all-matchings). For each grid point $x\in[-1,1]\cap q\mathbb Z$ use both carriers
$$
                        D=E+xF,\qquad D=F+xE.
$$
Include each carrier and all vectors
$$
         D+\gamma\chi(S_l+\lambda S_{l'})/\sqrt d,\qquad
         l\ne l',\qquad \lambda\in[-1,1]\cap q\mathbb Z,                 \tag{1}
$$
for independent uniform sign words $S_l$ shared across the construction. Include both orders. Normalize each input by its norm and pad the bank by repetition to a power of two. All pre-normalization norms are between $1/2$ and $2$ for large $d$, since $E,F$ are orthogonal and each perturbation has norm at most $2\gamma$. All normalized coordinate peaks are at most $4/\sqrt d$ eventually. The unperturbed input $E$ occurs.

## The mask for each type

Let $\xi_{g,j}=\chi_g(j_1) b(j_2)$ where the inner label $j=(j_1,j_2)$ is split into $K$ and $n/K$ possible values respectively. Here $b$ is a bent word, the tensor power of $(1,1,1,-1)$ on the second factor. This factor has even binary width. Its normalized Walsh transform has peak one. Use
$$
               s^0_{g,j}=\xi_{g,j},\qquad
               s^1_{g,j}=\delta_{g,j}\xi_{g,f_g(j)} .
$$
For either type, after multiplying by its mask and testing $E$, the inner Walsh transform at each frequency vanishes on all but one group. On that group its normalized magnitude is $\sqrt K$. The outer factor $1/\sqrt K$ gives peak one, for **all** choices of $\omega$. The same holds for $F$. Thus any carrier has raw tested peak at most two before input normalization.

For each fixed signing label, shift, group, row and type, the group's contribution to the raw dot product on $\chi S_l/\sqrt d$ has a sign tail with variance proxy $1/K$. Conditional on $\delta$, simultaneously their magnitudes are $O(\sqrt{\ln d/K})$ with probability tending to one by a union bound. Absolute summation over the groups allows every $\omega$. Hence adding the perturbation in (1) costs at most $O(\gamma\sqrt{K\ln d})=o(1)$ for either mask on its own type. After normalization the peaks are bounded by a constant, below $\Lambda=\sqrt{2\ln(4md)}$ eventually. This proves the upper guarantee for any $\delta$ with a successful bank.

## No answer can cover both types

Consider only $E$. For a sign mask $s$, in each group take the normalized inner Walsh transform of $s_{g,\cdot}$, or of $(\delta s)_{g,\cdot}$ in the $f_g$ order, according to the type. Denote the results by $z^0_{g,r}, z^1_{g,r}$. If $s$ passed for all $\omega$ of both types, then
$$
              \sum_g |z^i_{g,r}|\le\Lambda\sqrt K
                        \qquad (i=0,1,\ \text{every }r).             \tag{2}
$$
Indeed fix $p=0$ and choose the signs to align the contributions at $r$. Averaging over groups, some group must have **both** inner $\ell_1$ norms at most $2n\Lambda/\sqrt K=o(n)$.

For either fixed normalized inner transform $U$, the number of sign words $w$ with $\|Uw\|_1\le e n$ for $e=2\Lambda/\sqrt K=o(1)$ is $\exp(o(n))$. Here is a counting argument. Keep the $\lceil e n\rceil$ largest magnitudes. The omitted squared mass is at most $en$, since every omitted entry is at most one. For each possible support, cover its Euclidean ball of radius $\sqrt n$ by a $\sqrt{en}$-net of size at most $(1+2/\sqrt e)^{\lceil en\rceil}$ by packing. There are $\binom n{\lceil en\rceil}$ supports. After inverse transformation each word is within $2\sqrt{en}$ of a net center. Rounding that center to signs changes the word at at most $4en$ sites. The binomial volume bound $\sum_{i\le4en}\binom ni=\exp(o(n))$ and the net sizes give the count.

Choose $\delta$ uniformly. For a fixed group, any simultaneous solution on that group would express $\delta_{g,\cdot}$ as the product of two such exceptional words, using the respective inner transforms. Its probability is at most $2^{-n}\exp(o(n))$. With high probability **no** group permits this. This contradicts (2). Thus the sets of masks robust for every member of each type are disjoint. We do not claim disjointness for two individual Hadamards.

## Four reads, optimally

Within one group take four columns differing only in $x$, with $x$ values forming an affine binary parallelogram. Their product in any one physical row is $+1$ on type zero, and the product of their four public $\delta$ entries on type one. Both Walsh phases cancel, including the common $yz$. There are $d/4$ disjoint such parallelograms by fixing two coordinate directions and taking cosets. With high probability at least one has negative $\delta$ product. Find it in linear work and use its four entries on a single row. This selects the correct mask without finding any hidden group sign or row label.

Conversely fix any consistent path of at most three scalar reads. For either type and **every** $\omega$, one can realize it by a signed row permutation. On any one row, at most three distinct transformed column labels give at most two independent binary constraints on the Walsh row after removing an overall sign. Two distinct nonzero differences from the same base are independent over the binary field. Thus every pattern fits on at least $d/4$ choices of row, before enforcing distinctness between the at most three physical rows. Choose different labels and extend the permutation. Since row permutations and reversals preserve all peaks, a successful answer on this path would work for both types and all group signs, which we have excluded.

## Reading the decision from any legal word

Use the actual common promised initial trial at the bin containing $2\mu$. The [diffuse calculation](blind.md#inputs-and-the-initial-call) applies by the bank peak bound, with both screens inactive, $F_{\rm res}=fI$ and $|f|\le5/8$. Write $a^2=s_0/(M W_N)$, $R=\Theta((\ln d)^{10+2c})$, $\tau=R^{-6}$, $k=da^2/32$, $\sigma=\|v\|/\sqrt d\ge a/\sqrt{32}$, and $u=v/\|v\|$. Thus $\|u\|_\infty\le1/\sqrt k$. For a raw test row $T_i$ write
$$
       L_i(w)=(\Lambda/C)\langle T_i,v\odot w\rangle,\qquad
                       C=\lceil e^4\Lambda\rceil .
$$
For any bank vector $w$ before normalization the unhalved signal differs from $L_i(w)/\|w\|$ by $O(\ln d/\sqrt d)=o(\tau)$ from the rounded multiplier estimate. All estimates are uniform on boxed inputs. We use just the unhalved flags.

The sign signals that we would like to see are
$$
         Y_l=L_i(\chi S_l/\sqrt d)
                 =b\sigma\sum_j T_{ij}\chi_j S_{lj}u_j,
                              \qquad b=\Lambda/C .
$$
Here $j$ ranges over all columns. The $Y_l$ are not themselves tests. For fixed row and shift call $\lambda$ an offer for $(l,l')$ if **some** carrier has a clear flag and the associated (1) also has a clear flag. Determine all offers by scanning the given bits. On an uncorrupted row these implications hold.

* Every offer has $|Y_l+\lambda Y_{l'}|\le10\tau/\gamma$. This follows by subtracting the two near-zero tests after undoing normalization.
* If $|Y_l|\le |Y_{l'}|$, some offer exists. Choose a continuous carrier cancelling $L_i(E)$ against $L_i(F)$, using the larger in absolute value as denominator. Choose $\lambda$ cancelling $Y_l$ against $Y_{l'}$. When both entries vanish use zero. Round the two parameters to the grids. The values $L_i(E),L_i(F)$ have magnitude at most two by the boxes. Also $\gamma |Y_l|\le4$ by subtracting the tests for $E$ and $E+\gamma\chi S_l/\sqrt d$. Thus both rounded residuals are $O(q)=o(\tau)$ even after normalization. Both bits must be clear.

Let $M_i=\max_l |Y_l|$ for this shift. Choose the first denominator $l'$ having offers for all other indices and use their first absolute ratios, with one at the denominator. Return a zero list if none exists. As in the [list decoder](blind.md#extracting-and-sorting-the-lists), on a good row with $M_i>0$ this estimates $|Y_l|/M_i$ within $20\tau/(\gamma M_i)$ in every coordinate. Indeed the chosen denominator has magnitude at least $M_i-10\tau/\gamma$, and the absolute ratio offered is at most one.

Compare the resulting lists by the same multiset sort for each shift against the reference, now with width $\gamma/R$ and $t^2$ equally spaced offsets. Accept type zero if each shift has an offset matching at least $d/2$ rows. The two estimates that pay for the extra scale are
$$
            t\tau R^2/\gamma^2=o(1),\qquad 1/R=o(a).
$$
The first follows from the stated powers, since $18+2\lceil c\rceil-4(10+2c)+8<0$.

The [uniform properties](blind.md#uniform-properties-used-by-the-decoder) apply to all the unknown column signs simultaneously by absorbing them in $u$. On type zero every shift permutes the true magnitude lists. For at least $7d/8-o(d)$ matched pairs the common maximum is at least $b\sigma>1/R$ and both rows avoid all corruptions. Averaging over offsets splits such a pair with frequency at most $t(40\tau R^2/\gamma^2+1/t^2)=o(1)$. On type one take the shift with small correlations. If at least $d/2$ rows match, at least $d/3$ matched pairs are good. Orient each from smaller to larger maximum. The uniform estimate gives some $l$ at some such pair with $|Y_l|>b\sigma$ on the first side and $|Y_l|<b\sigma/256$ on the second. Since both maxima lie in $[b\sigma,4/\gamma]$, their normalized coordinates differ by at least $(255/1024)b\sigma\gamma$. The combined estimation error is at most $40\tau/(\gamma b\sigma)=o(\gamma\sigma)$ and the grid width is $o(\gamma\sigma)$. Matching is impossible. All tests involving one physical row stay together throughout. A changed bit costs at most one bad row, and $N^{3/4}=o(d)$. All loops besides the row index and all list lengths are polylogarithmic. The sorting, extraction and mask construction have the claimed charged cost.

## The lower degree obstruction and the cost of row labels

The [invariant-count obstruction](ledger.md#exact-agreement-within-the-error-allowance) applies simultaneously to the two whole families with one modification. Take the Gaussian input on just group $g=0$, with independent entries there of variance $2K a^2$, and zero it elsewhere. Its expected squared length is $2da^2$ and it clears the required length with probability tending to one by concentration in $n$ dimensions. Every relevant coordinate variance is at most $O(Ka^2)$, which is $o(1/\ln d)$, so the boxes on both templates fit with probability tending to one. The stacked signal map still has polylogarithmic norm. Each test row's full law is still common across the two templates. The same variance and integer correction proof gives identical invariant values up to the stated degree. Crucially, for a fixed type all $\omega$ give exactly the same test **magnitudes** on that support, so correct only two words. All row orders then work by permuting those rows. A selector based on the invariant values alone must give the same mask on all these possibilities, contradicting (2). The [multiset reconstruction](ledger.md#recovering-the-multiset) proves the upper degree bound.

For the scalar cost of the labelled reply, fix type zero and $\omega=+1$. We need the [layout count](ordering.md#counting-layouts) even with **only the unhalved test bits, including both carriers and perturbations**. Here is why it still holds. If two permutations with witnesses $u,w$ give the same physical test bits, their extracted lists at each index are identical. Consider just the identity shift. Suppose at least $d/\ln d$ indices have absolute correlation
$$
               \left|\sum_j T_{ij}T'_{ij}u_j w_j\right|\le1/2 .
$$
Use the [layout estimate](ordering.md#one-bank-for-all-witnesses-and-layouts) on these indices after discarding $o(d/\ln d)$ corrupted rows. Allow either orientation per pair and a subset of size at least $d/(2\ln d)$. This adds a factor at most $4^d$ to the union bound, as in the [partial matching argument](invariant.md#one-bank-and-all-matchings), retaining the exponent $\Omega(tk/(\ln d)^4)$. Orient by **increasing** $M_i/(b\sigma)$ using the respective witness scales. Some row and label then have standardized magnitude above one on the first side and below $1/256$ on the second. Both standardized maxima are between one and $4/(\gamma b\min(\sigma,\sigma'))$. Thus the normalized lists differ by $\Omega(\gamma\min(\sigma,\sigma'))$, more than their errors, a contradiction. These uniform events and the previous high probability bank conditions may all be imposed together. The counting proof now gives the lower bound $d\log_2(da^2)-O(d)$.

For the upper bounds first learn the type with four reads. In the transformed column coordinates choose a binary subspace of size $s=\operatorname{pow2ceil}(da^2)$ inside group zero, possible since $K a^2=o(1)$. Take $v$ supported on its preimage, equal to signs there. Length suffices, and the unknown group sign has no effect on magnitudes. For every rounded multiplier vector restrict it to this support in transformed order and include the known column signs. Its norm is at most $\sqrt{s/d}$ by the diffuse estimate. Use the [public Walsh selector](../../records/73193263-8646-4757-b4e3-57aab9e79b51.md) at width $s$ on all these restricted inputs. This gives one signing with every raw test bounded by $\sqrt{s/d}\sqrt{2\ln(4ms)}=o(1)$. Compute all restricted output magnitudes, repeat them in canonical row order, fill the public registers from $v$, use free vector zero and clear the tiny internals. This gives the unordered word in charged $\widetilde O(md)$ work. A cheaper probe count would contradict the raw selection bound by the decoder above.

For the labelled word, query in each physical row the preimages of zero and the $\log_2 s$ basis columns, undoing the known column signs. Ratios to the zero entry determine the restricted Walsh character. This places all magnitudes correctly with $d(1+\log_2 s)+4=d\log_2(da^2)+O(d)$ reads. The flag computation still takes $\widetilde O(md)$ work. In particular the gap is between four and order $d\log d$ reads on the **same** bank and supplied-table family. Both work bounds are within the general HS budget.
