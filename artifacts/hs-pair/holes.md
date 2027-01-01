# A few uncovered columns in each hidden block

Use the [hidden-axis model](affine.md) with scalar reads. Let $c\ge1$ be an upper bound on the number of columns per private block which lie on no contained affine flat of size at least $t/r$. Call them holes. No locations or subsets of regular columns are supplied.

* For every **fixed** $c$, both compact recovery in the promised orientation and the common mask for arbitrary banks still take $\widetilde O(d)$ and $\widetilde O(md)$ **charged** work respectively, with the same orientation conventions. The polynomial degree in the logarithm may depend on $c$.
* For $c=\mathrm{polylog}(2d)$, compact recovery still takes $\widetilde O(d)$ **deterministic probes**, allowing unrestricted computation. In particular this suffices for signing in probes. The sample search below for this version is expensive. The [separate charged argument](repair.md) replaces that search by constructing a panel from a prediction.

We answer the exception question in §9 of the [supplied handoff](../../records/80ffd7ef-43bd-4a1c-8122-18d78e207c60.md). The important issue is a possible *false* group of translations. Verifying character identities on nearly all the columns leaves a small orthogonal complement in each unknown block. At an apparent slope its projection has a geometry that can be tested without learning the true block partition.

Use $B$ known first. For $t\le4c$ apply [two-group recovery](../kh-sprint-2026-12-19/h1/two-groups.md) with $U=dt$, since the true row translation group has size at least $B$. Otherwise there are enough regular columns to use all the separation arguments in [the basic proof](affine.md).

## The singleton and the extended labels

In the singleton step the sample $R_0\times\{j:\lambda_j\in J\}$ certifies the predicted characters of every regular column on the orbit of $G$. Predictions are uniformly distributed but those on holes still need checking. For each column put $f_j(g)=(-1)^{h_j(g)}$. Restricted to true shifts $u\in D$, **every** column satisfies $f_j(g+u)=(-1)^{b_j(u)} f_j(g)$ where $b_j$ is its true slope. Thus its Fourier support on $G$ lies entirely among labels restricting to $b_j$, whether or not the prediction there is right.

The columns satisfy $\sum_j f_j f_j^\top=dI_P$ by row orthogonality. Subtract the regular terms. Each is a character outer product. In Fourier coordinates the remainder is diagonal and positive semidefinite. In a fixed restriction class its rank is at most the number of holes of that true block, at most $c$. Since the remainder there is a sum of the corresponding hole outer products, every hole uses at most $c$ frequencies.

On any candidate binary group use an explicit [small-bias list](../kh-sprint-2026-12-19/h1/rank2.md#1-a-universal-list-of-pairs-with-a-density-guarantee) of bias $1/(4c+4)$. A linear combination of at most $2c+2$ distinct characters vanishing on this list vanishes everywhere. The sampled normalized Gram has diagonal one and off-diagonal entries of magnitude at most the bias, hence is positive definite. Test the predictions of **all** columns on that list for $G$. A failure gives the same strict cut as before. A pass certifies all predictions.

Now the initial label fibers lie in true blocks. Each has at most $c$ holes and inherits the density guarantee on all its regular points. Use the sample and rectangle in [the row separation argument](affine.md#expose-the-row-translations). Its generator tests on $R\times S$ certify all regular columns. This brings us to the candidate $K$, which may still act incorrectly on holes. Its restriction to the initial label coordinates lies in $G$. Thus the orbit of the singleton is a suborbit of the verified one and the predicted slopes $\mu_j$ there are true characters on **that orbit**. They have uniform multiplicity $N=d/|K|$ and each slope fiber lies in a true block. Regular columns have these slopes on every orbit.

## What a possibly wrong slope must satisfy

Use signs on rows $(a,y)$ with $a\in K$ and $y$ one of the $N$ orbit representatives. A column of slope $\mu$ on every orbit has form $\chi_\mu(a)r(y)$, with $\chi_\mu(a)=(-1)^{a\cdot\mu}$. The space of functions of this form has real dimension $N$. It belongs to the true block with slope $\mu|_D$. Indeed the $D$-eigenspace is exactly the span of the $t$ mutually orthogonal true columns in that block, by dimension.

For a slope $\mu$, write $R_\mu$ for the $N$ by $N-l_\mu$ **sign** matrix of its regular columns on representatives. Then $l_\mu$ counts the holes predicted at $\mu$. The columns of $R_\mu$ are orthogonal with squared length $N$. The space left to holes at this slope has dimension $l_\mu$ and projector $E_\mu/N$ with
$$
              E_\mu=N I-R_\mu R_\mu^\top .                         \tag{1}
$$
In one true block the $l_\mu$ sum to at most $c$. Thus each hole has at most $c$ Fourier frequencies in $a$, with the same allowed list for all $y$. For any hole column $f(a,y)$ the coefficient
$$
              g_\mu(y)=\operatorname{avg}_{a\in K}\chi_\mu(a)f(a,y)
$$
lies in the column space of $E_\mu$ by orthogonality to the regular columns. For its predicted $\mu$ it is enough to establish **$|g_\mu(y)|=1$ for all $y$**. An average of signs attains either endpoint only if all signs agree.

For each slope obtain an injective label for its $N$ assigned columns, still in full physical coordinates. The available separating pool consists of all $y$ times the small-bias list in $K$. This separates because differences have at most $2c+2$ frequencies on each orbit. Use [the pivot and flat sample](affine.md#sample-all-the-flats-at-once). Its rank and sample bounds hold, since on a qualifying flat the predicted slope takes at most $|K|/B$ values. Nonempty intersections with slope fibers therefore have size at least $N/r$. Read the selected columns on all representatives at $a=0$. Call their binary labels at row $y$ the vector $x(y)$. Every regular bit of this fiber is linear in $x(y)$ with a coefficient vector independent of $y$. This remains true if the sample includes holes.

All work so far costs $\widetilde O(N)$ per slope after the rectangle tests. The algorithm knows neither $R_\mu$ nor the $l_\mu$. We now explain how to test the endpoint condition.

## Fixed number of holes, charged construction

Let $2^j$ be the smallest power of two strictly greater than $2c$. Take
$$
                 \Delta=c(2^{j-1}-1).
$$
If $N<2^j$, use all representatives. Otherwise $2^j\mid N$. Here is the reason constant degree suffices, fixing $\mu$ and omitting its subscript.

1. Every entry of the positive semidefinite $E$ is an integer in $[-l,l]$, by its constant diagonal $l$. For a fixed representative $z$ its column satisfies
   $$
       E_{yz}\equiv -(N-l)+2\,\#\{i:R_{yi}\ne R_{zi}\}\pmod{2^j}.
   $$
   This residue determines the entry uniquely. Each disagreement bit is affine in $x(y)$. Bit $v$ of a sum of bits is the elementary symmetric polynomial of degree $2^v$ over the binary field, by comparing coefficients of $X^{2^v}$ in $(1+X)^{\rm sum}$ modulo two. We need only degrees $2^v$ for $0\le v\le j-2$ to know the disagreement count modulo $2^{j-1}$.
2. Pick any $l$ columns of $E$ spanning its range. Any Boolean function of their entries on row $y$ is a binary polynomial in $x(y)$ of degree at most $l(2^{j-1}-1)\le\Delta$. Indeed any lookup function of the $l(j-1)$ count bits has a multilinear polynomial over the binary field. Substitution costs at most the sum of the degrees of those bits. In particular the predicate $|g_\mu(y)|\ne1$ is such a function for a hole, even though the real linear combination defining it is unknown. This is an existence statement about the test space.
3. Select representatives spanning the evaluation rows of **all** square-free monomials in $x(y)$ of degree at most $\Delta$, including the constant. The number is polylogarithmic for fixed $c$. At these $y$ test every assigned column against its predicted character on the small-bias list, i.e. $f(a,y)=\chi_\mu(a)f(0,y)$. A pass gives equality for every $a$ there. A regular column already satisfies it globally. For a hole, passing on these representatives forces the failure predicate to vanish identically. Thus the predicted character is correct on every orbit.

If a column fails at $a,y$, the shift by $a$ gives different derivatives at the orbit representative and at the base singleton. Form the function on $K$ which XORs that column at translates of the two rows. Pass to its period group as in the basic proof. This removes $a$, preserves every true translation and costs $\widetilde O(d)$ work. Restart the tests with this smaller $K$. There are at most $\log_2 d$ cuts.

After success the bit of any assigned column at $a=0$ is itself a polynomial of degree at most $\Delta$ in $x(y)$. For holes take the sign bit of $g_\mu(y)$ using step 2. For regulars the bit is linear. Thus the same sampled representatives recover **all** columns by binary interpolation, without identifying the exceptional ones. When $N<2^j$ use the explicit table. Work including the row selection and elimination is $\widetilde O(N)$ per slope. The vector of evaluated monomials gives an ordinary binary factor code, so the [mask proof](affine.md#a-compact-description-and-one-common-mask) applies. For an unknown dyadic $B$, signing needs only the capped list method there. To identify in the promised orientation with $B$ hidden, retain the joint panels and rectangles as there, always restricting by the successful singleton groups. If $t\le4c$ is possible, include the two-group recovery row panel and generator tests with lower bound $d/(4c)$ on the row group (rounded up to a dyadic divisor, or one when smaller). Their column bound is one. All tests discard shifts only by an actual failed derivative. With a correct small-$t$ guess the actual translation group is then known, $N\le4c$ and we can read its representative tables directly.

## Growing number of holes, probe bound

For polylogarithmic $c$ we can bypass the high degree by searching for a simultaneous sample with free computation. Here is a direct recovery argument. It does not need to prove that the apparent group $K$ is genuine.

At each slope read a basis of the evaluation rows $x(y)$ across its columns. By linear interpolation on that basis, predict each column at $a=0$ and extend using its predicted character. This gives an explicit sign table $\widehat A$ agreeing on **every regular column**. Some remaining columns may disagree. In each true block there are at most $c$ holes and their predicted slopes identify that block by restriction to $D$, though $D$ need not be known.

Consider any two possible layouts at this point with the same prediction, and fix a physical column $j$. In **each** layout take all holes of the true block of $j$, plus $j$ itself, whether or not it is a hole. Let $I$ be the union. Then $|I|\le h=2c+1$. At a predicted slope occurring in $I$, keep all predictions at that slope outside $I$. They are actual regular columns in at least one layout, since that entire slope belongs to the corresponding block of $j$ in the layout that included the slope. Thus the kept signs are mutually orthogonal. At that slope each of the two possible versions of column $j$ is orthogonal to all the kept predictions. Indeed either the slope belongs to its true block, where all holes have been removed, or the whole slope space is orthogonal to that block. At a slope absent from $I$ both versions have zero projection, by the bound on allowed frequencies and inclusion of $j$.

Enumerate **every** subset $I$ of at most $h$ columns. At each of its represented slopes remove the indicated indices from that slope's predictions. Skip guesses where the remaining sign columns there are not orthogonal. Take the sum over represented slopes of the orthogonal complements of the retained columns **inside their slope spaces**. If $l$ indices were removed at a slope its complement has dimension $l$ with projector diagonal $l/d$ in physical coordinates, since the whole slope space contributes $N/d$ and each retained sign column contributes $1/d$. Thus every listed space has dimension at most $h$ and projector diagonal at most $h/d$. The difference of any two possible versions of a given column lies in one such space.

Every nonzero vector in any listed space has support at least $d/h$, by projecting each coordinate vector and using Cauchy–Schwarz. Choose a common set of physical rows on which restriction to every listed space is injective. For existence, expose $h$ batches of $s$ independent uniform rows. In each still-deficient space fix a nonzero vector vanishing at earlier rows. The chance of failing to increase the sampled rank for this space in this batch is at most $e^{-s/h}$. Take $s=\lceil h\ln(2h(d+1)^h)\rceil$ and union bound over at most $(d+1)^h$ spaces and $h$ batches. Deterministic exhaustive search on the known predictions can find such a sample before any more probes. Read the whole sample. No two possible tables now differ. Enumerate to recover the table. If desired, after free computation store a block-specific compact description by choosing a compatible promised layout and using its low binary ranks from the covering bound.

For hidden $B$, run the argument separately for each dyadic guess with its own fixed transcript, group, representatives and predictions. Compare surviving tables and eliminate at least one per disagreement with a single physical read. This proves the probe statement. All numbers of reads, including trial guesses and pivot discovery, are near-linear. Enumerating the list or searching for this sample is not a charged near-linear algorithm.

## Why the second test is necessary

In [the switched examples](affine.py) take $d=Bt$, $P=Bq$, index Walsh in binary and let the apparent translations toggle the low $\log_2 P$ row bits. Switch columns $d/2+\{0,P/2,P,3P/2\}$ on the rows with both bits $P/2,P$ set. Relative to the correspondingly dephased unswitched table, every column has its original character on the base orbit. On odd representatives the switched columns change frequency by the bit $P/2$. Their coefficient at the original frequency vanishes. Removing that one translation bit leaves a genuine group. The replay checks the complement identity, residue recovery and the sampling test on those examples. It uses known actions, regular columns, dense arithmetic and the local number $l$ of holes for the degree calculation. For instance 127 of 128 representatives in one test refers to $l=2$, not the global cap $c=4$. The large asymptotic disperser and the packed selection algorithm are not executed.

This verifies a use of orthogonality to recover missing information. The examples at the [end of the basic proof](affine.md#a-boundary-from-orthogonality) can have **every** column uncovered. The argument gives no reduction from arbitrary Hadamards to a few holes.
