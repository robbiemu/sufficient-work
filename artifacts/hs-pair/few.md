# Even partial readout with unbounded integer digits

Here is a strengthening of the [single-word obstruction](factors.md). The parity vector is prescribed, but neither the size of the integers nor the output positions being recovered need be set beforehand.

Keep the model of that note with $D$ polynomial in $n$, with $B$ independent private tables and $D\le Bn\log^a n$. Let $h$ be the smaller of the counts of the two requested parities at a factor, and let $p$ be the minimum number of private rows to be reported. Assume, uniformly over factors,
$$
                         ph\ge n^{1+\epsilon}
$$
for any fixed $\epsilon>0$. Then for a random sign word $s$, with probability $1-o(1)$ only $o(B)$ factors allow **any** of the following readouts:
$$
               L M(F)s=c+(F_b z)_I,\qquad |I|\ge p,\quad
               z\in\mathbb Z^n,\quad z\bmod 2\ \text{prescribed}.
$$
Here $L,c,z$ and even $I$ may be chosen after $s$, separately per factor, with no bound on the magnitudes. The identity must hold over the private choices as in the previous note. Requiring it only over tuples good for $s$, with the choices common to those tuples, gives the same result when $D\to\infty$. In the displayed model a bare fraction of the rows of a prescribed mixed-parity product would already run into the obstruction. For balanced parity even $p\ge n^\beta$ available rows suffice for the obstruction, for any fixed $\beta>0$.

## Trading output positions for exceptional sites

Use the notation of [the structural decomposition](factors.md#the-two-ranks). Discard the vanishing fraction with $q=\rho/n>\log^{a+1}n$. There are at most $qn$ exceptional cells in $E$. Of the reported rows at least half have at most $2qn/p$ exceptional cells, enough to select $v+1$ such rows since $v\le q$ and $p\ge n^\epsilon$. Take a nonzero $y$ on those rows orthogonal to the transpose-input space $V$. As in (8) there, use a test matrix $X=yt^\top$ for $t$ orthogonal to the forward-input space $W=\operatorname{span}\{R^a s\}$ and zero on the union $J$ of the selected exceptions. The readout gives $y_I(t^\top z)=0$, so some $w\in W$ agrees with $z$ outside at most $2qn(q+1)/p$ sites.

## Why the coefficient bound can disappear

Use the decomposition (6)–(7) there at the physical input vector $s$ embedded in the input summand. On a group in (7) the two cross terms in the square cancel because the two diagonal actions have opposite signs and commute with the exchange of labels. Comparing coefficients of $X_{ij}X_{il}$, $j\ne l$, in the squared norm gives
$$
             Q=\sum_a \omega_a(R^a s)(R^a s)^\top,\qquad
             Q_{jl}=\langle A_{ij}s,A_{il}s\rangle\quad(j\ne l).
$$
The transposed products give no cross term within one row, and the residuals contribute only squares. Thus $Q$ has range $W$, rank at most $q$, and off-diagonal entries integral and bounded by $D^3$ because each cell is signed or constant. Nothing about the diagonal is needed.

Find a largest nonsingular minor $Q[U,T]$ with the index sets disjoint, of size $l\le q$. The matrix
$$
                 Q'=Q[:,T]\,Q[U,T]^{-1}\,Q[U,:]
$$
agrees with $Q$ on off-diagonal entries outside $U\cup T$ by adjoining the entry to the minor. Take zero for the empty minor. On the remaining principal submatrix the difference is diagonal of rank at most $2q$. Delete its at most $2q$ nonzero diagonal sites as well, leaving indices $S$. Thus $Q[S,S]=Q'[S,S]$. Since $Q$ is positive semidefinite, the restriction of $W$ to $S$ is precisely the range of $Q[S,S]$ (factor $Q=PP^\top$ and restrict the rows of $P$). Consequently $w|_S$ is a linear combination of the $l$ columns $Q[S,T]$.

Subtract even integer multiples of those columns to put all combination coefficients in $[0,2)$. These columns have bounded **integer** entries on $S$. The full columns $Q[:,T]$ lie in $W$, so the modified vector still belongs to $W$. It agrees with the required parities and has magnitude at most $2qD^3$ on $S\setminus J$. This takes at most $4q$ extra ignored sites. If $W=0$, the forced odd sites already give a contradiction.

## Enough samples remain

The [random sample proof](after.md#a-random-sample-fixes-the-real-coefficients) still works with
$$
         e\le 2qn(q+1)/p+4q=O(h\, n^{-\epsilon}\operatorname{polylog}n)
$$
ignored sites. For each possible exceptional set fix a pairing of opposite requested parities outside it with at least $h-e$ pairs. In this version take just **one** uniform sample of $l_0=\lceil(q+1)^4\ln^2 n\rceil$ sites in the full set. For a successful word fix its entire witness including the exceptional set before sampling. The probability of touching an exception is at most $l_0 e/n=o(1)$. The probability of exposing at least half the chosen fractional witnesses is $O(l_0 q/n)$ and the unconditional rank-loss probability is $o(1)$ as in the cited proof. These estimates require no conditioning of the unrevealed signs on success.

Condition on the sample and exposed signs alone. The possible integer values on the sample give $\exp(O(l_0\ln n))$ choices, and there are at most $(n+1)^{e+1}$ choices of exceptions, rounding the estimate for $e$ up. For each choice with full sample rank, the reverse-order flips still cost probability $\exp(-\Omega(h/\max(1,q)))$ using incidence at most $2q$. This exponent beats both counts. Averaging over factors proves the claim. The good-tuples extension uses the degree-two orbit argument of the preceding note unchanged, on the rows actually requested.

**Boundary.** If $p$ rows and a set of $h$ odd sites are both fixed, multiplication by a signed indicator there can be acquired by putting the $ph$ desired cells into column signs of a public Walsh of order at least $ph$. After the word is returned, Walsh inversion and dividing out its signs reveal all those entries. Do this for each factor with independent physical columns if the budget permits. For example at $ph\le n$ with $B$ dyadic and polynomial in $n$, use $D=Bn$ for all $B$ factors at once. This example concerns linear readout given the entire response. HS only asks for the word. There is no bound here against nonlinear processing of that response or extra private access.
