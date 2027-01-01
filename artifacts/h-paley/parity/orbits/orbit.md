# What one projective orbit can supply

Let $q\equiv3\pmod4$ be a prime power of characteristic greater than three.
Fix the ordered anchors $A=(\infty,0,1,c)$ and a four-row history. For each
extension $z$ write $S=A\cup\{z\}$. A slot indexed by $i\in S$ is the
restored row product summed over all columns on $S\setminus\{i\}$, with
the all-positive row at infinity. Denote it by $W_i$. In order
$\infty,0,1,c,z$ these are $G+1$ followed by $8T-q+7$ for the four triples,
in the order of the omitted finite point. The first four slots move with
$z$. The last is fixed by the anchors.

**Claim.** If some moving slot is nonzero, at most three labels of the
fiber can have their *unordered* five-point sets in any one
$\mathrm{PGL}_2(\mathbb F_q)$ orbit. No distinctness or separation of the
five elliptic invariants is assumed.

Thus in an unsigned graph of minimum degree four at a nonuniform history,
at every vertex of at least one side the surviving extensions use at least
two projective orbits. This applies on both sides unless all nonzero slots
are confined to one of the two fixed triple positions. Reversing the two
variable positions interchanges those fixed positions. The claim does not
exclude a core supported by several orbits.

## Transport with the diagonal retained

Use $v_x=(x,1)^t$, $v_\infty=(1,0)^t$, $\eta_\infty=-1$ and
$\eta_x=1$ for finite $x$. Put
$T_{ij}=\eta_i\eta_j\chi(\det(v_j,v_i))$.
In particular $T_{\infty j}=1$ for finite $j$ and $T_{ij}=\chi(j-i)$
for finite labels. The restored Hadamard array with the infinity column
negated has entries $T_{ij}-[i=j]$. This column sign disappears on every
four-row product. Its diagonal contribution to the slot omitting $i$ is
$$
 D_i=-\sum_{j\in S\setminus\{i\}}
             \prod_{k\in S\setminus\{i,j\}}T_{kj}.
$$
A projectivity with matrix $M$ induces an index permutation $p$ from
the source to the target. Let $Mv_i=\lambda_i v_{p(i)}$,
$r_i=\eta_i\eta_{p(i)}\chi(\lambda_i)$ and
$m=\chi(\det M)$. Then
$$
 T'_{p(i),p(j)}=m r_i r_j T_{ij},\qquad
 W'_{p(i)}=\left(\prod_{k\ne i}r_k\right)
                   \left(W_i+(m-1)D_i\right).
$$
Indeed each off-diagonal column contributes four determinant factors
and four column signs. Each diagonal term has just three off-diagonal
entries, giving an extra $m$. In particular $D'_{p(i)}=
m(\prod_{k\ne i}r_k)D_i$.

Suppose a projective involution fixes $A$ setwise and sends $z$ to
$z'$. Write $s_i=\prod_{k\ne i}r_k$. Its trace-zero matrix satisfies
$M^2=-\det(M)I$. For every anchor $j$, $r_jr_{p(j)}=-m$.
Consequently $s_i s_{p(i)}=-m$ on the moving slots since the same
$r_z$ occurs twice.

* For $m=1$, the two labels tie exactly when all four moving slots
  vanish. Indeed equality forces $W_{p(i)}=s_iW_i$ and hence
  $W_i=-W_i$. The converse follows by transport.
* For $m=-1$, equality requires $W_{p(i)}=s_i(W_i-2D_i)$. Applying
  this relation twice gives $D_{p(i)}=-s_iD_i=D'_{p(i)}$. Thus the
  two labels tie exactly when their diagonal contributions agree
  separately and their ordinary sums $W-D$ agree separately. This
  criterion includes the case of an involution fixing some anchors.
  The fixed triple slot agrees automatically.

## Count deletion classes

Choose one five-set $S$ in the orbit. A map yielding the required
anchors deletes one mark $x$ of $S$ in the sense that it sends
$S\setminus\{x\}$ to $A$. Equivalent deletions under the projective
automorphisms of $S$ give the same set of possible extensions. Within
one class, the extensions are an orbit of the setwise stabilizer $H$ of
$A$.

Recall the elementary cross-ratio calculation. On three common marks
normalized to $\infty,0,1$, the six permutations act on the fourth by
$$
 t,\quad 1-t,\quad 1/t,\quad t/(t-1),\quad
 1/(1-t),\quad 1-1/t.
$$
The Klein four double transpositions preserve a cross ratio and act
transitively on the four marks. Hence two four-sets on three common
marks are equivalent precisely when a permutation of the three sends
one fourth mark to the other. The stabilizer $H$ has order four times
the stabilizer size in this six-element action. The only exceptional
parameters are $-1,2,1/2$ and the roots of $t^2-t+1=0$, by equating a
nonidentity entry to $t$. The two exceptional orbits have size three
and two respectively. In either, any two distinct values are exchanged
by a transposition of the common triple. This transposition acts on
the whole five-set, so there is only one deletion class.

The following bound works without an exception. **There are at most
two deletion classes.** Otherwise choose three pairwise inequivalent
deletions and normalize the two other marks to $\infty,0$ and one
of the three to $1$. Call the remaining two $c,z$. A transposition
relating two deletions would exchange them on the whole five-set.
Thus each pair must be related by a three-cycle of its common triple.
Exchanging the names $c,z$ if necessary yields $z=1/(1-c)$.

For the deletions $c,1$, divide by $z$. The parameters
$c(1-c),1-c$ must be related by $t\mapsto 1/(1-t)$ in some order.
This gives $c^2(1-c)=1$ or $(1-c)^2=-1$.
For $z,1$, divide by $c$. The parameters $1/[c(1-c)],1/c$
similarly give $c(1-c)^2=1$ or $c^2=-1$.
Since $-1$ is nonsquare, $c=1/2$, an exceptional parameter already
settled. This proves the bound.

## One class and two classes

For a generic or harmonic parameter, $|H|=4$ or $8$. In its
square-determinant subgroup every element has order a power of two.
Two tied labels related by a nonidentity element of this subgroup
already force the moving slots to vanish. Indeed a tie fixes the vector
of moving slots under the signed permutation of anchors, using the
*same* factor $r_z$ throughout. At the power giving an involution, that
signed permutation squares to minus identity. More explicitly, for
an element of order $e$ even, the product of the $e$ row signs along
any anchor orbit counted with repetitions is $-1$: its matrix to the
power $e/2$ represents a square-determinant involution. The $e$ factors
$r_z$ multiply to one. Each moving coordinate therefore acquires
$(-1)^3$. Hence at most two labels can come from one deletion class.

For an equianharmonic parameter $|H|=12$. This order-twelve subgroup
of $S_4$ is $A_4$ and lies in the square-determinant subgroup since it
is generated by three-cycles. The Klein four gives three cosets.
Two labels from one such coset are related by a square-determinant
involution, so the bound is three.

The remaining case has two deletion classes and $H$ equals the Klein
four. Choose a source five-set with one deletion $z$ and anchors $A$.
A Klein transformation of the *source* can put a representative of
the other deletion class at $c$. No assumption on the source moments
is needed. Relative to the ordered target marks, possible maps then
have permutations
$$
 H\ \cup\ H\rho,\qquad
 \rho=(\infty\ 0\ 1)(c\ z)
 \quad\text{or}\quad (\infty\ 1\ 0)(c\ z).
$$
Indeed a map carrying the second deleted four-set to $A$ can be
chosen to permute their three common marks. It must act on them by
a three-cycle because the deletions are inequivalent.

The accompanying `orbit_check.py` completes this last finite step.
For each of the 32 source tournaments and two choices of $\rho$,
recover the determinant and the row signs for a permutation $p$ by
writing $f,b,d=p^{-1}(\infty),p^{-1}(0),p^{-1}(1)$. Set
$m=T_{fb}T_{fd}T_{bd}$, $r_f=1$, $r_i=mT_{fi}$ for $i\ne f$,
as forced by the normalized target. Changing all signs together
does not matter. Discard only cases where the target anchor tournament
would differ. For each of the 16 remaining cases, write the eight
target moment vectors as affine forms in the five unknown source
moments. For each choice of four vectors, impose equality of all five
coordinates by 15 linear equations. Integer elimination finds 712
consistent systems out of 1120. In every consistent system adjoining
the first four target coordinates as zero equations leaves the rank
unchanged. Thus four equal targets would have zero moving slots.
This proves the claim.
