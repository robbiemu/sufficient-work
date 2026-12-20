# Deterministic recovery from a single batch of probes in a known erasure pattern

Let E be N=Kd specified cells of a d by d sign Hadamard B with BBᵀ=dI.
The signs outside E are given. Write r_i and c_j for the row and column
degrees of E. Assume

    max_{(i,j) in E} r_i c_j ≤ d/100.

There is a deterministic list of O((1+K²) log(2d)) probes inside E, computed
from the given data. From their replies one can recover all of B by a
polynomial number of exact arithmetic operations and comparisons in d.
Repeated positions need be probed only once. The list and decoder are uniform over
all sign Hadamards consistent with the given entries.

This is a special case of the [question about arbitrary erasures](cofactors.md). Here the
computation is polynomial and the probes form one batch. Both distinctions
matter when comparing to an adaptive counting argument with unbounded
computation. The hypothesis forces K²≤d/100 when N>0. Indeed under a
uniform edge of E, the expected log row degree is at least log K by
convexity of t log t with value zero at t=0. The column degree obeys the
same bound. The maximum of their product is at least K².

All preparation is charged. Reading a supplied complement can cost Θ(d²)
by itself. The result concerns additional queries inside known holes. It
does not give near-linear time for raw sign tables. It makes no bit-cost
claim. Empty E needs no work below.

## A deterministic positive semidefinite sampling lemma

Suppose rational or real positive semidefinite matrices M_a of size n by n
have sum H of operator norm at most 16 and total trace W. Fix ε=1/100.
Deterministically one can find nonnegative weights w_a on at most
O((1+W) log(2n)) indices so that

    ‖Σ_a w_a M_a − H‖op ≤ ε.                                      (1)

The algorithm uses polynomially many exact arithmetic operations and
comparisons in n and the number of matrices. We give details to account for
the cost of finding the list.

Discard zero matrices. Put V=max(16,W), p_a=tr(M_a)/V, and if necessary
add a dummy zero matrix with the remaining probability. For an index of
positive probability set Y_a=M_a/p_a−H. Under these probabilities,

    E Y = 0,    −16I ≤ Y ≤ VI,    E Y² = Σ_a M_a²/p_a − H² ≤ VH ≤ 16VI.

Use θ=ε/(128V), and let T be the least integer at least
512 V ε^(−2) ceil(log₂(4n)). For a running sum R of chosen Y matrices
consider F(R)=tr exp(θR)+tr exp(−θR). For each choice a, the
[Golden–Thompson inequality, e.g. Tropp (2.6)](https://arxiv.org/pdf/1004.4389)
and exp(u)≤1+u+u² for |u|≤1 imply

    F(R+Y_a) ≤ f_a = Σ_{s=±1} tr[exp(sθR) (I+sθY_a+θ²Y_a²)].
    E f_a ≤ (1+16θ²V) F(R).

No exponentials need be computed. Choose the least power of two J at least
max(2T,T²/(θ²V)), and replace exp(sθR) in f_a by (I+sθR/J)^J.
These approximations lie between e^(−θ²V) and 1 times the corresponding
exponential in positive semidefinite order, by |sθR|op≤T and
u−u²≤log(1+u)≤u for |u|≤1/2 applied to each eigenvalue. Each multiplier
I+sθY_a+θ²Y_a² is positive semidefinite. A minimizer of the approximated
score therefore increases F by at most a factor exp(17θ²V). Use the first
minimizer in a fixed ordering.

Starting at zero and repeating T times gives
exp(θ‖R‖op)≤F(R)≤2n exp(17Tθ²V), hence ‖R/T‖op≤ε.
Take w_a equal to the multiplicity divided by T p_a and ignore the dummy.
All powers are computed by squaring, and T and J have polynomial bounds
since W≤16n. This proves (1).

## The equations for missing signs

Use A equal to B outside E and zero on E. Identify vectors in R^N with
matrices supported on E and denote restriction to E by P. The Euclidean
norm on these vectors is the Frobenius norm on their matrices. Let
Y=B−A, and define known maps

    b = −P(A Aᵀ A)/d,
    ΦZ = −P(A Zᵀ A)/d,
    f(X) = P(X (A+X)ᵀ X)/d.

Expanding A Bᵀ A=(B−Y) Bᵀ (B−Y) gives dA−dY+Y Bᵀ Y, so

    Y = b + ΦY + f(Y).                                              (2)

Let Q_i be the columns missing in row i and P_j the rows missing in column
j. For any X supported on E and clipped to [−1,1], the operator norm
on d-space is at most √(d/100). Indeed, for each vector u,

    ‖Xu‖² ≤ Σ_i r_i Σ_{j in Q_i} u_j² ≤ (d/100) ‖u‖²,

since Σ_{i in P_j} r_i ≤ d/100. Thus ‖A‖op≤1.1√d and
‖Φ‖op≤1.21. Each of the N² coefficients of Φ has absolute value at most
1/d. In particular ‖Φ‖F²≤K².

For clipped X and X' there is an entrywise bound

    |f(X)−f(X')| ≤ L |X−X'|,

where for nonnegative Z and (i,j) in E,

    (LZ)_ij = ( c_j Σ_{q in Q_i} Z_iq
              + Σ_{p in P_j, q in Q_i, (p,q) in E} Z_pq
              + r_i Σ_{p in P_j} Z_pj ) / d.

This follows by changing the three factors one at a time. Each of the
three terms has row sums and column sums at most 1/100. For example, the
first has column sum Σ_{j in Q_i} c_j/d ≤ 1/100 at input (i,q).
The middle term is symmetric. The last is the transpose counterpart of
the first after exchanging row and column roles. Consequently every row
and column sum of L is at most δ=3/100.

## Moving the nonlinear error through a known linear map

For a clipped estimate X, freeze the linear term and take t=ceil(log₂(2N))
inner steps

    U_0=X,     U_{h+1}=clip(b+ΦX+f(U_h)).

Clipping is coordinatewise. Since Y is itself clipped, the absolute
difference at each step is at most |Φ(Y−X)|+L|Y−U_h|. Put

    D=Y−X,    J=L+L²+...+L^t,    R=L^(t+1),
    j=δ/(1−δ),    h=δ^(t+1).

It follows that

    |e| ≤ J |ΦD| + R |D|,     e=f(Y)−f(U_t).

All row and column sums of J and R are at most j and h respectively.
Writing φ_β for row β of Φ, define the following known positive
semidefinite matrices of size N by N, one for each output α in E,

    F_α = 2j Σ_β J_{αβ} φ_βᵀφ_β + 2h diag(R_{α,*}).

The weighted Cauchy inequality gives |e_α|²≤Dᵀ F_α D. Summing in α yields

    Σ_α F_α ≤ 2 j² ΦᵀΦ + 2 h² I,
    ‖Σ_α F_α‖op ≤ 2 j²(1.21)²+2 h² ≤ 1/100,
    Σ_α tr F_α ≤ 2 j² K²+2 h² N = O(1+K²).

Freezing ΦX is useful because the estimate after these inner steps
depends on the error through rows of Φ whose total squared norm is at
most K². A direct count for a single local nonlinear update can be larger
on irregular patterns.

## Reading the probes and decoding

Apply (1) once with M_α the block diagonal matrix with blocks φ_αᵀφ_α
and F_α. Both the norm and trace requirements just proved hold, and these
matrices depend only on given data. Probe Y_α wherever w_α is positive.
For notation let S select those rows with multipliers √w_α. Equation (1)
gives, for every vector Z and each clipped X,

    ‖SΦZ‖² ≥ ‖ΦZ‖²−ε‖Z‖²,
    ‖Se‖² ≤ (1/100+ε) ‖D‖²,     ‖e‖² ≤ (1/100) ‖D‖².

Define T Z=((I−Φ)Z,SΦZ). Its least singular value squared is at least
1/2−ε by ‖Z−ΦZ‖²+‖ΦZ‖²≥‖Z‖²/2. For the current estimate use the above
inner steps to form a=b+f(U_t). Compute the unique least squares solution

    V = argmin_Z ‖TZ−(a,S(Y−a))‖².

Only sampled signs are needed in this expression. The normal equations
use weights w_α directly, so no square roots are needed. At the true Y,
(2) gives residual (e,−Se). Projecting it onto the range of T and applying
the singular value bound gives

    ‖Y−V‖² ≤ (2/100+ε)/(1/2−ε) · ‖Y−X‖² ≤ ‖Y−X‖²/4.

Replace X by clip(V). Start at X=0 and repeat ceil(log₂(2N)) times to
obtain error at most 1/2 in Euclidean norm. Each true entry is ±1.
Taking the nearest sign gives Y exactly. All operations after sampling
are polynomial in d and make no further probes.

## Checks and scope

If N<d, any two possible completions B,C satisfy
D=−B Dᵀ C/d for D=(B−C)/2. A nonzero cell of D would have absolute
value at most N/d<1, impossible.

At N=d there can already be two completions with all degrees equal to
one. Put B₁=[1] and use the block recursion

    B_{2a} = [  B_a      B_a  ]
             [ −B_aᵀ     B_aᵀ ].

Block multiplication gives B_d B_dᵀ=dI and B_d+B_dᵀ=2I. Erase the
diagonal of B₁₂₈, leaving a skew matrix A with AAᵀ=127I. Both A+I
and A−I work. In fact the off-diagonal orthogonality equations force all
diagonal signs equal since A_ij is nonzero for i≠j. A single diagonal
probe therefore suffices by direct reasoning. For the general map (2)
on diagonal entries, b=0, Φ=(11ᵀ−I)/128 and f(X)_i=X_i³/128.
These formulas provide a small exact check of the sign, residual and
contraction calculations.

Erasing an entire row makes r_i c_j=d on its missing cells. The row
sums of L are then 3 and the above proof no longer contracts, though the
remaining rows determine the missing row up to a global sign and one
query resolves it. The hypothesis describes a sufficient condition.
For a full raw table E has all d² cells. There A=0 and the local
linearization yields no useful sampling guarantee.

Run `python3 -B spectral_check.py` and `python3 -B spectral_irregular.py` here. The diagonal replay checks both completions at d=128 and 256 with hand-certified weights. The second replay tests seven irregular holes in the Walsh table of order 512. It checks the cubic fixed point, the positive semidefinite bound, the normal equations and exact recovery from four estimates with four weighting patterns each. The general sampling routine is proved analytically. The replays bypass its large constants.
