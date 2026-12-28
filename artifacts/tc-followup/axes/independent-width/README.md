# The exact width for independent rounding at the shared optimum

For the same two products, a change in the law of the scalar rounding can require **six more channels** even with free real axes. At five vertices, pairwise independence needs 14 channels. Mutual independence of every triple requires 20, except at a single explicitly testable resonance where it requires 19. This conclusion allows design of the source factorization while keeping its weight image of minimum possible dimension. It is a price in transmitted scalar fields.

[Plan](../../plans/width-test.md) · [Original fixed-source theorem](../dependence/README.md) · [Pairwise construction](../two-wise/README.md) · [Changed diagonal](../../reviews/independence/review.md#two-failure-controls)

## Choice of problem

Use $n\ge5$, $s=\binom n2$, $m=s+n$, an oriented complete-graph incidence matrix $D$ and
$$
 C_1=\binom{aI_s}{bD},\qquad C_2=\binom{\operatorname{diag}(c_j)}0,
 \qquad a=1/2,\quad 0<b<1/(2n),\quad 0<c_j<1.
$$
Require distinct $c_j$. Set $C=[C_1\ C_2]$. The shared factor $A$ in $A[B_1\ B_2]=C$ has rank $r=s+n-1$. This is the joint output rank, so all realizations use the same weight image. Permit any such factorization and any inner width $k$. Under the [conditional ternary model](../dependence/README.md#family-and-theorem), each field rounds to adjacent ternary levels in range with the given scalar mean. Both products have the correct conditional mean. Before sampling one may change the joint inner basis, common output axes and separate input axes. All outer axes are real and supplied free. Every scalar field costs two bits. The weight is drawn once.

At second ceiling $N_2=\sum c_j(1-c_j)$ seek the first optimum
$P=sa+2sb-s(a^2+2b^2)$. At a lower ceiling there is no feasible encoding. The [endpoint proof](../dependence/README.md#geometry-at-the-endpoint) applies unchanged. Only simplicity and $a>nb$ enter the orientation argument. Both products have operator norms below one. The common threshold and [pairwise law](../two-wise/README.md) work for every $b$ here since $\sqrt b<1/3$. For arbitrary real probabilities assume the real sampling model. Thus with unrestricted or pairwise independent draws the minimum width for $P$ is $r$ by rank.

**Theorem.** With mutually independent draws in each set of up to three fields, or with full independence, the minimum width for $P$ is
$$
 \boxed{\displaystyle
 k_{\min}=2s-\mathbf1\{a/(1-b)\in\{c_1,\ldots,c_s\}\}.}                 \tag{1}
$$
For $r\le k<k_{\min}$, even the infimum exceeds $P$. This is an existence test using a freely chosen private row space. For a supplied factorization the private row space can still prevent attainment at or above (1). With full row rank on the weight side, $A=I_m$ would already suffice at $m$.

## One fractional product assigns a channel

At $P,N_2$ the oriented targets are the displayed matrices up to signs and permutations. Restore these coordinates. Let $X,Y=[Y_1\ Y_2]$ be the factor centers. Each column of $X$ has bottom sum zero. At any target zero a fractional center forces its partner to vanish. This follows by [taking covariance](../dependence/README.md#why-three-wise-independence-is-enough-for-the-obstruction) of the identically zero decoded entry with one scalar letter. The other summands use just three fields.

Assign channel $\ell$ to label $j$ if it contributes a **noninteger** product of centers in column $j$ of either task. Every label has a channel since the second diagonal entries are fractional. No channel gets two labels. Moreover a channel assigned to $j$ cannot contribute even an integer at the top diagonal of any other label.

* If the weight column has a fractional top coordinate $i$, its entire private row is zero outside the two columns of label $i$. If it has a fractional bottom coordinate, there are at least two by the bottom sum constraint. Any nonzero private entry must correspond to a first-task edge containing all of them, hence at most one edge.
* Otherwise the weight column is integral. A fractional private coefficient requires its nonzero weight coordinates to lie in the corresponding support. For a nonzero contribution this includes the top coordinate of the label or both bottom endpoints of its edge. The bottom sum excludes a lone endpoint. No different label contains the required support. Every other top coordinate of that weight column vanishes.

Suppose $j$ has just one assigned channel. At both top diagonals and at a bottom endpoint in the first task, this channel must supply the required fractions modulo integers. Write $x$ for its top weight, $z$ for the endpoint weight and $u,v$ for the first and second private coordinates at $j$. Then
$$
       xu\equiv1/2,\qquad xv\equiv c_j,\qquad zu\equiv b
           \pmod 1
$$
using the positive endpoint. At the zero in task two the nonzero $z,v$ must both be integral, hence of magnitude one. Thus $|u|$ equals $b$ or $1-b$. Since $|xu|=1/2$, it must equal $1-b$, forcing $|x|=a/(1-b)=c_*$. Consequently $c_j$ is $c_*$ or $1-c_*$. If every channel is assigned, the other labels cannot shift the top diagonal at all, so $xv=c_j$ and $c_j=c_*$.

Let $q$ count unassigned channels and $h$ count singleton labels. We have $k\ge2s-h+q$. Simplicity gives $h\le\mathbf1_{\{c_*\}}+\mathbf1_{\{1-c_*\}}$, with each indicator denoting presence in the list. The second term is available only when $q\ge1$. This proves (1) as a lower bound. The [compact limit argument](../dependence/README.md#why-three-wise-independence-is-enough-for-the-obstruction) applies even to varying sources of this rank, because the limiting weight image contains the joint image and has dimension at most $r$. At the second floor a mixture of admissible modes must attain that floor in every mode of positive probability.

## Saving precisely one channel

At $2s$ use $X=C,Y=I_{2s}$. Each output copies a single rounded letter. Suppose now $c_j=c_*$. Take a signed triangle vector $\lambda$ with $D\lambda=0$ and $\lambda_j=1$. The [diagonal control](../../reviews/independence/review.md#two-failure-controls) starts with $2s$ channels
$$
  X=\begin{pmatrix}I&0\\0&D\end{pmatrix},\qquad
  Y=\begin{pmatrix}aI&\operatorname{diag}(c)\\
             bI-\lambda e_j^\top&-\lambda e_j^\top\end{pmatrix}.
$$
The two private rows for $j$ are proportional. **Merge them** into the single weight column $(c_* e_j,-D_j)$ and private row $((1-b)e_j^\top,e_j^\top)$. All centers stay in range. The incidence columns other than $j$ still span the centered space, so the weight rank is $r$. The private rows are independent since each label other than $j$ has two independent pivots in its own columns, leaving one nonzero row at $j$.

Use full independence. Let $U,V$ be the two independent indicators on this channel, with means $c_*,1-b$. At $j$ the two decoded columns are
$$
             \binom{UV e_j}{(1-V)D_j},\qquad
             \binom{U e_j}{0}.
$$
The other channels supply the $+D_j$ corrections deterministically, since $\sum_{i\ne j}-\lambda_iD_i=D_j$. The means are exactly right and every entry rounds adjacently. The other labels use ordinary copies for the top and one incidence column gated by a Bernoulli $b$ draw for the bottom. Every integer second-moment bound is tight. Identity axes suffice.

At $n=5,b=1/128,c_j=j/16$ the three-wise charge is $2\cdot20\cdot35=1,400$ bits. Changing $c_8$ from $1/2$ to $64/127$ reduces it to 1,330. Changing it to $63/127$ instead keeps the cost at 1,400. All three use 980 bits with pairwise independence. The first optimum remains $10875/4096$ at the corresponding second floor. Testing (1) takes a scan after verifying the data. Construction requires one triangle, setting and rounding the fields and decoding the products. This is no time comparison.

## Why a supplied source can still matter

For $b$ rational in the stated interval, almost every choice of distinct $c_j$ at any fixed width has the original [rank obstruction](../dependence/README.md#why-three-wise-independence-is-enough-for-the-obstruction). Here is a useful version of the observation from the independent diagonal check. Write $d_j=a/c_j$. Before using any denominator hypothesis, the projected row space in that proof contains the rows of
$$
                    b I_s+L+M\operatorname{diag}(d),
$$
where $L,M$ are integer matrices. For an edge with fractional bottom weight use the row $b e_j$ exactly. In the other case use the signed sum of the selected private rows. In its first half all off-diagonals are integral and the diagonal differs from $b$ by the sum of the discarded integer products. The second half is integral. Thus all integer coefficients have magnitude at most $k$.

There are finitely many possibilities at fixed $k$. For each the determinant polynomial in $d$ has nonzero constant term, since $-b$ cannot be a rational noninteger eigenvalue of an integer matrix by the monic rational root test. Outside the union of their zero sets the projected rank is $s$, forcing private rank $2s$. These exceptional sets have measure zero, also after the smooth invertible change from $d$ to $c$. The scan in (1) solves a minimum-width design problem. This polynomial test gives a generic restriction on a specific source. A zero of one polynomial alone supplies no construction.

[Exact examples and local checks](check.py) · [Transcript](check.txt)

~~~sh
set -eo pipefail
d=artifacts/tc-followup/axes/independent-width
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$d/check.py" | cmp - "$d/check.txt"
~~~
