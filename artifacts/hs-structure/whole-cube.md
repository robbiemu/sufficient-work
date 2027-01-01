# When the score is identically zero

Here is a boundary for using real geometry alone to approach the [two cubes](halves.md). Give a deterministic algorithm arbitrary computation, exact products in either orientation on **arbitrary real vectors** and the public reference Walsh table. It can have the exact row and column sums and every entry sign for free. There is no other access.

For all sufficiently large dyadic $n$ let $W$ be normalized Walsh of order $n$. For every algorithm using fewer than $\lfloor n^{1/32}\rfloor$ products there is a real orthogonal $Q$ of order $n$ with
$$
 \sqrt n\|Q-W\|_{\max}=O(n^{-1/32}),\qquad
 Q\mathbf1=Q^\top\mathbf1=\sqrt n e_0
$$
such that the proposed answer $x$ obeys
$$
 \|x\|_\infty,\ \|Qx\|_\infty\le1
         \quad\Longrightarrow\quad
                  \|x\|^2=O(n^{30/32}).                            \tag{1}
$$
The matrix maximum is entrywise. There is **no support restriction** in (1). The [one-sided construction](nearly-flat.md) gives a larger query exponent when only half the inputs are live. To handle all inputs we have to prevent them from canceling the signal placed on the reserved outputs. We put the corresponding rotation partners on few inputs **and** few outputs. This requires controlling the measuring directions in both coordinate systems.

For halves take $d=2n$,
$$
 H=2^{-1/2}\begin{pmatrix}Q&Q\\ Q&-Q\end{pmatrix},\qquad
 J=R=\{0,\ldots,n-1\}.
$$
Each product costs two products with $Q$ or its transpose. Then $Z=2H_{R,J}^\top H_{R,J}-I=0$ exactly. Membership in the good spectral space is automatic. The box on $\sqrt2 H(x,0)$ is precisely the second box of (1). Omitting the $\sqrt2$ changes only the constant in (1), by scaling $x$. A vertex has squared input length at least $n/2$ by applying the tight-coordinate count to $(x,Qx)$. The obstruction concerns obtaining a long vector even here.

## A reserve in both coordinate systems

Write $n=2^m$. Put
$$
 k=2^{\lceil18m/32\rceil},\quad t=\lfloor n^{1/32}\rfloor,\quad
 \beta=n^{-5/32},\qquad \epsilon=n^{-3},\qquad s=n^{-6/32}.
$$
Choose subspaces $I,K$ of the binary label space with $|I|=|K|=k$ and $K^\perp\subseteq I$, using the binary dot product. In real coordinates let
$$
   \mathcal D=\{z:\operatorname{supp}z\subseteq I,\
                    \operatorname{supp}Wz\subseteq K\}.
$$
The second condition is precisely invariance under translations by $K^\perp$, by the character formula and invertibility. Thus $\mathcal D$ has an orthonormal basis of normalized indicators of the $k^2/n$ cosets of $K^\perp$ inside $I$. The diagonal of its projector on $I$ is $k/n$. The same holds for $W\mathcal D$ on $K$, exchanging the two roles.

At order sixteen let the four-bit labels have basis $e_1,\ldots,e_4$ and use $I=\langle e_1,e_2,e_3\rangle$, $K=\langle e_2,e_3,e_4\rangle$. There are four input pairs inside $I$ differing in the first bit. Each normalized pair indicator transforms into signs of magnitude $1/\sqrt8$ on the eight labels in $K$, with zero elsewhere. This illustrates only the reserve, using toy sizes independent of the asymptotic rounding.

## Removing coordinates of two bases

Modify the [online choice of directions](nearly-flat.md#choosing-directions-online) for successive queries $q_i$ in $\mathbb R^n$, at most $t$ in all. Keep its nested frozen spaces $L$ and active spaces $A\subseteq L^\perp$. Start with $L$ spanned by the coordinate vectors on $I$ and $W^\top e_0$, and zero active space. Maintain
$$
             L=O L_0,\qquad
 L_0=\operatorname{span}\{e_i,W^\top e_j:i\in E,\ j\in F\},
$$
where $E,F$ start as $I,\{0\}$. The orthogonal $O$ starts as the identity and satisfies $\|O-\mathrm{Id}\|_{\rm op}\le2t\epsilon$.

On each request start with the projection of $A+\operatorname{span}\{q_i\}$ to $L^\perp$. In one pass take an orthonormal frame $D$ for the current projected space, of dimension at most $t$. Tentatively enlarge $L$ to $L_*=O L_{0,*}$ by adding vectors $Of$ for $f$ in **either** of the two fixed bases. Starting with $L_*=L$, keep
$$
                   G=D^\top(\mathrm{Id}-P_{L_*})D .
$$
While the rank is preserved, if any $Of$ has inner product of magnitude greater than $\beta$ with a unit vector of the projected working space, choose this $f$. The normalized projection $g$ of $Of$ off $L_*$ has at least as large an inner product. Adding $Of$ subtracts $D^\top gg^\top D$ from $G$. The determinant multiplier is $1-g^\top D G^{-1}D^\top g<1-\beta^2$, by orthonormalizing the projected columns. Stop on rank loss, exhaustion of violations, or after $M=\lceil 2t\ln(1/\epsilon)/\beta^2\rceil$ additions.

On rank loss or reaching the cap, $\det G\le\epsilon^{2t}$, giving a unit vector of the starting space within $\epsilon$ of $L_*$. Rotate its normalized projection on $L_*$ to that vector as in the [one-basis argument](nearly-flat.md#removing-large-coordinates). Both vectors are orthogonal to the old $L$, so the rotation fixes $L$. Multiply $O$ on the left by that rotation and freeze the rotated enlargement. Restart with the projection onto the new complement. The rank drops. When the tests are exhausted without this step, freeze $L_*$ directly, taking the projected space as the new active one.

There are at most $t$ rank drops, giving the stated perturbation budget, and at most $2tM=O(n^{12/32}\ln n)$ additions in total. On each completed request unit active vectors have coordinates bounded by $\beta+2t\epsilon\le2\beta$ in both original bases.

Use the [same head and tail rule](nearly-flat.md#preserving-what-earlier-directions-measured) with $\nu=1/(2\sqrt t)$, appending a batch of measuring vectors only after the request's last pass. Its hypotheses are the nested enlargements, the new active space being the projection of the old space plus one request, and the bounds on unit vectors. The formula $(b_j a_j-T_j)/h_j$ there bounds each coordinate's Euclidean norm across a batch by $4\beta/\nu+2\beta$ in **either** basis. The estimate on the squared active norm uses only orthogonality and nesting. Thus the matrix $U$ of all appended orthonormal columns has at most $t(t+1)/2$ columns, all perpendicular to the initial $L$. Later batches are perpendicular to earlier queries. We have
$$
 \max_i\{\|U^\top e_i\|,\|U^\top W^\top e_i\|\}=O(t\beta),
 \qquad
 \|x\|^2\le (1+e^2)\big(\|P_L x\|^2+\|U^\top x\|^2\big)             \tag{2}
$$
for $x$ in the span of the requests at any completed prefix. No near-coordinate bound for $P_L$ was used in deriving (2).

## Online products

Pair each appended $u$ with a unit $z\in\mathcal D$ perpendicular to $e_0,\mathbf1$, all earlier partners and every earlier request vector. These constraints leave room since $k^2/n\ge n^{4/32}$ and there are $O(t^2)$ constraints. The $u$ and $z$ families are orthogonal by the initial reserve. Write $V$ for the matrix of partners and $c=\sqrt{1-s^2}$. Use
$$
 T=\mathrm{Id}+(c-1)(UU^\top+VV^\top)+s(VU^\top-UV^\top),
 \qquad Q=WT .
$$
This rotates orthogonal planes, fixing $e_0,\mathbf1$ as required. For forward input $a$ make request $q_i=a$, and for a transpose input use $q_i=W^\top a$. Return the actual product with the current matrix. Later planes are orthogonal to those inputs to $T$ or $T^\top$ and to earlier planes, so all answers persist exactly.

Each row of $V,WV$ has norm at most $\sqrt{k/n}=O(n^{-7/32})$ by the two projector diagonals. The row bound for $U,WU$ in (2) is $O(n^{-4/32})$. Consequently
$$
 \sqrt n\|Q-W\|_{\max}\le O\left(\sqrt n\left[
       s^2((t\beta)^2+k/n)+s(t\beta)\sqrt{k/n}\right]\right)
                         =O(n^{-1/32}).
$$
Also $\|W-Q\|_{\rm op}=\|T-\mathrm{Id}\|_{\rm op}\le2s$.

## Why cancellation fails

Take the proposed answer as the last forward request. If both boxes hold, $\|x\|\le\sqrt n$ and
$$
    s\|U^\top x\|\le\|(WV)^\top Qx\|+c\|V^\top x\|\le2\sqrt k .
$$
The identity uses $V^\top T=cV^\top+sU^\top$. The first term costs $\sqrt k$ by the output box on $K$, the second by the input box on $I$. Without the latter restriction a component in the rotation partners could cancel the first signal.

It remains to bound the frozen part. There are $|E|=O(k)$ coordinate labels and $|F|=O(n^{12/32}\ln n)$ Walsh labels. Their cross Gram block has Frobenius norm $\sqrt{|E||F|/n}=o(1)$, so the joint Gram matrix is at least half the identity for large $n$. Hence
$$
 \|P_{L_0}x\|^2\le 2\big(\|x_E\|^2+\|(Wx)_F\|^2\big)
       \le 2\big(|E|+(\sqrt{|F|}+2s\sqrt n)^2\big).
$$
Rotating this space changes the projected norm by at most $2t\epsilon\sqrt n$, since $\|P_L x\|=\|P_{L_0}O^\top x\|$. Combining with (2) gives
$$
  \|x\|^2=O(k/s^2+k+|F|+s^2n+t^2\epsilon^2 n)=O(n^{30/32}),
$$
proving (1).

**Scope.** Exact sign Hadamards with all these entry signs admit no amplitude variation. The displayed neighborhood contains only one such table at large orders. It is easy to give a long answer there using a Walsh quadratic sign on an even number of bits and a single fixed last bit if necessary. The obstruction is to a product algorithm robust to these real perturbations, even one that takes advantage of common row and column sums and a zero score operator. It does not rule out an algorithm using exact flatness, discrete arithmetic on the products or other access to a supplied sign table.
