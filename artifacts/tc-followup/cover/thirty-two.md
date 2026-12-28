# The 32-cap endpoint by weighting the low-degree corners

This calculation arose in pricing a seven-bit decoder for two products. The [side conversation](../plans/extension.md) pointed to [AIRR paper 10](https://airr.science/papers/ARR-2026-18YK5FEZFS9CXAM0/) and supplied the icosahedron plus face centers as a candidate with a numerical supporting-face check. The [Hardin–Sloane–Smith table](https://neilsloane.com/coverings/index.html) lists a covering radius of $22.6904804^\circ$ at 32 sites. No claim of priority, verification or adoption of another proof is intended. The arguments and bounds below can be checked without either source.

Use **degrees** for all angular quantities. In particular $\sin x$ means $\sin(\pi x/180)$, and the area $E$ of a unit spherical triangle is measured by its angle excess, $180/\pi$ times its area in steradians. The unit sphere has area 720 in these units. Write $h$ for the cosine of a cap radius less than a right angle and $D=1-h^2$.

**Claim.** The smallest $D$ allowing a cover of the unit two-sphere by 32 congruent caps is
$$
 D_* = 1-\frac{1}{\tan^2 36+2\tan 36\tan 24}
      =0.148805190622614\ldots .                                   \tag{1}
$$
The optimal sites are the 12 vertices of a regular icosahedron and the 20 normalized centers of its faces, up to orthogonal transformations and permutation. With at most 31 sites, **even $D=0.1535$ is impossible**. The proof of the 31-site exclusion is a separate strict inequality. It does not give that smaller code's optimum.

## From caps to corners

Let $N$ distinct unit sites cover the sphere at cosine $h>0$. Their convex hull contains the closed radius-$h$ ball about the origin, by comparing support functions in every direction. Every site is a vertex. Divide every polygonal face into triangles by diagonals, then project radially onto the sphere. This triangulates the sphere by short great-circle arcs. Each face triangle has its three vertices in a plane of distance $H\ge h$ from the origin. We will not assume that the perpendicular foot is inside the triangle.

There are $F=2N-4$ faces and $\sum_v(6-d_v)=12$, with $d_v$ the degree in this triangulation. Mark every vertex with $d_v\le5$. For a face with angles $\theta_1,\theta_2,\theta_3$, define
$$
 P=E+\lambda\sum_{\text{marked corners}}(\theta_i-64),\qquad
 \lambda=\frac{2D_*(\sin^2 36-\sin^2 24)}{1-D_*\sin^2 36}
          =0.056491031060344\ldots .
$$
Around a marked vertex the extra angular sum is $360-64d_v\ge40(6-d_v)$. Equality holds there only for $d_v=5$. The positive deficits sum to at least 12. Thus
$$
                  \sum_{\text{faces}}P\ \ge\ 720+480\lambda.       \tag{2}
$$
We prove a local upper bound $P\le (720+480\lambda)/F$ for $F=60$ at $D_*$, with equality possible only at $H=h$ with one marked angle 72 and two unmarked angles 60. We prove **strict** inequality for $F=58$ at $D=0.1535$. These are the two cases used below. A smaller set can always be enlarged to 31 distinct sites.

## The angular calculation

Order the vertices on their plane circle. Let $x,y,z$ be the three positive cyclic gaps in degrees seen from its center. They sum to 360. For $0<u<360$ define
$$
 g_H(u)=\arctan(\cot(u/2)/H),\qquad
 \Delta_H(u)=1-(1-H^2)\sin^2(u/2).
$$
Use the principal arctangent, with endpoint limits $\pm90$. The face angles are the three sums of pairs of $g_H(x),g_H(y),g_H(z)$ associated with the two incident edges. In fact the center of the spherical circumcircle is the unit normal to the plane, say $n$. At a vertex use the tangent direction toward $n$ and its perpendicular. The tangent to the next vertex at cyclic gap $u$ has components proportional to $(H(1-\cos u),\sin u)$ in these coordinates. Its signed angle from the first direction is $g_H(u)$. The previous vertex has the opposite sign for its gap. The sum lies in $(0,180)$ by strict monotonicity and $g_H(360-u)=-g_H(u)$.

On $[0,180]$ the function $g_H$ decreases and is strictly concave since
$$
           g'_H(u)=-H/(2\Delta_H(u)).
$$
It is nonincreasing in $H$ there. We use $g=g_h$ and $\Delta=\Delta_h$ at the tested bound.

### No gap exceeds 180

Decreasing $H$ to $h$ can only increase $P$. With no marked corner, concavity gives $P=E\le E_0=6g(120)-180$. With three marked corners the bound becomes $E_0+\lambda(E_0+180-192)$. Both bounds are strict against the required limit at both tested radii, as shown below.

With one marked corner let $x$ be the gap opposite it. With two marked corners let $x$ be the gap between them. Concavity on the two equal-weight terms bounds the price by
$$
 L_k(x)=a g(x)+2b g(180-x/2)-180-64k\lambda,\qquad
 (k,a,b)=(1,2,2+\lambda)\ \text{or}\ (2,2+2\lambda,2+\lambda).
                                                               \tag{3}
$$
The one-marked case at $D_*$ determines the constants. Take $y_0$ with $g(y_0)=36$ and $x_0=360-2y_0$. The addition formula for the cotangent and (1) give $g(x_0)=24$, with $0<y_0<x_0<180$. In detail, $\cot(y_0/2)=h\tan36$ and $\cot(x_0/2)=(1-h^2\tan^236)/(2h\tan36)=h\tan24$. Also $\Delta(u)=h^2/(1-D_*\sin^2 g(u))$. Hence
$$
        (2+\lambda)/2=\Delta(y_0)/\Delta(x_0).
$$
So $L_1'(x_0)=0$. Its strict concavity gives
$$
             L_1(x)\le L_1(x_0)=12+8\lambda=(720+480\lambda)/60.
$$
Equality forces $H=h$ and gaps $x_0,y_0,y_0$, with the claimed angles.

For the three remaining cases of (3), use the tangent at the specified **rational** $u$ below. Its maximum on $[0,180]$ is at one of the endpoints. Both endpoint values are strictly below the required limit. There is no sampled maximization in this argument.

### A gap can exceed 180

Suppose $x=360-s$ with $s=y+z\le180$. Put $v=s/2$. The largest angle is $g_H(y)+g_H(z)\le2g_H(v)$. The other two are each at most 90. Concavity gives
$$
 E\le4g_H(v)-2g_H(s)-180\le4g(v)-2g(s)-180.
$$
For the second inequality, the derivative with respect to $H$ has the sign of
$-2\sin(v)/\Delta_H(v)+\sin(s)/\Delta_H(s)$.
With $c=\cos v$ one has
$\Delta_H(s)-c\Delta_H(v)=(1-c)[1-(1-H^2)(1+c/2)]\ge0$,
since $1-H^2<0.16$. This proves monotonicity even though one signed base angle is negative.

This area bound increases with $s$ by concavity and is at most $4g(90)-180<E_0$. Thus the zero- and three-marked bounds still apply. With $k=1,2$, use
$$
 P\le 2(2+\lambda)g(s/2)-2g(s)-180
             +\lambda[90(k-1)-64k].
$$
The maximum of the right side occurs at $s=0$ or $180$. Indeed the derivative has the sign of
$$
 \Delta(s/2)-(1+\lambda/2)\Delta(s)=
 -\lambda/2+D[(3+2\lambda)w-(4+2\lambda)w^2],
 \qquad w=\sin^2(s/4)\in[0,1/2].
$$
The quadratic is negative at zero and positive at $1/2$ since $D>\lambda(1-D)$. The only possible interior turn is a minimum.

### Strict numerical inequalities with rational certificates

All entries in this table are **outward bounds**. Upper entries for the tangents refer to the larger endpoint value. The exact one-marked equality was proved symbolically above.

| Quantity | $D_*$, 60 faces | $307/2000$, 58 faces |
|---|---:|---:|
| Required limit, lower bound | 12.4519 | 12.8813 |
| Zero marked, upper | 12.2262 | 12.6540 |
| Three marked, upper | 12.2390 | 12.6910 |
| Large gap, one marked, upper | 10.9505 | 11.2752 |
| Large gap, two marked, upper | 12.4192 | 12.7440 |
| Tangent for one marked | exact | 12.8802 at $u=134.77752$ |
| Tangent for two marked | 12.4468 at $u=106$ | 12.8775 at $u=106.51272$ |

[Integer enclosure code](angles.py) · [Transcript](angles.txt). It uses Machin's identity for $\pi$, the alternating arctangent series through degree 61 on $[-0.21,0.21]$, and sine and cosine Taylor polynomials through degree 60 on $[0,22/7]$. Each remainder is below $10^{-39}$. Every arithmetic operation rounds both endpoints outward on that mesh. For the evaluations it uses $g(u)=(180-u)/2+\arctan(t\sin u/(1+t\cos u))$ with $t=(1-h)/(1+h)$, by the tangent addition formula. The arctangent is in degrees. The transcript checks the strict comparisons directly. From the repository root run

~~~sh
python3.11 -B artifacts/tc-followup/cover/angles.py | diff -u artifacts/tc-followup/cover/angles.txt -
~~~

## Attainment and rigidity

Combining (2) with the face bounds excludes 31 sites at the stated radius. At 32 and $D_*$ every face must attain equality. In particular $H=h$ for each one. A smaller radius is impossible. Equality in (2) implies every vertex has degree 5 or 6. The 12 marked vertices have degree 5.

To see that the equality table is attainable, let $u,v$ be adjacent unit vertices of a regular icosahedron, and $c,d$ the unit normalized centers of its two incident faces. Put $a=1/\sqrt5$. Adjacent icosahedron vertices have dot $a$, and the two opposite vertices in these faces have dot $-a$, as follows also from the cyclic permutations of $(0,\pm1,\pm(1+\sqrt5)/2)$ after normalization. Thus
$$
      p=u^\top c=u^\top d=\sqrt{(1+2a)/3},\qquad
      q=c^\top d=(2+5a)/(3+6a)=\sqrt5/3.
$$
The two triangles $u c d$ and $v c d$ replace the two incident center-to-edge triangles. The short arc $cd$ crosses the midpoint of $uv$, because $c+d$ is a positive multiple of $u+v$. Doing this on all 30 edges partitions the sphere. The angle cosines at $u,c,d$ in $u c d$ are $(q-p^2)/(1-p^2)=\cos72$ and $p(1-q)/\sqrt{(1-p^2)(1-q^2)}=1/2$ twice. Consequently the signed base angles are $36,36,24$, which by the gap equations above gives plane distance $h=\sqrt{1-D_*}$. For a normalized nonnegative combination of the three vertices, take coefficients summing to one before normalization. Its dot with at least one vertex is at least the norm of that original combination, hence at least $h$. The three caps therefore cover each triangle.

Finally an equality face matches one of these triangles by an orthogonal transformation preserving the marked corner. Every adjacent equality triangle is then determined. On a shared marked–unmarked edge the new vertex must be unmarked. On an unmarked–unmarked edge it must be marked. The two required distances determine the third unit vector up to reflection in the plane of the edge and the origin. The adjacent triangle is on the other side. Propagation across the connected face graph proves the stated uniqueness. No uniqueness premise is needed in the covering inequality.
