# A paid output rotation makes the shared four-bit guarantee useful

A few large output rows can force a poor step in the [original no-wrap test](width.md). Send **one sign per output row** to undo an orthogonal change of output coordinates. The resulting test for the entire two-product frontier uses the Frobenius norms and the largest column length. In particular it needs no bound on the largest row. The weight and input encoders remain linear for each fixed choice of their data-dependent maps.

## One weight, two given batches

Fix width $r=64$, $m$ output rows, $k$ original features and two given batches of 32 columns. The sender has $A,B_1,B_2$. The receiver needs $C_i=AB_i$ on just these columns. It knows the shape. Require expected squared Frobenius loss on each product separately. All signs, centers and scales are chosen before the dithers. Use the [nested cubic contract](frontier.md#contract), with subtractive, independent, continuous uniform fine-cell dithers known to both parties. One shared weight draw is used twice. No wrapping is permitted almost surely. Mean products may be biased.

* For the weight use 4 bits per scalar, fine spacing 1, coarse period 16. Thus the center limit is $15/2$ in absolute value.
* For each input use 8 bits per scalar, fine spacing $d$, coarse period $256d$. Thus the limit is $255d/2$. Use the same [16-bit step field](width.md) for both.
* The common output transform is $O=D_m\operatorname{diag}(\epsilon)$ for $m$ signs. With rows and columns numbered from zero, $D_{0j}=1/\sqrt m$ and $D_{ij}=\sqrt{2/m}\cos(\pi i(j+1/2)/m)$ for $i>0$. This is orthogonal by cosine products and the finite geometric sum. Each entry has square at most $2/m$. Apply $O$ on the left of the weight center. After each multiplication apply $O^\top$ to its output. The $m$ signs must be sent. The matrix convention is public.
* The centers have forms $OAL$ and $RB_i$, with a common $k\times64$ matrix $L$ and $64\times k$ matrix $R$. These two matrices are needed only at the encoder. They can be singular and need not invert one another. Private row or column scales, skip bits and feedback are excluded.

The total is
$$
                16+m+64(4m+512)\quad\text{bits}.                    \tag{20}
$$
This includes the signs even if some are unused. The preinstalled transform and shared random source are model assumptions. The receiver gets no other instance information. In particular these fields are not the [deterministic W4A8 clipping menus](../plans/clipping.md).

## Check once before varying the error budget

Write $p=m/12$, $q=32d^2/12$, $\sigma=\sqrt{pq}$. Let
$$
 E_i=\|C_i\|_F^2,\quad F=\max_i\sqrt{E_i},\quad
 c=\max_{i,j}\|C_i[:,j]\|,\quad l(n)=\lceil\log_2(4rn)\rceil ,
$$
$$
 u=\min\{1,(347/125)l(m)/m\},\qquad
 v=\min\{1,(347/250)l(64)/r\}.
$$
Set $\alpha=1/[8(1+(15/2)^2/(pu))]$. If $\alpha>1/16$, replace it by $pu/450$. Take the least header step satisfying
$$
               \sigma\ge\alpha F,\qquad
               \sigma\ge\sqrt{v}\sqrt{32/12}\ c/255.                \tag{21}
$$
Abstain if the header range is exhausted. Only nonnegative rational squared comparisons are needed for dyadic data. The three numbers used in (21) may also be replaced by certified upper bounds. Use a lower bound for the smaller norm when verifying (23) below.

**Conclusion.** For every passing header the exact minimum weighted loss at price $t$ on product one and $1-t$ on product two is
$$
 h(t)=64\sigma^2+\sum_{j=1}^{64}
         [\tau_j^2-(\tau_j-\sigma)_+^2],
 \qquad
 \tau_j=s_j\big[\sqrt t\,C_1,\sqrt{1-t}\,C_2\big],                 \tag{22}
$$
where $s_j$ denotes the $j$th singular value, with zero padding. At ceiling $B$ on product two, $B<h(0)$ is infeasible. Otherwise the exact answer is
$$
        \sup_{0<t\le1}\frac{h(t)-(1-t)B}{t}.
$$
For each feasible budget one deterministic choice of maps and signs attains the optimum in expectation over the prescribed dither. The supports match a converse that even allows unrestricted centers before imposing the box. This is at the specified header, with the signs available anew for each joint message.

**Useful class.** If both products are nonzero, a simple sufficient test for simultaneous error of at most a quarter of each zero-predictor error is
$$
                  64\sigma\le\min_i\sqrt{E_i}.                       \tag{23}
$$
The source precondition has an interpretation before calibration. Under a common scale, the two batches should have comparable total squared length. For example, for $m\in\{128,896,4864\}$, $\alpha<1/100$ by (21) and $\sqrt{v}\sqrt{32/12}/255<1/100$. The latter bound uses $c\le F$. If $F/\min_i\sqrt{E_i}\le3/2$ and the larger of the two right sides of (21) is in the header's $\sigma$ range, rounding upward costs a factor at most $257/256$. Therefore $64\sigma/\min_i\sqrt{E_i}\le64(257/256)(3/2)/100<1$. Equal-sized batches drawn at the same layer and loss position are natural candidates for this precheck. Equal size by itself does not imply it.

## Proof of (22) and (23)

Write the weight center before rotation as $\sqrt p M$, and the two input centers as $X_i/\sqrt p$. Orthogonal output decoding leaves the bias norm unchanged. The row dither variance and input-column variance give the same expression for each $O$,
$$
    D_i=64\sigma^2+\sigma^2\|M\|_F^2+\|X_i\|_F^2+\|C_i-M X_i\|_F^2 .
$$
In particular minimizing without the two cell constraints gives (22) by [the ridge solution](shrink.md) and [the rank-limited formula](width.md). It remains to implement the minimizing centers **inside** the boxes at every price.

For a fixed price let $M$ have orthogonal columns in the left singular directions with squared lengths $z_j=(\tau_j/\sigma-1)_+$. Put $X_i=(I+M^\top M)^{-1}M^\top C_i$ even on an unpriced batch. The shared maps exist by the construction in the ridge proof. Zero columns may be used where needed. For $Z=\sum_j z_j$,
$$
 Z\le\max_{0\le j\le64}\{\sqrt{j}F/\sigma-j\}.
$$
Indeed, take $j$ equal to the active count and apply Cauchy–Schwarz. At $F/\sigma\ge16$ this maximum is $8F/\sigma-64$. The maximum is nonincreasing in $\sigma$ and is always at most $8F/\sigma$. Thus the first test in (21) implies
$$
                         up Z/64\le(15/2)^2 .
$$
For the refined threshold evaluate the bound at $\sigma=\alpha F\le F/16$, using monotonicity for larger $\sigma$. For the replacement threshold use the weaker bound. If $F=0$ then $Z=0$.

Multiply $M$ on the right by a diagonal of signs followed by a normalized $64\times64$ Hadamard matrix, and apply the inverse to both $X_i$. The product and every term of the loss are unchanged. Since the original columns of $M$ are orthogonal, **each** new weight column has squared length exactly $pZ/64$ after rescaling. The inner signs can put every input component within $\sqrt{v}$ times its column norm simultaneously. In fact for a fixed nonzero column, each normalized coordinate is a sum of independent signs with squared coefficients summing to $1/r$. The two-sided tail above $\sqrt{v}$ is at most $2\exp(-rv/2)$ by $\cosh x\le\exp(x^2/2)$ and the exponential moment bound. Union over $64r$ positions costs at most $1/2$ since $347/500>\log 2$. At $v=1$ use the deterministic norm bound. Each input column has length at most $c/(2\sqrt p)$ by the singular values of the ridge filter. The second inequality of (21) gives the input range.

Fix these inner signs. For a nonzero weight column and any row of $D_m$, a fresh diagonal of output signs gives a normalized coordinate whose sign coefficients have squared sum at most $2/m$. The two-sided bound above $\sqrt u$ is $2\exp(-mu/4)$ when $u<1$. The same union argument over $mr$ positions gives a probability of success at least one half. At $u=1$ use orthogonality. By the equal-column identity, the weight rows now meet their limit. The signs do not affect the inputs. Both searches may be performed deterministically by enumeration, or by sampling and checking the actual inequalities. Each stage needs at most two trials in expectation under fresh uniform signs. This existence argument does not promise any specified seed will succeed.

Thus every priced ridge solution has a legal representative with the same two losses. The matrix $MM^\top$ is the continuous function $(\sqrt{tC_1C_1^\top+(1-t)C_2C_2^\top}/\sigma-I)_+$, where the positive part is spectral. With no rank cut the two losses are continuous, including the endpoint choices that optimize the other batch conditional on this matrix. The second loss is nondecreasing in $t$ by comparing priced optima. It sweeps the entire interval between its endpoints. If the budget exceeds that interval use $t=1$. At its lower endpoint the $t\downarrow0$ support limit gives the first loss by the same comparison. Every supporting price lower-bounds the constrained loss. This proves the claimed formula, attainment and infeasibility including equality cases.

For (23) let $E=tE_1+(1-t)E_2$. The function $x\mapsto x-(\sqrt x-\sigma)_+^2$ is concave. Jensen on the 64 squared values, including zeros, gives $h(t)\le16\sigma\sqrt E$ when $E\ge64\sigma^2$. Under (23) this is at most $E/4$ at every price. The all-budget result gives simultaneous attainment of the two inequalities. Zero energy in either task would make its relative target impossible since $64\sigma^2>0$.

## Boundary and accounting

For a simple check use two rank-one batches at any of the three row counts, each with first column $e_1$ and all others zero. The norm test above passes. Here $h(t)=63\sigma^2+2\sigma$ at every price, with the same two losses. Reducing the second batch to $e_1/100$ makes its quarter target impossible at the selected header, since already $64\alpha^2>1/40000$. This is a failure at that header. It leaves other rates or transforms open.

Count the two source products, a scan for the three norms, binary search over 65,536 headers, and if needed the 64-column Gram and scalar price search. The [original costs](width.md#cost-and-a-boundary) include lifting the frame and validating inner signs. Each further output trial and the decoder's inverse on the 64 outputs add $64$ length-$m$ cosine transforms and sign passes, $O(64m\log m)$ arithmetic with fast transforms, or $O(64m^2)$ directly. Numerical boundary cases need exact or enclosing arithmetic. Decoding still requires $64^2m$ multiply-adds. The sender can already have spent $64mk$ on the original products. A smaller message need not save total computation.

[Prospective rule on previously measured data](../plans/rotation.md) · [Rational screen](../calibration/rotation.py) · [Screen transcript](../calibration/rotation.txt). The six original header results keep their original meanings. The output rotation changes the charged model.
