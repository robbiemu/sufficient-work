# The sharp margin at the 90% suffix

Requiring the visible block to contain at least 90% of the validation gradient's squared norm changes the best three-bit guarantee for the strict quarter cutoff. It lowers the worst lost robust margin from about **0.193699 to 0.136987**. On the 104 first queries this stronger guarantee actually **increased** purchases from 857 to 1,009. This is one reason to measure both coverage and error margins.

[Plan](../plans/capped-queries.md) · [Unrestricted theorem and definitions](../angle-bits/theorem.md) · [Motivating review](../reviews/angle-theorem/review.md) · [Comparison](../cutoff/README.md)

## Model and theorem

Fix one projection, nonzero visible candidate $h$, a visible space of dimension at least two and at least one hidden dimension. A deterministic encoder sees the whole candidate before the query and uses one of $m$ labels. The decoder knows the label, $h$ and the unit query. It must buy the full row if both decisions remain possible. There is no other information. As before, set $e=h/\|h\|$, $\theta=\arctan(\|u\|/\|h\|)$ for the hidden row $u$, and decompose the query as $(p,v)$. Put
$$
 t=1/4,\quad c=\sqrt{1-t^2},\quad \beta=\arccos t,\quad
 a=p^\top e,\quad b=\|v\|\le\gamma=1/\sqrt{10}.
$$
All $a^2+b^2\le1$ with $0\le b\le\gamma$ are feasible. Define $U_z=a\cos z+b\sin z$, $L_z=a\cos z-b\sin z$. The loss is the supremum, over purchases, of the robust margin $\max(0,L_\theta-t,t-U_\theta)$. The true full cosine can have a large margin even when this quantity is zero.

For $0\le x<y\le\pi/2$ let $s=\sin(y-x)$ and $h_0=t(1-\cos(y-x))$. Use continuous limits at the right edge. Define
$$
\begin{aligned}
 A(x,y)&=h_0+s\min\left(c,\frac{\gamma-t\sin y}{\cos y}\right),\\
 B(x,y)&=
 \begin{cases}
 -h_0+s\min\left(c,\frac{\gamma+t\sin y}{\cos y}\right)& y\le\beta,\\
 \cos x-t& y>\beta,
 \end{cases}\\
 C(x,y)&=
 \begin{cases}
 t(1-\cos y/\cos x)& x\le\beta,\\
 h_0+cs& x>\beta.
 \end{cases}
\end{aligned}
$$
Write $G=\max(0,A,B,C)$ and $G(x,x)=0$. In the last case of $B$ one may replace negative values by zero.

**The exact minimax loss** over all encoders and sound decoders is
$$
 \min_{0=z_0\le\cdots\le z_m=\pi/2}
      \max_{1\le i\le m}G(z_{i-1},z_i).                         \tag{1}
$$
An attaining encoder uses these intervals, with each internal boundary assigned to the cell on its right. To test a proposed radius start at zero and at each step extend as far right as $G$ permits. The radius works iff $m$ extensions reach $\pi/2$. This characterization requires no assumption that the original labels were connected or even measurable.

## Why a pair of angles suffices

Consider a robust decision at one angle and a possible opposite decision at the other. The following optimizations use closed inequalities, with strict witnesses by limits.

* **Reject at $x$, pass at $y$.** To minimize $U_x$ subject to $U_y\ge t$, use $a=(t-b\sin y)/\cos y$ and maximize $b$. For $y<\pi/2$ this equality is feasible for $b$ between $t\sin y-c\cos y$ and $t\sin y+c\cos y$, intersected with $[0,\gamma]$. The left endpoint is below $\gamma$ since $t<\gamma$. Larger $b$ than the right endpoint could only help satisfy $U_y\ge t$ when even the smallest $a$ gives $U_y>t$. In that region the minimum $U_x=-\sqrt{1-b^2}\cos x+b\sin x$ increases with $b$. Thus $b=\min(\gamma,t\sin y+c\cos y)$ is optimal. Substitution gives $t-U_x=A$. If the sphere constraint binds at the upper root within the cap, $a=t\cos y-c\sin y<0$ and one can increase it slightly. With slack one can also increase $a$. Thus the passing inequality can be made strict.
* **Pass at $x$, reject at $y$.** Maximize $L_x$ subject to $L_y\le t$. When $y\le\beta$, the largest $a$ is the smaller of $\sqrt{1-b^2}$ and $(t+b\sin y)/\cos y$. Along the latter branch $L_x$ increases with $b$ and along the former it decreases. Take $b=\min(\gamma,c\cos y-t\sin y)$, giving $B$. For $y>\beta$ the unrestricted maximum at $a=1,b=0$ works. Equality at $y$ rejects. Whenever a positive margin results, small perturbations can also give strict rejection.
* **Reject at $y$, pass at $x$.** Now minimize $U_y$ subject to $U_x\ge t$. Its boundary value increases with $b$. The smallest feasible $b$ is zero for $x\le\beta$ and $t\sin x-c\cos x$ otherwise. This gives $C$. If $x<\beta$ increase $a$ slightly to pass. At or above $\beta$ increase $b$ slightly along the positive unit semicircle. There is room since the starting value is at most $t<\gamma$.
* Robust acceptance at $y$ forces $a>0$ and hence $L_x\ge L_y>t$. No opposite decision is possible.

In each case the two actual rows can be placed on **one fixed hidden ray**. Choose the hidden query parallel to the ray in the $U$ cases, antiparallel in the $L$ case. This realizes both required endpoints without changing the two candidate rows after the encoder labels them. The remaining visible direction fills the query norm. The second case contributes only when its maximum is positive.

Each positive part is nonincreasing in $x$ and nondecreasing in $y$. For $A$ use the positive coefficient of $s$ for fixed $y$ and, on the capped branch, the derivative $(t\sin y-\gamma)/\cos^2 y$ of the minimizing $a$. For $B$ use decreasing $L_x$ at the optimizer and the expanding feasible region as $y$ increases for nonnegative $a$. For $C$ use its two formulas, which agree at $\beta$. All clipped functions extend continuously to the closed triangle. Therefore the worst loss for an interval is its endpoint value, as a supremum. The decoder uses the [exact extremum rule](../angle-bits/theorem.md#how-to-use-the-record) with the strict tie convention.

Conversely, restrict any encoder to that fixed ray and fixed $h$. Each nonempty label has a closed interval hull in angle coordinates. The lower bound for its two extreme points follows by approximating them with members and using the witnesses above. The at most $m$ hulls cover the closed interval by finiteness. Starting from the left, an interval reaching furthest at each step does at least as well as any such cover. This proves (1) and the decision recursion. Compactness gives a minimum. For a query-selected suffix the lower example can put the whole visible query in the **last included block** with two visible dimensions there, choosing $h$ there too. All shallower depths then fail the energy target. If previous prefixes must be nonzero, perturb the examples with strict score inequalities by arbitrarily small amounts, keeping the visible query norm fixed and fixing the perturbed $h$ before labeling the ray. No earlier prefix needs to reach 90%. This does not give a lower bound against the simultaneous use of other depth records.

## Certified widths

In the last equal-width cell, as $y\uparrow\pi/2$ the minimum in $A$ saturates at $c$ because $\gamma>t$. Uniform bins therefore still incur their [unrestricted worst loss](../angle-bits/theorem.md#a-sharp-finite-rate-guarantee). A different placement is essential. The [search](knots.py) proposes rational half-angle tangents. The [certificate](check.py) uses $\cos z=(1-r^2)/(1+r^2)$ and $\sin z=2r/(1+r^2)$ for $r=\tan(z/2)$, rational arithmetic and outward square roots. It bounds the upper loss of the [displayed code](knots.json). For the lower bound use the same $m+1$ points except with final tangent $1-10^{-24}$, ensuring finite hidden lengths. The checker verifies every separated pair. At least two points collide. These certificates do not require floating bisection to be correct.

| Bits | Lower | Upper |
|---:|---:|---:|
| 0 | 1.218245836551 | 1.218245836552 |
| 1 | .614464131580 | .614464131581 |
| 2 | .288232920357 | .288232920358 |
| 3 | .136987108795 | .136987108796 |
| 4 | .068872089624 | .068872089625 |
| 6 | .017161720636 | .017161720637 |

As a small example, with no bits take a query approaching $(-c e,t w)$ on the visible and hidden unit directions. Its hidden energy is only $1/16$. A purely visible candidate scores nearly $-c$ and one with arbitrarily large positive hidden part along $w$ can pass by increasing $b$ slightly. The same visible data must go to full fallback even with a robust margin approaching $t+c$. If the allowed query has **no** hidden energy this witness fails.

## What happened to the purchases?

Use exactly the [earlier bank](../cutoff/README.md#fixed-depth-results), the same first suffix containing 90% of the query energy, and the three-bit field for **that depth alone**. The comparison is retrospective. No boundaries were fitted to the panel counts. All early decisions agreed with the reference. Every unresolved row had strict witnesses for both outcomes under the one-field model.

| Query | Rows | True passes | Uniform full | New full | New early yes | New early no | Gained | Lost |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| First | 6,656 | 912 | 857 | 1,009 | 442 | 5,205 | 39 | 191 |
| Mean of four | 6,656 | 1,582 | 1,370 | 1,643 | 704 | 4,309 | 52 | 325 |
| All 15 subsets | 99,840 | 17,722 | 17,510 | 20,544 | 7,723 | 71,573 | 667 | 3,701 |

Gained and lost count individual early decisions relative to the uniform code. Ten first queries improved, 66 worsened and 28 tied. The [counts](counts.txt) also give results by cohort. A smaller maximum margin gives no ordering of the two codes' ambiguous sets.

A new field per depth still costs three bits per candidate before packing, plus common boundaries and identifiers. The displayed eight-cell table needs seven interior numerators under $10^{14}$ and one common denominator, fitting in $8\cdot47=376$ bits before indexing. Encode using squared rational cosines and cumulative squared norms acquired during full scoring. The test scans nine endpoints per field. A sorted lookup can binary search. Accessing the chosen field costs its lookup, the projected read and two extremum checks per row. A census requiring strict witnesses can stop at numerical contact. In service complete the row whenever a comparison is unresolved.

On the first queries, supplied fields incurred 28,084 candidate block visits with a restart, 24,825 with continuation and 47,616 direct. The uniform code used 27,082 with a restart. With no prior records and the first query charged in full across all 15 requests, the new code uses $6,656+20,544-1,009=26,191$ full rows and 465,974 restart or 407,292 continuation visits against 714,240 direct. Charge validation, forward passes, metadata construction and unchanged-checkpoint requirements as in [acquisition and reuse](../cutoff/README.md#acquisition-and-reuse). Known requests can instead cache their answers. The comparison counts logical work on stored Gram summaries. It gives no wall-clock result or guarantee for top-set membership or update direction.

## Reproduce

Use Python 3.11 with assertions enabled. Prior [split and reference checks](../cutoff/README.md#reproduce) cover the archived Grams. Floating search is optional and can round the last digit differently across platforms. The certified input is the pinned file.

~~~sh
set -eo pipefail
d=artifacts/tc-followup/capped-queries
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$d/check.py" | cmp - "$d/certificate.txt"
python3.11 -B "$d/test.py" | cmp - "$d/counts.txt"
~~~
