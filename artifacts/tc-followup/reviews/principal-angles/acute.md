# All scale ratios of at least two through the 3–4–5 angle

Use the [same-order model and notation](same-order.md) with two equal **ordinary** principal angles $\alpha=p$, $0<p\le\arctan(3/4)$, and arbitrary $A=a_1\ge2$, $r=a_2\ge2$. At every feasible deterministic budget an optimum assigns the two reducing planes independently and splits at most one. The minimum is the smallest of the entries below whose interval contains $B$.

| Second excess budget | First excess |
| --- | --- |
| $0\le B\le w$ | $Aw+F(B)$ |
| $0\le B\le rw$ | $w+A F(B/r)$ |
| $w\le B\le(r+1)w$ | $A F((B-w)/r)$ |
| $rw\le B\le(r+1)w$ | $F(B-rw)$ |
| $B\ge(r+1)w$ | $0$ |

Negative budgets are infeasible. The [saved theorem](../../../tc-overnight/shared/theory/same-middle.md) gives the same table through $\pi/6$, and through $\arctan(3/4)$ under $A=r$. The extension here is the full interval $(\pi/6,\arctan(3/4)]$ with distinct ratios. Second-budget shares have costs $r f(x),f(y)$, so fixing their sum makes the first cost a concave function on an interval. The endpoints give the table once every policy has a dominating plane pair.

## Reduction to two near-coordinate lines

Use $d_t,b_t,\eta_t$ from the [row and line bounds](same-order.md#what-the-coordinate-rows-and-the-leading-lines-cost). If $d_t<b_t$, the explicit plane pair there suffices. With $d_t\ge b_t$ on both sides, the [initial-budget theorem](same-order.md#initial-budgets) supplies a plane pair whenever either $E_t\le w$. If $E_t\ge a_t w$ and $E_{3-t}\ge w$, put the whole larger plane on task $t$ and the smaller on the other task. Thus the remaining case has $w<E_t<a_t w$ for each $t$. Since $E_t\ge a_t b_t$, the leading direction makes an actual angle $\eta_t<p$ with its nearest signed coordinate.

First suppose $\eta_1+\eta_2<\pi/2-p$. Both leading directions have the same nearest coordinate $e$, since different coordinates would put the two lines farther apart than $p$. Put $\theta_t=\arccos\|P_{S_t}e\|_2$, let $v_t$ be its normalized projection and let $z_t$ be the perpendicular line in $S_t$. In this range both tasks satisfy the conditional single-task estimate $E_t\ge a_t f(\theta_t)+f(\min(\pi/4,\arccos\|z_t\|_\infty))$. Its scalar certificate uses $a_t\ge2$, $\eta_t\le\arctan(3/4)$ and $E_t/a_t<2/5$, separately on each task. [Conditional estimate](../../../tc-overnight/shared/theory/same-middle.md#a-conditional-single-task-inequality) · [Internal certificate review](../../../tc-overnight/reviews/middle/review.md#the-conditional-estimate-and-interval-proof)

Every line pair across the two images has ordinary angle at least $p$, so $\theta_1+\theta_2\ge p$. The cross matrix of $(v_1,z_1)$ and $(v_2,z_2)$ is $\cos p$ times an orthogonal matrix, giving $|\langle z_1,z_2\rangle|=|\langle v_1,v_2\rangle|\ge\cos(\theta_1+\theta_2)>\sin p$. Thus the folded angle for the two $z$ lines is at least $p$. Their respective distances to coordinate lines have sum at least $p$ even after capping at $\pi/4$. These two inequalities permit choosing the larger and smaller plane shares at no greater cost on each task. The common-coordinate case covers every $p\le\pi/6$ since both $\eta_t<p$.

## The remaining angular range

Assume $\eta_1+\eta_2\ge\pi/2-p$ and put $\delta=\pi/2-2p$. By concavity and $\eta_t\le p$,

$$
 b_1+b_2\ge w+f(\delta).
$$

We may exchange the tasks to have $A\ge r$, since the desired statement is domination of every cost pair. Put $l=1/A$, $h=1/r$, so $0<l\le h\le1/2$. Keeping the extra term in (7) of the [price bound](same-order.md#what-the-coordinate-rows-and-the-leading-lines-cost) at prices $l,h$ gives

$$
 l E_1+h E_2\ge(1+l)w+(1-l)f(\delta). \tag{1}
$$

Write $b=h E_2$, so $hw<b<w$. At this same second cost the two middle plane assignments have smaller weighted total equal to

$$
 (1+l)w+\min\{K(b),(h-l)w+K(b-hw)\},\qquad K(y)=y+F(y)-w. \tag{2}
$$

It remains to bound the minimum by $(1-l)f(\delta)$. The largest value of $K$ is $K_{\max}=2f(p/2)-w$ because $K(f(x))=f(x)+f(p-x)-w$. It increases with $p$ and at $\arctan(3/4)$ is $8/\sqrt{10}-12/5<13/100$. Also $f(\delta)\ge6/25$ on the range considered. When $l\le5/11$, we have $(1-l)f(\delta)\ge36/275>13/100$. When $p\le\arctan(5/7)$, the lower bound $f(\delta)\ge10/37$ gives $(1-l)f(\delta)\ge5/37>13/100$. These bounds use the first term alone in (2).

This leaves $5/11<l\le h\le1/2$ and $\arctan(5/7)<p\le\arctan(3/4)$. For a fixed $h$, the maximum on $hw\le b\le w$ of $\min\{K(b),K(b-hw)\}$ occurs at the unique solution of $b_*=F(b_*-hw)$. Existence and uniqueness follow from continuity and strict decrease of $F$. By involution $F(b_*)=b_*-hw$. Write $b_*=f(p-x)$ and $b_*-hw=f(x)$ with $x<p/2$. Up to $b_*$ the term $K(b-hw)$ is increasing. Above $b_*$ the term $K(b)$ is decreasing. They agree at $b_*$. With $t=p/2-x$ this gives

$$
 \sin t=\frac{h w}{2 f'(p/2)},\qquad
 K(b_*)=K_{\max}-2(1+f(p/2))(1-\cos t).
$$

In the remaining range $w>39/100$, $f'(p/2)=\sqrt{1-\sin p}<13/20$ and $1+f(p/2)=\sqrt{1+\sin p}>5/4$. These follow at the lower endpoint from $\sin p>5/\sqrt{74}$ and $w>12/\sqrt{74}-1$. Consequently $\sin t>3/22$ and $K(b_*)<13/100-45/1936$, since $2(1-\cos t)\ge\sin^2 t$.

Adding $(h-l)w$ to the maximum of the minimum bounds (2) from above after its baseline is subtracted. Since $w-f(\delta)\le4/25$ and $h-l<1/22$, the result is strictly below

$$
 (h-l)f(\delta)+13/100-45/1936+2/275
 <(h-l)f(\delta)+3/25\le(1-l)f(\delta).
$$

The last inequality uses $(1-h)f(\delta)\ge3/25$. Thus a plane policy of the same second cost has first loss bounded by the original first loss in (1). This concludes the arbitrary-ratio proof.

## A middle budget with close candidates

Take two ordinary angles with cosine and sine $(4,3)/5$, and $A=21/10$, $r=2$. Put the smaller plane fully on task 2 and give task 2 the larger-plane angle with cosine and sine $(84,13)/85$. The normalized second budget is $58/85$, strictly between $w=2/5$ and $rw=4/5$. The residual angle has cosine and sine $(15,8)/17$, giving first excess $63/85$. The other middle candidate $2/5+(21/10)F(29/85)$ is strictly larger, as direct squaring of positive sides verifies. Both ratios are at least two and they differ. The $\pi/4$ example in the [order criterion](same-order.md#an-exact-middle-budget-and-its-boundary) uses a different range of hypotheses. [Exact checks](check.py)
