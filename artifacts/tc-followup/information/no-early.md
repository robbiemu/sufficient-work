# What does the last gradient buy?

When both update verdicts remain possible after measuring the switched gradients, can random sampling of common rows give a useful distribution-free assurance without ever finishing the panel? Under the [common-vector model](common.md) the sharp answer is **no**. Even one omitted positive-length row can drive the best uniform approval rate on the good completions down to the false-assurance allowance itself.

This result concerns *all* direction-good completions of a supplied request. The earlier [31 and 62 probe limits](../probes/same-function.md) require coverage only on panels with perfect membership. On the distinct lists studied here they allow always declining. We make no change to those limits.

## Conditional theorem

Fix the observations and masks, including the switched vectors themselves. Suppose the possible updates are
$$
 x=p+a+\sum_{i=1}^m\ell_i v_i,\qquad
 y=q+b+\sum_{i=1}^m\ell_i v_i ,
$$
where $p,q$ are nonzero visible vectors, $a,b$ are fixed hidden vectors and each $v_i$ is an arbitrary unit vector in a common hidden space of dimension at least three. All $\ell_i>0$. The two spaces are orthogonal. The gradients of all other rows are known. Charge one probe to learn any one $v_i$, including all its coordinates. Choices may be adaptive and randomized. There is no prior over the inputs. No joint feature of the unseen directions is available.

For $0<\rho<1$ suppose there are both a strict pass and a strict failure of $\cos(x,y)\ge\rho$. Define $\alpha$ as an upper bound on approval probability on **each failing completion**. Then

* with a hard cap below $m$, the best possible infimum approval probability over passing completions is **$\alpha$**, even if completeness is required only at strict passes,
* if approval must have probability at least $\beta$ on every strict pass, the smallest possible worst-case probability of reading all $m$ is $(\beta-\alpha)_+$, even taking the supremum only over strict passes,
* the analogous minimum worst-case expected number of probes is $m(\beta-\alpha)_+$.

Take $0\le\alpha,\beta\le1$. Worst case means a supremum, allowing a sequence of inputs. An immediate approval coin of probability $\alpha$ suffices for the first statement. For the others take disjoint events of mass $\min(\alpha,\beta)$ and $(\beta-\alpha)_+$ for immediate approval and exact acquisition with a full test. Otherwise decline. These upper bounds use the permission to issue false assurances. Under two-sided error the optimum error at every cap below $m$ is $1/2$.

## A local proof

The argument works for **any** smooth real decision margin $f$ on a product of row spaces if at one zero a separate smooth change of each row has nonzero derivative. Let $z_i(t)$ denote such row paths through the zero, reparameterized to give derivative one in each coordinate. Then for any finite set of offsets $d$,
$$
 f(z_1(\delta d_1),\ldots,z_m(\delta d_m))
       =\delta\sum_i d_i+o(\delta)
$$
uniformly on that set as $\delta\downarrow0$. In our case take $f=2x^\top y-2\rho\|x\|\|y\|$. The [regular zero construction](order-law.md) gives the required paths for $m\ge2$. A nonparallel direction has a tangent with nonzero dot against the gradient and one can normalize a step along that tangent. For $m=1$ the theorem follows directly by comparing the two possible labels before any observation.

Choose an integer $L\ge1$. Use two **finite** collections of offsets.

* For a good input take $d_1,\ldots,d_{m-1}$ independently uniform in $\{0,\ldots,L-1\}$ and $d_m=1/2-\sum_{i<m}d_i$.
* For a bad input take the first $m-1$ independently uniform in $\{-1,0,\ldots,L-1\}$ and $d_m=-1/2-\sum_{i<m}d_i$.

Choose one sufficiently small positive $\delta$ for all these inputs. They have the declared strict signs. For any good offset vector, decreasing **any one** coordinate by one gives a legal bad offset vector. All other rows remain exactly unchanged.

Freeze the coins. On each good input approved before the last row, choose the smallest omitted ID and decrease that coordinate. The bad input has the identical stopped transcript. The map is injective on those good inputs, since the transcript tells which coordinate to increase to recover the original offsets. Thus for the two uniform laws,
$$
  \Pr_G(\text{approve early})\ \le\
  (1+1/L)^{m-1}\Pr_B(\text{approve early}) .
$$
This persists on averaging over the coins. A rule with soundness $\alpha$ therefore has infimum early approval on the strict passes at most $\alpha$, by taking $L$ arbitrarily large. If it must approve with probability at least $\beta$, the missing mass must use all $m$ probes in the worst case. This proves both lower bounds.

For example with three rows, the good offsets $(1,0,-1/2)$ become $(1,-1,-1/2)$ on omitting row two. The decision path through rows one and three is identical even if row three determined the choice of row one. Distinct omitted IDs cannot cause collisions at one bad input with fixed coins.

## Implications and limits

In the [measured replay](common.txt) 645 of the remaining 648 requests admit strict completions of both signs with all changed rows fixed. The theorem applies to each of these 645 uncertainty classes separately under the supplied-list contract. All 645 use the same target $4/5$. Every policy with a 5% false-assurance allowance that promises approval on every strict pass must have worst-case probability at least 95% of finishing **all** remaining active rows in each such class. The other three already have a determined answer. A deterministic early certificate can still be very effective on the particular measured inputs. The worst completions are not claimed to occur at the checkpoint.

This proof uses arbitrarily close approaches to a decision boundary. The limiting coin guarantee need not apply with minimum angle separation, finite precision, or a law on the gradients. Directional assumptions used only to optimize **expected stopping cost under a law** are different from restricting the support for soundness. A charged norm of a sum also changes the access model. For instance when $a=b$, measuring $\|a+\sum_i\ell_i v_i\|^2$ gives the answer directly. Computing that aggregate may still touch every row.

[Finite check](no_early.py) · [Transcript](no-early.txt). Run `python3.11 -B artifacts/tc-followup/information/no_early.py` from the checkout root. It verifies the transcript injection for all adaptive deterministic trees on a small instance by branching through all possible next IDs. It also checks a regular spherical realization. The continuous theorem uses the argument above.
