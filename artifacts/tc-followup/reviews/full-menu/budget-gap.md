# Eight bits give a gap in global weighted pricing

In the full coset sender model there is a feasible ceiling at which every global weighted-sum lower bound underestimates the least first loss by at least $10505/186624$. A common random switch between the two sides attains a pair that their independent streams cannot reach. [Reviewed sender contract](../../lattices/menus.md)

Take $A=I_2$, with one column per task and targets $C_1=(4,4)^\top$ and $C_2=(4,-4)^\top$. Give each of the two rows and two columns the same rectangular fine steps $(2/3,2/3)$ and coarse steps $(8/3,2/3)$. Each vector costs two bits for four cosets. Use independent uniform fine-cell dithers throughout.

## Two attainable pairs

Use unsplit centered intervals. Write $w$ for the two active-coordinate weight means, $v_i$ for the active-coordinate input mean, and choose zero for every inactive-coordinate center. Active centers in $[-1,1]$ fit their eroded interval. Each coordinate has variance $s=1/27$. Independence of the noises for these encoders gives

$$
D_i=\|wv_i-C_i\|^2+s\|w\|^2+2s v_i^2+4s^2.
$$

| $w$ | $(v_1,v_2)$ | $D_1$ | $D_2$ |
| --- | --- | --- | --- |
| $(1,1)^\top$ | $(1,0)$ | $18+112/729$ | $32+58/729$ |
| $(1,0)^\top$ | $(1,1)$ | $25+85/729$ | $25+85/729$ |

Their midpoint is $(d_1,d_2)=(15772/729,20848/729)$. The second row meets the ceiling $D_2\le d_2$.

## A bound on every independent pair of senders

The inactive decoded coordinate equals the negative of its own dither and has mean zero for every policy. In the active coordinate the residue modulo $2/3$ is uniform. The largest word of each residue is uniform on $[2/3,4/3]$ and has mean one. Reflection bounds the mean from below by $-1$. These bounds allow every field on one side to depend on every dither and private draw on that side.

Independence across sides now gives $\mathbb E[WV_i]=wv_i$ with $\|w\|_\infty,|v_i|\le1$. Jensen's inequality gives $D_i\ge\|wv_i-C_i\|^2$. A zero $w$ costs at least 32 on both tasks. Otherwise divide $w$ by $\|w\|_\infty$ and multiply each $v_i$ by the same norm, preserving both products in this relaxation. We can move the larger coordinate to the first position and choose its sign positive. Swapping rows preserves $C_1$ and negates $C_2$, which the free sign of $v_2$ absorbs. Thus write $w=(1,t)^\top$, $-1\le t\le1$.

Minimizing the two relaxed losses separately over $|v|\le1$ gives

$$
f_1(t)=\min_v (4-v)^2+(4-tv)^2,\qquad
f_2(t)=\min_v (4-v)^2+(4+tv)^2.
$$

Each minimum has a nonnegative optimizer because $1+t$ and $1-t$ are nonnegative. At every fixed $v\in[0,1]$ the first expression decreases with $t$ and the second increases. At $t_0=7/16$ both optima use $v=1$, since $4(1\pm t_0)>1+t_0^2$. The split at $t_0$ gives

$$
t\le t_0\ \Longrightarrow\ D_1\ge5553/256,\qquad
t\ge t_0\ \Longrightarrow\ D_2\ge7345/256.
$$

The second bound exceeds $d_2$. Thus a policy meeting the midpoint ceiling costs at least $5553/256$ on the first task, exceeding $d_1$ by $10505/186624$. This excludes even the rectangle $D_1\le d_1$, $D_2\le d_2$.

For any $0<\lambda\le1$, the infimum of $\lambda D_1+(1-\lambda)D_2$ is at most the average of its values on the two displayed encoders. At ceiling $d_2$ its implied first-loss lower bound is consequently at most $d_1$. A fair switch shared by both senders would realize the midpoint itself. Conditional pricing with one side fixed, as used in the all-budget theorem, preserves the independence contract. The numerical size of the exact constrained optimum above the proved lower bound remains open in this example. [Exact arithmetic replay](check.py)
