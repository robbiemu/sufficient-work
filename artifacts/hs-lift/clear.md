# How many individual flags can always be answered clear?

Take the [first flat request](marginals.md#the-physical-request), at any common promised bin. Use $m_0=\max(1,|f|)$, $W=W_N$, and the packet parameters there. No extra errors are needed.

* Every set of $q$ physical positions can be answered clear on every table if $d-q\ge(m_0^2+1)s_0/(2W)$.
* Conversely, for $r\le m_0^2s_0/(100W)$, there are $d-r$ input positions which cannot all be clear on any table at sufficiently large orders.

Thus the shortfall from $d$ of the longest universal all-clear guarantee has order $m_0^2s_0/W$ at each bin. This describes one response rule. It gives no bound on the information available once that rule stops working.

## A vertex after imposing the requested zeros

Use the exact linear assignment for the kernel at free vector zero. Vanishing of the $q$ specified entries is a linear condition on $v$, possibly different on each supplied table. Its solution space has dimension $l\ge d-q$. Within this subspace intersect the boxes
$$
                    \|m_0 v\|_\infty\le1,\qquad \|Ev\|_\infty\le1.
$$
All remaining boxes follow by construction. This bounded polytope has relative interior at zero. At any vertex at least $l$ coordinate bounds are tight, since otherwise there would be a nontrivial feasible direction in both senses. As $\|E\|\le1$,
$$
             l\le m_0^2\|v\|^2+\|Ev\|^2
                 \le (m_0^2+1)\|v\|^2 .
$$
The packet repetitions alone therefore give $2P\|v\|^2\ge P s_0/W$. Answer clear at all the specified entries and fill the other bits legally on this one witness.

An adaptive algorithm can be answered online by always saying clear through this read budget. Even if raw reads interleave, on each final table the set of positions actually requested has a witness. This gives an explicit constant-work answer to an individual read, without producing an entire word. The claim about [common path distributions](rate.md) requires a different argument.

## Where this reply fails

Query one direct packet entry for each of $d-r$ distinct original coordinates. Clearing them requires $|v_j|<2\tau$ there, and the other entries obey $m_0|v_j|\le1$. Thus $\|v\|^2\le r/m_0^2+4d\tau^2$. The [physical length estimate](../hs-flags/first.md#legal-failure-on-every-promised-bin) bounds the squared length of the entire boxed assignment, including the free part, by
$$
             48P\|v\|^2+36M+1 .
$$
For $r\le m_0^2 s_0/(100W)$ this is at most $(48/100+36/1024+o(1))P s_0/W$, by $P\ge1024 W_* M/s_0$, $W\le W_*$ and $d\tau^2=o(s_0/W)$. The last relation uses the [packet scale](../hs-flags/clipping.md). This violates the lower length requirement.
