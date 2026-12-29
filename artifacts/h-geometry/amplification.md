# A near-linear selector would give exact integer matrix products in probes

[HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) asks only for a shared mask at a peak threshold. There is a necessary consequence even if we give the selector a **single zero-one input**, an explicit outer Walsh factor and a known column partition.

**Result.** If deterministic selection in that special case, uniformly over the repeated supports below, takes $\widetilde O(d)$ scalar sign probes counting all setup, then on *any* supplied order-$t$ sign Hadamard $A$, one can compute $Av$ **exactly** for any given polynomially bounded integer vector $v$ in $\widetilde O(t)$ deterministic scalar probes. A power-of-two-only hypothesis gives the corresponding conclusion for power-of-two $t$. This is a decision-tree statement with unrestricted computation between probes. The proof does not transfer near-linear **time**.

The [square-grid range argument](ranges.md) exploits simultaneous consistency with independent inner changes. Here we increase the number of inner tables until integer spacing forces exact agreement on most of them. The inputs can have zeros. This avoids the special case in which a signed copy of one known Hadamard row has a completely predictable transform.

## The direct sum

For an integer $t\ge1$ admitting a Hadamard let $\ell=\lceil\log_2(2t)\rceil$, let $B$ be the least power of two at least $128t^3\ell$, and put $d=Bt$. Use the known split
$$
 H[(a,y),(b,j)]=W_B[a,b] A_b[y,j]
$$
with $B$ arbitrary independent order-$t$ sign Hadamards $A_b$. By summing over $a$ for different blocks and over $y$ within a block, $H$ is a raw Hadamard. Each physical probe reveals one inner sign. Fix a subset $S$ of the $t$ coordinates. The bank has one vector $x_{b,j}=1_{j\in S}$. Let $Q$ be the selector's worst-case probe count in this family for that input. Write $\lambda=\sqrt{2\ln(4d)}$.

Define a one-table task at order $t$. On input $A$, return **some** $u$ with $u_j\in\{\pm1\}$ on $S$ and zero elsewhere, together with the exact integer vector $Au$. Let $q(S)$ be its optimal deterministic worst-case probe count. Then
$$
 Q\ \ge\ (B-t\lambda\sqrt{B|S|})q(S)\ \ge\ \tfrac12 B q(S). \tag{1}
$$
For the second inequality use $B<256t^3\ell$, so $\lambda^2\le 2\ln(1024t^4\ell)\le 32\ell$. Thus $4\lambda^2 t^2 |S|\le B$.

To prove the first inequality, on a nonempty candidate family $\mathcal C$ of inner tables use the minimum remaining decision-tree depth for the one-table task. This depth is zero exactly when some allowed $u$ has $Au$ identical throughout $\mathcal C$. For any requested entry there is a nonempty answer branch reducing the depth by at most one, since a query followed by optimal subtrees is one possible strategy. Apply this adversary separately in each block, translating the reply by the known outer sign. If a block has received fewer than $q(S)$ probes its remaining depth is positive. The compatible tables remain a Cartesian product, even after adaptive queries.

At a leaf take the returned signs on $S$ in each block as $u_b$, zero off $S$. For a row $y$ let $R_b(y)$ be the largest minus smallest possible value of $(A_bu_b)_y$ over the surviving tables in that block. In the physical row $(0,y)$ both endpoints of the sum are attained by independent choices. Correctness on every completion gives
$$
 \sum_b R_b(y)\le2\lambda\sqrt{B|S|}.
$$
All values have parity $|S|\bmod 2$. Each block still at positive depth has **some** $y$ with $R_b(y)\ge2$, since its particular $u_b$ cannot have a fixed product. Summing over $y$, at most $t\lambda\sqrt{B|S|}$ blocks can be at positive depth. All other blocks have been charged at least $q(S)$ probes. This proves (1). The adversary argument yields a bound on the one-table decision-tree optimum. It does not identify a cheap specific block of a simulation on a given $A$.

## Removing the selector's signs

Let $q=\max_S q(S)$. Start with a subset $S_0$ and iterate one-table tasks on the **same** unknown $A$. At step $i$, obtain $u_i$ and $z_i=Au_i$ on $S_i$ and set $S_{i+1}=\{j:u_i(j)=-1\}$. The exact identity
$$
 1_{S_i}=u_i+2\,1_{S_{i+1}}
$$
implies, for $k=\lceil\log_2(2t+1)\rceil$,
$$
 A1_{S_0}\equiv \sum_{i=0}^{k-1}2^i z_i\pmod {2^k}
$$
coordinatewise. Every true answer lies in $[-t,t]$, which contains at most one integer in the required residue class. The identity works even if the selected support **never shrinks**. Thus $kq$ probes suffice. For example, at $t=4$ a policy returning all negative signs each time gives $-15A1_{S_0}$ after four steps, exactly the required residue modulo sixteen. The displayed congruence after three steps has modulus eight. That residue alone cannot distinguish $4$ and $-4$ for full support and a constant row. One can also exploit the known parity of the residual if saving the last call matters.

For general integer vectors the same idea works in one sequence. Take $v_0=v$ with $\max_j |v_j|\le U$ for a positive integer $U$. At step $i$ use $S_i=\{j:v_i(j)\text{ is odd}\}$ and put $v_{i+1}=(v_i-u_i)/2$. These vectors are integral even for negative inputs. After $k=\lceil\log_2(2tU+1)\rceil$ steps,
$$
 Av=\sum_{i<k} 2^i z_i+2^k Av_k .
$$
The coordinate bound $tU$ gives exact recovery from the sum modulo $2^k$. If $Q_*$ denotes the maximum of $Q$ over all supports at this width, the resulting bound is
$$
 2\lceil\log_2(2tU+1)\rceil\,Q_*/B
$$
probes. Since $d=O(t^4\log(2t))$, a near-linear selector implies the stated near-linear probe bound. One can in principle find optimal one-table trees by finite exhaustive search. The same result holds for $A^\top$ by swapping probe indices. For the binary table of negative entries the exact subset product is $(|S|\mathbf 1-A1_S)/2$, which also determines its parity.

## What would settle the probe question negatively?

It suffices to prove a super-near-linear worst-case decision-tree lower bound for even one subset sum task $A1_S$ on supplied Hadamards, or for exact products with polynomially bounded integers. For instance an $\Omega(t^{1+\delta})$ bound for fixed $\delta>0$ on an infinite sequence would imply $\Omega(d^{1+\delta/4}/\mathrm{polylog}(d))$ selection probes on the corresponding widths. The full promise matters. [Systematic matrix–vector lower bounds for general binary matrices](https://arxiv.org/abs/1711.04467) do not imply this restricted statement.

The empty support costs zero. At full support, a single one-table task is easy by copying one row of $A$ with $t$ reads. Its response is concentrated on that row by orthogonality. The recursion can then ask for different supports. Restricting the selector hypothesis to a single all-ones vector would lose that freedom.

The distinction from the [circuit selector](../kh-sprint-2026-12-19/h1/circuit.md) runs in both directions. That sufficient condition charges computation and applies a transpose to extremely large exact values. Here the inputs to the product have logarithmic bit length per entry and the conclusion charges probes alone. Treating the two conditions as equivalent would skip both issues.
