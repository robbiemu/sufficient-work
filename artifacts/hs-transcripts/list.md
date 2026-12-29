# Giving the selector a list and a free final choice

After deterministic adaptive scalar probes, allow a **list of at most $K$ masks**. A different mask can work on each completion, as if someone with free access to the table could make the final choice. On a fixed bank the task at a leaf is
$$
    \min_{|L|\le K}\ \max_{A\in\mathcal C_\tau}\ \min_{s\in L}
             \ \max_{p,i}|\langle A[p,:],u_i\odot s\rangle|\le\Lambda ,
$$
with a nonempty list, unit inputs $u_i$ (or zero), raw sign Hadamards and every setup probe charged. This relaxes the [single-mask objective](../../records/84d75d8b-94f4-457c-8443-2dd70bbeb688.md), including at $\Lambda=\sqrt{2\ln(4md)}$. Computation between probes is unrestricted.

**Results.** Take large dyadic widths. Set $F(x)=\log^2 x/\log\log x$ for large $x$.

* For the normalized indicator of any prescribed half, any fixed $0<\delta<1/2$ and $K\le d^{1/2-\delta}$, even the list costs $\Omega_\delta(d F(d))$ probes at the one-input HS peak. A near-linear list bound on these inputs would imply near-linear deterministic probes for **all** polynomially bounded integer products at dyadic widths. This still holds with polynomial slack on the peak if $K\Lambda\le d^{1/2-\delta}$.
* More generally in [the quantile theorem](levels.md) replace $G$ by $G/K$. Both the lower bound for large $G/K$ and the product implication for $G/K\ge d^\gamma$ and $s=\Omega(d)$ persist. The corresponding change for [unbalanced two-level inputs](single-defect.md) is to require $sR/(K\Lambda)\ge d^\gamma$.
* For polynomially bounded integer inputs a universal polylogarithmic list is equivalent to a single mask up to polylogarithms in probes. There is a [precision qualification](#using-a-short-list) for real inputs.

## Isolating a failure

In the [Walsh direct sum](../h-geometry/amplification.md#the-direct-sum), each fixed inner output $y$ gives a scalar $z_b(y)$ from each block $b$. It depends on the mask and the choice of the inner table. All outer Walsh coefficients are physical outputs. Take any coset $C$ specified by fixing initial bits of $b$. Then
$$
                \left|\sum_{b\in C} z_b(y)\right|
               \le \max_a\left|\sum_b W[a,b]z_b(y)\right| .              \tag{1}
$$
Indeed average the outer outputs over all frequencies supported on the fixed bits, multiplying each by its value on $C$. Character orthogonality leaves just the indicated sum. Thus **no choice in the other cosets can repair** a violation of (1)'s left side at the allowed peak.

Suppose there are $J$ private blocks. Arrange them in the first $J$ outer positions, with public padding elsewhere. At a leaf their survivors are independent. For each listed mask call a private block variable according to a test with this property. Whenever a group of private blocks are variable, the sum over inner rows $y$ of the widths of their individual contributions, summed over the group, is at least $a_*$ times the size of the group. Write $h$ for the number of rows used in this sum. The variable sets can be completely different for different masks.

If
$$
                           J a_*>512 K h\Lambda,                        \tag{2}
$$
then any successful list contains a mask with at least $J/2$ nonvariable blocks. To see this, assume the contrary. Use the least power of two $P\ge J$. Partition the first $P$ positions by high bits into $H$ equal cosets for the least power of two $H\ge8K$. In our applications $P\ge H$. Each coset has at most $2J/H$ private blocks. For every mask at least $H/8$ cosets each contain at least $J/(4H)$ of its variable blocks, by summing the counts.

Assign a different such coset to each mask greedily. For its assigned mask, in some one of the $h$ rows the sum of widths in that coset is at least $J a_*/(4Hh)>2\Lambda$. Widths add since the surviving tables in different blocks can be chosen independently. Public contributions are fixed and do not affect this calculation. Some choice in this coset therefore gives an absolute sum exceeding $\Lambda$. Make the choices in the disjoint cosets simultaneously. By (1) the resulting single completion defeats every listed mask. This proves the assertion, using $P\ge H$ in addition to (2).

For example with four outer blocks the averages of the all-plus output and the $(+,+,-,-)$ output, taking first their sum and then their difference and dividing by two, isolate the first pair and the last pair. A bad pair for mask one and a disjoint bad pair for mask two therefore suffice to defeat the list of two, even when their offending physical rows differ.

## A fixed real input

Use the [paired groups and integer replacements](levels.md#independent-blocks-under-the-same-physical-input) with
$$
                 2^{16}t^3\le G/K,\qquad G=s\xi/\Lambda .
$$
Here $J\ge s/(2t)$, $h=t$ and a variable replacement product contributes $a_*=\xi/(16t)$ or more to the total widths. Thus (2) and $P\ge H$ hold. Some listed mask fixes its exact signed replacement products on at least half these blocks. One can recognize such a mask and extract the products by enumeration in the probe model. There is no requirement that this mask be the one passing on the supplied table.

The [two arguments from fixed products](levels.md#two-uses-of-the-fixed-products) now apply verbatim. With $t=2^{8D}$ largest under the cutoff we obtain $\Omega(s F(G/K))$ deterministic probes. The short-list success event here is that the list covers **all** completions, and has probability at most $2^{-\Omega(s\log(G/K))}$ under the same type of product distribution below a sufficiently small constant times that depth.

For the product implication, at every sufficiently large dyadic $d$ suppose there is a single input with $s=\Omega(d)$ and $G/K\ge d^\gamma$ for fixed $\gamma>0$ on which the list is cheap. For any large dyadic $t$ take the least sufficiently large dyadic $d$ with $d^\gamma\ge 2^{16}t^3$. The independent optimal remaining-depth adversaries on worst supports force at least half of the private tasks to be solved. This supplies one cheap coprime pair for every support at order $t$. Use [modular lifting](levels.md#removing-the-signs-even-when-both-levels-are-odd). For a normalized half input $G/K=\sqrt{d/2}/(K\Lambda)$, polynomially large in the stated range.

For [one exception per public digit](single-defect.md#returning-only-a-mask) use the parameters there, with $\gamma$ now taken from $sR/(K\Lambda)\ge d^\gamma$. Put all $J=L/2$ hard blocks first. Any block at positive remaining depth for the partial reporting task has more than $\zeta W$ variable slices for every signing. Take $h=WT$, $a_*=\zeta W\rho/(8T)$. As $J=\Theta(s/T)$, $\rho\gtrsim R$, $T\le d^{\gamma/4}$ and $\Lambda\ge1$, we have $J a_*/(K h\Lambda)\gtrsim d^\gamma/T^3\to\infty$ and $J/K\to\infty$. The hidden constants can depend on $\gamma$. Thus at least half the hard blocks have zero remaining depth. The same probe charge follows.

## Using a short list

Suppose for all dyadic widths and banks of polynomially bounded integers we can obtain a list of $\mathrm{polylog}(2d)$ masks covering the table at the HS peak using $\widetilde O(md)$ probes. Take the half indicator without normalization as the one-member bank to get the integer product implication above. Now test the list on the supplied table. One exact product per mask per bank member suffices. Choose the first passing mask. All surviving tables agree on every product used to check it, so this certifies the single-mask objective with $\widetilde O(md)$ probes. The converse takes a list of size one. Integer bounds can be any fixed power of $d$. For $m\ge d$ one can read the table.

The same conversion works for a real bank if the list always has a mask on the actual table with slack at least $d^{-C}$ in normalized raw peak, for fixed $C>0$. Round each unit vector to an integer grid of denominator $\lceil 4d^{C+1}\rceil$ before checking. The error in each test is at most $d^{-C}/4$. Accept within $\lambda-d^{-C}/2$, where $\lambda=\sqrt{2\ln(4md)}$. The product premise still follows by applying the list guarantee to a half input. Equivalently one can obtain the list on bounded-integer approximations to the real inputs if the slack guarantee holds on all such integer banks. Use denominator $\lceil 16d^{C+1}\rceil$ for that version. Renormalizing a rounded vector costs at most twice its original Euclidean error in total Euclidean distance and hence at most $d^{-C}/8$ in each raw test.

A sharp list guarantee on real inputs with no extra margin provides no such rounding argument here. Exact bounded-integer products alone do not supply exact products of arbitrary reals by this conversion. All reductions above allow expensive computations and search. The number of masks measures options at the end of the **same** scalar-probe path. Independent paths chosen with advice before probing have different survivor sets and need a separate analysis.
