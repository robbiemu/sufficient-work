# A fixed half creates diverse values inside the private layers

For $D\to\infty$ set $h=2^D$, $T=2^D h$ and use the [signed permutations on binary layers](matched.md) of order $T$. In a fixed input column group $u$ either **all** $h$ moving labels are active or none are. We specify half the groups. There is no extra public mixing stage here.

On the resulting indicator input, returning any signing and its **exact raw product** costs $\Omega(T(\log T)^2/\log\log T)$ deterministic worst-case scalar probes, counting setup with unrestricted computation. In fact for independent uniform signed permutations in all layers, any strategy using at most a sufficiently small constant times this budget has success probability at most $2^{-\Omega(T\log T)}$. This includes randomized strategies by fixing their coins. A direct sum gives the mask-only comparison in [the main example](matched.md#the-other-inputs-on-exactly-the-same-family).

We combine the [gain from one odd summand](../h-geometry/spread.md#an-entropy-gain-from-one-odd-input) with the [two-draw argument](spine.md). A diverse input to a layer suffices even if almost every value is repeated. Earlier layers can create that diversity themselves.

## Reading the two-draw bound with empirical entropy

Use the notation of [the window proof](spine.md#one-window-of-the-private-transform), with $n=T$ and $m=\log h=D$. Let $p_i$ be the expected average **empirical Shannon entropy** in bits of the exact real values within each line of length $h$ just before layer $i$, under the law conditioned on the short success event $E$. We require positive probability for this conditioning. Write $B=\log(1/P(E))$ as there. For $s=\lceil4\log D\rceil$ and $r=2^s$ the needed version of its (10) is
$$
 \frac{1}{D-s+1}\sum_{i=0}^{D-s} p_i\ \le\
 O\left(s\log(2m)+\frac{s(q+B)}{T(D-s+1)}
                       +\frac{(m+1)q}{rT}+\frac BT\right),               \tag{1}
$$
where $q$ caps the number of queries.

Here are the changes proving (1).

* Each line has dimension of choice $\log(2^h h!)$ bits. Use $K=1+\log(h!)/h$ and $V=TK$ in (2)–(6) of the window proof. Record both the moving label and the sign accumulated up through the first permutation in the window for each matched probe. This changes $m$ to $m+1$ in its (3). The later signed permutations on this one route then determine the label and multiplier for the tail exactly. Thus the product of the conditional tail laws, the cross-entropy bound and the second conditional draw work unchanged.
* Given fixed length-$h$ arrays $X,G$ let $P_*$ now be a signed permutation and consider $P_*X+G$. In (7) add one sign bit for each representative of a frequent value and for each rare position. The overhead is $O(h)$. For a target sum vector the ambiguity is at most $2^h\prod_z k_z!$, where $k_z$ are the multiplicities of the **absolute** values of $X$. Its logarithm is at most $h(1+m-p(|X|))\le h(2+m-p(X))$, where $p$ denotes empirical entropy and discarding the signs loses at most one bit.
* In the first step choose the higher-entropy input line of each pair, then use this ambiguity bound instead of the repeat count. These choices are fixed by the preceding layers and the transcript. Their average entropy is at least the input average. The conditional entropy available from the selected permutations is at least $V/2-2b_w$ as in (8), with $b_w$ the same first-layer loss budget. Subtract the log ambiguity, apply (7) and use $K=m+O(1)$ to get
$$
                         e_1\ge p_i-4b_w/T-O(\log(2m)).
$$
Subsequent steps (9) now lose only another constant per coordinate on top of the previous bound. As before the last differences are zero. Summing over the window and averaging over windows gives (1).

In particular a lower bound $c_0 D$ on the left of (1), for a fixed $c_0>0$, forces either $q=\Omega(TD^2/\log D)$ or $B=\Omega(TD)$.

## Choosing the half before drawing the table

Group the input words $u$ first by their suffix after bit one. Each such pair is a leaf of a binary tree of height $D-1$, merging suffixes in processing order. Mark the root even. An even node has two odd children and an odd node has one odd and one even child. If $a$ leaves are odd, $a$ is even by addition modulo two. In each odd pair activate exactly one input word. Of the $2^{D-1}-a$ even pairs activate both words in exactly half of them and neither in the others. This gives exactly $2^{D-1}$ active words, as required.

Because signs do not affect parity, immediately after step one the lines for each such pair have just its assigned parity, at either output bit. This property continues at every higher node, regardless of the signs, permutations or output prefix. Thus at every merge **after** the first, at least one incoming line consists entirely of odd integers.

## Entropy in the moving labels

Work modulo $M=2^l$ for $l=\lfloor cD\rfloor$, where $c>0$ is a sufficiently small absolute constant chosen below. For each realized line define the symmetric law of a uniformly chosen entry with its sign independently randomized, reduced modulo $M$. Its entropy is at most the empirical entropy of the original values plus one.

Fix an entire input signing. Given the layers so far, take one pair of lines, with symmetric laws $\mu,\nu$. After the next two independent uniform signed permutations, let $\pi$ be their empirical joint law in matching positions, reduced modulo $M$. Put
$$
           J=D_{\rm KL}(\pi\ \|\ \mu\otimes\nu)
$$
in bits. Then
$$
        \mathbb E[2^{hJ}\mid\text{preceding layers}]
            \le (h+1)^{M^2+2M}.                                      \tag{2}
$$
Indeed the permuted first line is a list of independent draws from $\mu$ conditioned on its exact counts of each orbit under negation, and likewise for the second. Given orbit counts, the positions in each orbit are uniform and the two-element orbits have independent fair orientations. For either list the conditioning event has probability at least $(h+1)^{-M}$. Its integer mean counts maximize the multinomial probability, since transferring a unit from an overfull to an underfull class cannot lower it. There are at most $(h+1)^M$ count lists. Before conditioning, any joint type has probability at most $2^{-hJ}$ by the multinomial theorem. Sum over at most $(h+1)^{M^2}$ types.

For either output of the merge let $(A,B')$ be a uniform matched pair from $\pi$ with a common independent sign, also reversing $B'$ for the subtracting output. The two marginals are exactly $\mu,\nu$. The mutual information is at most $J$ by convexity of relative entropy in its first argument, since each of the sign changes preserves the product reference measure. The law of $A+B'$ is exactly the symmetric output law for that output. Crucially, this holds for **each** of the two output lines.

Write $H_i$ for average symmetric entropy before layer $i$, and $J_i$ for the average divergence over its $T/(2h)$ pairs. Fix $\eta=1/8$ and take $\kappa>0$ from the [odd-input entropy lemma](../h-geometry/spread.md#an-entropy-gain-from-one-odd-input). For $i\ge1$ we always have $H_{i+1}\ge H_i-J_i$. When $H_i<(1-2\eta)l$ at least an $\eta$ fraction of input lines have entropy below $(1-\eta)l$ by nonnegativity. At least that fraction of pairs therefore qualifies for the improved estimate
$$
                         H_{i+1}\ge H_i+\eta\kappa-2J_i.               \tag{3}
$$
Here (3) is the average over all pairs, using the basic estimate on the others. This uses the exact odd support on one input, even when the other input is zero.

Choose $c=\min(1/8,\eta\kappa/16)$ and $\varepsilon=c/100$. By conditional independence of the permutations for distinct pairs and iteration of (2),
$$
 \mathbb E\,2^{(T/2)\sum_{i=1}^{D-1}J_i}
 \le 2^{O((DT/h)M^2\log(h+1))}=2^{o(T)} .
$$
Thus except on a set of wirings of probability $2^{-\Omega(TD)}$ we have $\sum_i J_i\le\varepsilon D$ for **all signings**. This uses Markov's inequality and a union over at most $2^T$ choices before any conditioning on probe replies.

For each such signing the threshold $(1-2\eta)l$ is reached by level $\lfloor D/2\rfloor$ for large $D$. Otherwise summing (3) from $i=1$ would already exceed $l$. Thereafter the drop below the threshold is at most $\varepsilon D$. In particular all layers $\lceil D/2\rceil\le i\le D-s$ have average empirical entropy of the unreduced values at least $(1-2\eta)l-\varepsilon D-1\ge cD/2$.

If $B$ is below a sufficiently small multiple of $TD$, the conditional probability of an exceptional wiring on $E$ is still $o(1)$. The signing may now depend on the transcript. The lower bound on the left of (1) follows by averaging over this last range of layers. Equation (1) proves the asserted tradeoff. A tree that sometimes runs long can be truncated before taking its event of short correct returns.

**Small example and boundary.** At $D=3$, take the two children of the root to be odd. Give each one odd and one even leaf. On the two odd leaves activate one of the two words, on one even leaf both and on the other neither. The number of active words is four out of eight. After the first Walsh step, each next pair sees an odd line, and after the second step both lines of each final pair are odd. The asymptotic argument requires many more layers. At full support, the parity after the first step is instead even everywhere. Indeed signing by one complete raw row costs $T$ reads and determines its product exactly by orthogonality. That choice gives peak $T$ in raw units, which fails the flat HS test for large $T$.
