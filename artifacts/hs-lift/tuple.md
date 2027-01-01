# How many signings can force different complete replies?

Fix a normalized sign Hadamard $H_0$ of order $d$. Consider the same [promised flat packet trial](marginals.md#the-physical-request) on the tables $H_0\operatorname{diag}(s)$ for different column signs $s$. The signs may include a common public input signing. Work at a bin promised throughout, for example the bin containing $2\mu$. Write
$$
            b=\beta\sqrt d,\quad G=\max(1,|f|),\quad
            a^2=s_0/(MW_N),\quad k=G^2 d a^2 .
$$
Here $d/k$ tends to infinity, is at most polylogarithmic, and is at least $W_N/25$. Each table separately may choose its own witness and its own $\lfloor N^{3/4}\rfloor$ additional wrong bits, or any number with a fixed power saving.

**The minimum number of signings with no common full reply is**
$$
                         \Theta(\ln(ed/k))=\Theta(\ln\ln d).
$$
More precisely every collection with $2^{t-1}\lceil k\rceil\le d$ has a common error-free reply. For $t\ge C\ln(ed/k)$ independent uniform signings the probability that they admit a common reply is at most $\exp(-c t k)$, for absolute $C,c>0$ and sufficiently large $d$.

The scale here concerns simultaneous compatibility of full words. It is separate from the [round bound](../hs-flags/rounds.md) and the question of how many Paley labels to read. The result says neither that a binary test identifies a pair of tables nor that any number of flag calls produces an HS selector.

## Why a few tables always fit

Partition columns according to the $t-1$ signs relative to the first table. Some class has at least $\lceil k\rceil$ positions. On those positions all tables agree up to a global reversal per table. The [short support construction](information.md#matching-probe-bounds) therefore gives one boxed witness input and identical magnitudes on the test registers. All public bits can agree. Clear the tiny internals. For example at $d=16$ and a support demand of four sites the four relative-sign classes for three tables always leave enough sites. This illustrates the partition only.

## A uniform test against many random signings

In this section let $k\to\infty$, $k\le d$ and fix a constant $C_0\ge1$. Take $t$ even and draw independent fair signs $S_{lj}$, $1\le l\le t$, $1\le j\le d$. Write $A=\sqrt d H_0$. Consider the real unit vectors $u$ with $\|u\|_\infty\le C_0/\sqrt k$, and responses
$$
                      Y_{li}(u)=\sum_j A_{ij}u_j S_{lj}.
$$
Fix a smooth nonnegative function $g$ on $\mathbb R^2$, bounded by one with bounded derivatives through order three, supported in
$$
                  \{|x|>1,\quad |y|<1/256\}
$$
with mean $\mu_0>0$ on two independent standard normals. For example use a product of smooth bumps on subintervals. Put
$$
       F_S(u)=\frac2{td}\sum_{l=1}^{t/2}\sum_{i=1}^d
                         g(Y_{2l-1,i}(u),Y_{2l,i}(u)).
$$

**Lemma.** For $t\ge C\ln(ed/k)$, except with probability at most $\exp(-c t k)$, every such $u$ has $F_S(u)>\mu_0/4$. Constants may depend on $C_0,g$. No independence of rows of a transformed vector is assumed.

The direction can be chosen **after seeing every signing**. A fine net in dimension $d$ can cost too much for a vector concentrating on few coordinates. Instead reveal a compressed description of the vector from larger to smaller entries. Biasing many signs before their column is revealed costs information. The expenditure is weighted by how much the column matters.

### A predictable ordering

Let $\mathcal B$ be the event of failure and $P>0$ its probability, the zero case being trivial. Use the law conditioned on $\mathcal B$ and choose a failing $u$ for each realized table of signs. This is a finite sample space. Replace $u$ by a normalized integer vector $w=z/\|z\|$ with $z_j$ obtained by rounding $\sqrt d\,u_j/\delta$ to the nearest integer, for a sufficiently small fixed $\delta>0$. Then
$$
 \|u-w\|\le 2\delta,\quad \|w\|_\infty\le C_1/\sqrt{k},\quad
                         \|z\|^2\le C_2 d.
$$
By the Lipschitz bound on $g$, averaging and orthogonality, $|F_S(u)-F_S(w)|\le\sqrt2\,\operatorname{Lip}(g)\|u-w\|$. We may assume $F_S(w)\le\mu_0/3$.

Reveal the integer $\|z\|^2$ first. Then give the positions $j_r$ and integers $z_{j_r}$ in decreasing order of absolute value, breaking ties by index. After giving each position and integer, expose the $t$ signs in that column in order. Thus $w_{j_r}$ and the index are known before these signs are exposed. This is a sequence of disclosures of a joint law. The next description entry can itself depend statistically on all the hidden signs.

For any $h\ge1$ the number of possible description prefixes of length $h$ (including the initial norm but **excluding** signs) is at most
$$
                       \exp(C_3 h\ln(ed/h)).
$$
Indeed the selected subset costs at most $\binom dh$ possibilities since the values fix the ordering. The integer values on those sites have squared sum at most $C_2 d$. For instance bound their count by $e^{C_2 h}(\sum_{z\in\mathbb Z}e^{-h z^2/d})^h\le (C_4\sqrt{d/h})^h$ by the integral of the decreasing Gaussian on the positive half-line. Include the $O(d)$ initial norm choices. All constants here can depend on the fixed rounding precision.

### Weighted cost of predicting signs

Let $m_{rl}$ be the conditional mean of $S_{l,j_r}$ just before it is exposed in this process under the failure law. It is a fixed function of the description so far and all earlier signs in this order. Define the function arbitrarily in $[-1,1]$ for histories having probability zero.

For a **fixed** description prefix of length $h$, evaluate those prediction functions using independent uniform signs, following the order specified in the prefix even if this is not the description selected by the resulting table. Then
$$
         \mathbb E\exp\left(\sum_{r\le h,l}
                      (m_{rl} S_{l,j_r}-m_{rl}^2/2)\right)\le1
$$
by successive conditioning and $\cosh z\le e^{z^2/2}$. By a union bound over all prefixes and lengths, the nonnegative random variable
$$
 Z=\max_{h,\text{ prefixes}}\left(
        \sum_{r\le h,l}(m_{rl} S_{l,j_r}-m_{rl}^2/2)
                   -(C_3+2)h\ln(ed/h)\right)_+
$$
has $\Pr(Z>x)\le e^{-x}$ for $x\ge0$. Hence under the law conditioned on $\mathcal B$, $\mathbb E_{\mathcal B} Z\le1+\ln(1/P)$.

For the actual description put $p_r=w_{j_r}^2$ and $p_{d+1}=0$. These weights are decreasing and sum to one. Summing the prefix bounds with multipliers $p_h-p_{h+1}$ and taking conditional expectation gives
$$
 \begin{aligned}
 \tfrac12\mathbb E_{\mathcal B}\sum_{r,l}p_r m_{rl}^2
 &\le (C_3+2)\mathbb E_{\mathcal B}
           \sum_h (p_h-p_{h+1})h\ln(ed/h)+
                (C_1^2/k)(1+\ln(1/P))\\
 &\le C_5\left(\ln(ed/k)+\frac{\ln(1/P)}k\right).                \tag{1}
 \end{aligned}
$$
For the left side use predictability of $p_r$ and $m_{rl}$ at exposure. For the second step, $h(p_h-p_{h+1})$ is a probability vector whose average of $1/h$ is $p_1\le C_1^2/k$. Apply concavity of the logarithm.

### A coupling and a normal comparison

Generate the disclosures under the failure law sequentially by their conditional probabilities. Use separate randomness for the description entries. Generate each sign from a fresh uniform number by thresholding at $(1+m_{rl})/2$. Also threshold that number at $1/2$ to give $\widetilde S_{l,j_r}$. The conditional mismatch probability is $|m_{rl}|/2$. Crucially, at the start of each column the fresh fair signs in that column are independent given the past including the current coefficient and index. They need not be independent of **future** coefficients.

Using orthogonality separately on every signing, we have
$$
 \begin{aligned}
 \mathbb E_{\mathcal B}\frac1{td}\sum_{l,i}
             |Y_{li}(w)-\widetilde Y_{li}(w)|^2
   &=\frac{2}{t}\mathbb E_{\mathcal B}\sum_{r,l}p_r|m_{rl}|\\
   &\le2\left(\frac1t\mathbb E_{\mathcal B}
                                      \sum_{r,l}p_r m_{rl}^2\right)^{1/2}.
 \end{aligned}
$$
Here $\widetilde Y$ uses $\widetilde S$. By (1), the Lipschitz estimate and Cauchy–Schwarz the difference in expected test averages is at most
$$
           C_6\left(\frac{\ln(ed/k)}t+\frac{\ln(1/P)}{tk}\right)^{1/4}.
                                                                    \tag{2}
$$

For each tested pair and fixed row the fresh two-dimensional sum has increments $A_{ij_r} w_{j_r}(\epsilon_1,\epsilon_2)$ with conditionally independent fair signs. Its expected test value is $\mu_0+O(k^{-1/2})$. To see this, at current sum $y$ and remaining variance $v$ track
$$
                   \mathbb E_{Z'} g(y+\sqrt v Z')
$$
for a standard normal two-vector $Z'$. At step $r$ replace $v$ by $v-p_r$ and add the increment. A normal increment with covariance $p_r I$ would preserve the tracked value in conditional expectation. The actual increment agrees through second moments, so the expected change is $O(p_r^{3/2})$ by Taylor's theorem with uniformly bounded third derivatives, including at zero remaining variance. The sum is $O(k^{-1/2})$ since $\sum p_r=1$ and $\max p_r\le C_1^2/k$. The initial and final values give the assertion.

Thus $\mathbb E_{\mathcal B}F_{\widetilde S}(w)=\mu_0+o(1)$ whereas $F_S(w)\le\mu_0/3$. Taking $C$ sufficiently large and $c$ sufficiently small, (2) precludes $P>\exp(-ctk)$ at large $k$. This proves the lemma.

## Applying the test to one word

If a full reply is shared by all $t$ tables, fix one witnessing $v$ and put $\sigma=\|v\|/\sqrt d$, $u=v/\|v\|$. By [direction agreement](ratios.md#a-proof-by-comparing-two-witnesses), $\sigma=\Omega(a)$, $\|u\|_\infty=O(1/\sqrt k)$, and the witnesses for the tables can be written
$$
                       v_l=c_l v+e_l,\qquad
   1/5\le |c_l|\le4,\qquad \|e_l\|=O(\sqrt d/R).
$$
Use a test bit at the common halving depth with threshold $2^j\tau\in[b\sigma/32,b\sigma/16]$. For each signing, except on $o(d)$ rows, the bit is honest and the normalized image of $e_l$ under that table has magnitude at most $\sigma/128$. This follows by orthogonality and the error count, uniformly in $l$.

If $g$ is nonzero on a given pair and row, the first test magnitude before halving is at least $b\sigma(1/5-1/128)>b\sigma/8$, and the second at most $b\sigma(4/256+1/128)<b\sigma/32$, outside the exceptional rows. This forces opposite bits. Hence $F_S(u)=o(1)$, a failure of the lemma. For odd $t$ discard the last signing and adjust constants.

The obstruction uses both the common scale and edge observations and the common output magnitudes. In particular the $t$ separate test signs are never observed. The proof does not give a fast decoder to separate large families or require that a fixed pair ever become distinguishable.
