# At the normalized sparse budget one can force a near-mean direction

This extends [the repeated private tests](mixer.md). All its notation and probe conventions apply. Assume sharp deterministic HS in near-linear scalar probes just for **one normalized indicator input** of any prescribed support at every sufficiently large dyadic order. The needed densities are at least inverse-polylogarithmic. This hypothesis follows from HS. The normalization is important here.

Fix dyadic fractions $a,r\in(0,1]$ and any fixed $\eta>0$. In an arbitrary raw order-$n$ sign Hadamard $A$ prescribe any $an$ columns $J$ and any $rn$ rows $R$. In $\widetilde O(n)$ deterministic scalar probes one can then return $u$, zero off $J$, **odd integer** on $J$, with
$$
      \|u\|_\infty\le (\log_2 n)^C,\qquad an\le\|u\|^2\le H_* an,
      \qquad \frac{\|1_R A u\|^2}{n\|u\|^2}\le (1+\eta)r.             \tag{A}
$$
The constants can depend on the fixed parameters. Likewise one may require the exact product, by the [bounded-product implication](../hs-safe/align.md) at full width.

One can replace the single test by the average of **any fixed number** of independent raw tables $A_i$ on one common word supported on the same set $J$. The proof below permits bounded nonnegative row weights in each response when their joint mean is bounded below by a fixed constant. The conclusion uses $(1+\eta)$ times their actual joint mean. This includes one arbitrary balanced relative diagonal $D$ and tests on $A$ and $AD$ with unrelated weights. The proof uses no identification or row-copy requirement on the selector. It does not give inverse-logarithmic tolerance, unit letters, a coordinate cap on every transformed word, or a separation from products alone.

## A fixed-factor version with no loss for the input density

First prove (A) with $16r$ in place of $(1+\eta)r$, independently of how small the constant $a$ is. When $16r\ge1$ any sign word works. Otherwise use the construction of [the dense pair](mixer.md) at $k=\lceil\log_2\log_2 n\rceil$, making the following changes.

* Every private step has order $n$ and is a fresh independent arbitrary order-$n$ raw sign Hadamard in each line. The live subset of the private input axis is $J$, and the marked labels are $R$. In (1) and the rounding argument replace the length of the live word by $an$ and use $f(x)=\|1_R A x\|^2/(n\|x\|^2)$. For each private call the word is extended by zero to the whole input axis.
* Use a single order-$N$ table with no outer replication or public padding. The live input set has size $\alpha N$, $\alpha=a^k c^{2(k-1)}$. Run HS on its indicator divided by $\sqrt{\alpha N}$. For the raw sign word there, extended by zero, the normalized transform has maximum magnitude at most $\lambda\sqrt\alpha$, $\lambda^2=2\ln(4N)$. Hence $E_k\le\lambda^2 r^k E_0$ with $E_0=\alpha N$. The input density cancels.
* Use $\xi=16r$ and $\theta=8r$. In place of $\beta,\delta$ take $\beta=\xi/10^5$, $\delta=\beta/10^3$. For (9) use $an$ in the slot count. The number of live lines is at least $\alpha N r^k/(an)$. In the mass argument omit lines with less than $E/(100m_j)$ energy, tails larger than $\beta\|x\|^2$, and at most $m_j/(100 U)$ finished lines, leaving over $0.95 E$. Otherwise charge the finished lines. Round with $s=10^3/\sqrt\xi$. The relative Euclidean error in the normalized vector is at most $\sqrt\beta+1/s<\sqrt\xi/100$. An unfinished line therefore permits $f(x)>(0.98)^2\xi$ by the same contraction argument, since the normalized rounded vector has norm at least $0.99$. Allow $10s\sqrt U+1$ in the height bound.

If no step incurs the charge, $E_k\ge (8r)^k E_0>\lambda^2 r^k E_0$ eventually, since $\lambda^2=O((\log n)^2)$ and $8^k\ge(\log_2 n)^3$. The same depth calculation proves the fixed-factor version. Its word height exponent and norm constant depend only on $a,r$. In particular this is a necessary statement on arbitrary raw tables of the new order, so it can now be applied to a second constructed table.

## Use a fixed number of steps a second time

For $r=1$ the energy inequality is automatic on any signed indicator. Otherwise assume $(1+\eta)r<1$ and $\eta\le1$ by reducing $\eta$ if necessary. Set
$$
   t=(1+\eta/3)r,\qquad e=\eta r/100,\qquad
   \beta=e^2/16,\qquad \delta=e\beta/100 .
$$
Choose a fixed positive integer $h$ with $(1+\eta/3)^h>16$. Construct $h$ private steps of the same form as in the fixed-factor argument, with a full mixer after each of the first $h-1$. Use $c$ from (2) for this new $\delta$. Write $N'$ for the resulting order, $a'=a^h c^{2(h-1)}$ for its live input fraction, and $r'=r^h$ for its final active output fraction. Both fractions are constants fixed **before** choosing any mixer sizes.

Apply the fixed-factor result to this table, the live columns and the active outputs. Put $M=\log_2 n$. Its returned integer input on the live sites has absolute values between one and $K_0=M^{C_2}$ for some fixed $C_2$, since $\log N'=O_h(M)$ with the choices below. In particular if $E_0$ is its actual initial squared norm, $E_0\ge a'N'$. The final mass satisfies
$$
                            E_h\le16r^h E_0<t^h E_0.                   \tag{B}
$$
Unlike the first construction, the word chosen by this outer solver need not have equal magnitudes. The following accounting covers that change.

Let $C_1$ be a sufficient height exponent in the fixed-factor result for $a',r'$, and fix $C_2=2C_1+2$. Use dyadic $Q$ just above $M^{20+6C_2}$ and $L=p Q$ at old prefix order $p$. Thus $\log N'=O_h(M)$ for large $n$, as asserted. Set
$$
             \epsilon=\delta c^2 t^h/(4 K_0^2 K_Q^2).
$$
The sizes suffice for (3), since $\ln p=O_h(M)$, $K_Q=O((\ln M)^3)$ and $t,h$ are fixed. There is no circular choice of exponents.

Before each mixer $H_0$ in its proof may be taken to be an upper bound on the old squared norm at every live $l,q$. Use $K_0^2$ times the number of live inputs of that old prefix, uniform across suffixes, by orthogonality. The sum over suffixes of $c^2 LQ H_0$ is now $K_0^2 a'N'\le K_0^2 E_0$. While the inductive mass bound $E\ge t^h E_0$ holds, (4) and (5) therefore give (9), using $an$ in place of the live line length and
$$
                      U=K_0^2(1+2 t^{-h} K_Q^2\max_L K_L^2).
$$
At the first step this holds by the initial height bound and the lower bound on $E_0$.

Run the independent remaining-depth adversaries for (A), keeping each scalar sign used to implement a probe of the larger table. At a leaf with input chosen, again complete the levels in increasing order. Omit lines of energy below $e E/m_j$, lines with tail exceeding $\beta\|x\|^2$, and finished lines if their count is below $e m_j/(2U)$. These omit at most $(e+4\delta/\beta+e/(2(1-\beta)))E<2eE$. Otherwise the finished lines give a charge. On each remaining line delete its tail and round as before with $s=4/e$. The Euclidean error relative to a unit input is at most $\sqrt\beta+1/s\le e$. The height bound $s\sqrt{U/e}+1$ is polynomial in $M$, and the mean square is at most $(s+1)^2$. Fix the constants of (A) accordingly.

For each unfinished line some surviving private table now has
$$
  \sqrt{f(x)}>\sqrt{(1+\eta)r}(1-e)-e
                         \ge\sqrt{(1+\eta)r}-2e.
$$
Squaring costs at most $4e$, so the retained active mass fraction exceeds $(1-2e)((1+\eta)r-4e)>t$. Proceeding this way contradicts (B). Some step must have had $\Omega(m_j/U)$ finished lines and $m_j\ge a'N' r^h/(an)$. The outer solver costs $\widetilde O(N')$ probes, each using at most $h$ private signs, so its depth pays $\widetilde O(n)$ per such line. This proves (A).

## Several bases and nonuniform weights

For a fixed power of two $b$, use (6) as the table in (A), with $r=0$ denoting the first Walsh **input label** in that formula. Only this label and columns in the prescribed set are live. The marked fraction on the output is the average fraction of selected rows across the $b$ bases. The direction on the live columns has exactly the average normalized energy. Probes cost one private sign.

For any fixed number $b_0$ of tables, take row weights in $[0,1]$ with joint mean $\mu\ge\mu_0>0$ constant as a lower bound. In (6) take a power of two $b\ge b_0$, padding unused copies with zero weights. Repeat all tables equally to allow a fixed power-of-two number $J_0$ of copies of each. Mark a row in $\lceil J_0 w\rceil$ copies for its weight $w$. Choose $1/J_0\le \eta\mu_0/16$ for $\eta\le1$. The fraction of all marked outputs is at most $(b_0/b)(\mu+\eta\mu_0/16)$. Round this fraction **up** to the next point of a fixed dyadic grid of mesh at most $(b_0/b)\eta\mu_0/16$, adding arbitrary extra marked rows. The new fraction belongs to a fixed finite list. Use (A) with tolerance $\eta/4$ there, taking common bounds over this list. The averaged weighted energy for the original $b_0$ tables is at most
$$
                 (1+\eta/4)(\mu+\eta\mu_0/8)\le (1+\eta)\mu.
$$
The selected input fraction $a/(bJ_0)$ is constant. Actual row weights need only be known when specifying this request. This is a probe result with free computation. It applies to the joint choice of a direction against several unknown bases even when none of the bases is promised to have a fast transform.
