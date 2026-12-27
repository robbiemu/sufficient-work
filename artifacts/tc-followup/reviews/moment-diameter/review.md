# Internal audit of the bounded moment diameters

I found no material objection to [the diameter result](../../moments/diameter.md) at the revisions in [inputs.sha256](inputs.sha256). I used the one-bit contract and checked the [known-law curve](../../moments/calibration.md#exact-curve-when-the-law-is-known). The adaptive calibration bounds are outside this audit.

## Common law and minimax radius

The book exclusions survive atoms. Missing a first sign costs at least $3/8$ above the floor. A constant second prediction needs at least $17/32$ excess, beyond the $1/2$ that suffices for all beneficial switches. A separate first-private bit misses $R$, and opposite shared orientations pay at least $4\ell^2(1-q)$ in summed excess. Fractional switches within the equal-orientation book cover tied levels. The two conjugate transforms each contract uniform distance, giving equality because the common magnitude law fixes both floors.

For fixed features the sole dependence of expectations on $p$ is linear in $\mu$. A best uniform approximant with positive error has a signed contact combination annihilating $W$ by strict separation. The signs at coincident contacts agree. Thus the total variation is one and each sign has mass $1/2$. Doubling these parts, then taking their equal mixture for $\nu$, realizes the full dual gap with $p\le2q$. The separate construction uses a different mixture and requires unrestricted $p$. At $B=1$ full switching fits. Equality at $4q$ would concentrate both reversal measures at $1$ and make them identical.

Conditional on one marginal and one observed summary vector the radius is half **that set's** diameter. Pointwise midpoints attain it, and any two possible curves give the converse by the triangle inequality. Taking the supremum over data gives $\Delta_s/2$. A known single atom instead gives zero conditional diameter.

## Degree and lower bound

For ordinary moments, $FG^{s-1}$ is the only possible surviving term of degree $2s-1$, and only for even $s$. The low-order witnesses and multiplication by $G^2$ leave no holes. For the mixed list write $h=\sqrt{1+z^2}$. Every surviving term contains $S$ or $F$, giving combined degree at most $2s-1$ in $z,h$. For $s\ge3$, $S$ times magnitude features supplies all $z^j$ through $2s-2$ and $hz^j$ through $2s-3$. The final two terms come from $FG(z^2)^{s-2}$ and $FG(zh)(z^2)^{s-3}$ after taking sign differences. Independence follows since $1+z^2$ is no rational square. Dimension is $4s-1$, dropping to six at $s=2$ where $hz^2$ is missing.

An alternate degree check uses $v=z+h=(u+w)(c+d)$. Every term is Laurent in $v$ through absolute exponent $2s-1$. Reflection replaces $c+d$ by its reciprocal, so the even part of each normalized power is a Chebyshev polynomial in $c$, degree at most $4s-2$ in $y$. Pairing $z_\pm=uc\pm w|d|$ gives the even part of $z|z-u|$ as $uw(2c-1)|d|$, including the required factor of two after substitution.

The shifted Fejér test has mean absolute weight at most one and all frequencies strictly above $8s$. Its positive cosine weights total $N$. Every tested coefficient contributes with the same sign and absolute average greater than $2/(36\pi N^2)$. For $a=1/1024$, the two reciprocal series have geometric tails bounded by $a^{s+1}/(1-a)$ each, and each alternating partial sum lies in $[0,1]$. The correction $8a^{s+1}<1/(144\pi s)$ holds at two and the ratio decreases. This verifies the lower constant. The upper cosine tail telescopes as stated.

## Exact controls and scope

[check.py](check.py) evaluates sign averages directly and solves the row equations on nonuniform grids one node larger than their rank. With unit absolute mass null vector $w$, the residual $\operatorname{sign}(w)(w\cdot f)$ attains the finite-grid error since subtracting it leaves a row-space vector. I minimized weighted squared losses over 108 installations at every candidate multiplier for these laws. Concavity between knots and the second floor beyond the last knot suffice. The seven-node mixed order-two example gave a joint grid diameter of $0.000389543645$. A narrower grid gave a separate gap of $0.249984589$. The grid checks do not certify a continuum optimizer.

Replay from the repository root with Python 3.11.15. Both comparisons were exact.

~~~sh
dir=artifacts/tc-followup/reviews/moment-diameter
shasum -a 256 -c "$dir/inputs.sha256"
(cd "$dir" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$dir/check.py" | diff -u "$dir/check.txt" -
python3.11 -B artifacts/tc-followup/moments/diameter.py | diff -u artifacts/tc-followup/moments/diameter.txt -
~~~

This supports the reuse and observation subproblem of [OP4](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md). It leaves general clipping, correlated rounding, vector and nested-lattice codes open. Exact magnitude observation and order-dependent source pairs matter.
