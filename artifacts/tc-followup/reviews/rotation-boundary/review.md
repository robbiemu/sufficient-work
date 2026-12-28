# Three rotation boundaries

This internal Codex check supports the three additional claims in the
[rotation review](../rotation/review.md) at the [pinned revision](inputs.sha256).
The [model](../../lattices/rotation.md) uses joint linear maps, independent
continuous subtractive dithers, a fixed header and no wrap. The check covers
the synthetic boundaries only. It supplies no outside-author review.

## Fixed inner signs

In the diagonal singular frame the ridge filter has norm at most $1/2$ and
at most $\min(m,64)$ active rows. Any signed normalized Hadamard therefore
bounds each input entry by $gc/(2\sqrt p)$ with $g^2=\min(m,64)/64$.
The box needs $(gc/\sigma)^2\le 3\cdot255^2/8$. At $m\le19$,
$g^2<v$ and the second test of (21) suffices. At $20\le m\le38$, $u=1$
and the first test bounds the left side by $(m+675)^2/m$, largest at 20.
For $m\ge39$, $P=pu=\min(m/12,347l(m)/1500)$ is nondecreasing.
Both branches give $c/\sigma\le8+450/P(39)$. The [exact checks](check.py)
verify both numerical margins. This permits fixed inner signs for the
physical box. The stronger normalized bound of $\sqrt v$ is separate.

## Fixed outer signs

For a mixed signal covariance $(E/a)\Pi$ on a rank-$a$ orthogonal projector,
write $S=MM^\top$ and $s=\operatorname{tr}(\Pi S)/a$. Completing the input
square gives a lower bound on the priced loss of
$$
 64\sigma^2+\sigma^2\operatorname{tr} S+
 (E/a)\operatorname{tr}(\Pi(I+S)^{-1})
 \ \ge\ 64\sigma^2+a\sigma^2s+E/(1+s).
$$
For each unit vector $x$ in an orthonormal basis of the range of $\Pi$,
Cauchy–Schwarz gives $x^\top(I+S)^{-1}x\ge1/(1+x^\top Sx)$.
Average and apply convexity. Equality holds with $S=s\Pi$ and ridge inputs.

For $m=896$, take $A=\epsilon$ and both batches $82e_1^\top$ after fixing
the output signs $\epsilon$. Here $a=1$, $E=896\cdot82^2$ and the adjacent
steps $383/256,384/256$ straddle the test. Word 32896 gives $\sigma^2=448$.
The DC row has squared length $ps$, so $s\le3600/p<114$. The lower bound
decreases strictly up to $s_*=82\sqrt2-1\in(114,115)$. This proves a
strict gap even for the infimum.

Multiplying the signs by repeated $+++-$ gives normalized DC and half-frequency
coefficients $1/2,-1/2$. Summing over every fourth position with ratio
$\exp(4\pi\mathrm{i}j/m)$ gives zero at all remaining even frequencies. For odd
$j$ the normalized magnitude is at most
$2\sqrt2/(m|\sin(2\pi j/m)|)\le\sqrt2/3<1/2$ by the chord on $[0,\pi/6]$.
At $s_*$ each weight row thus has squared norm below $115p/4<3600$.
The Hadamard divides its energy equally among 64 entries. The first argument
also bounds the inputs. This obstruction concerns one pattern
chosen before the data. The optimal menu size remains open.

## Same spectra at the quarter threshold

For the two coordinate blocks at $m=144$, all $63\le N\le64$ pass at word
zero, with $E=N^2\sigma^2$. At equal price the rank above is 64 for
disjoint blocks and 32 for coincident ones. Set $s=N/\sqrt a-1$.
Taking one column of $M$ per active coordinate with length $\sqrt s$
and padding with zeros gives equal losses and attains the average lower
bound. All-positive outer signs suffice without inner mixing. The DCT
bounds squared weight entries by $s/6<11/6$, and input magnitudes are
at most $Nd/(2\sqrt{12})$. The coordinate embedding realizes these common
maps directly.

The exact minimum of the larger relative loss is therefore $16/N$ or
$(32+8\sqrt2 N)/N^2$, respectively. The latter stays below a quarter.
Individual task spectra and row and column maxima agree across examples.
For disjoint blocks, dyadic values of $N$ approaching 64 from below exclude
every smaller uniform constant in (23) under this contract.

## Replay

From the repository root in zsh with Python 3.11.15, the synthetic replay
matched the final three lines and the rational checks passed.

~~~sh
set -o pipefail
R=artifacts/tc-followup/reviews/rotation
B=artifacts/tc-followup/reviews/rotation-boundary
shasum -a 256 -c "$B/inputs.sha256"
python3.11 -B -c 'import runpy, sys
runpy.run_path(sys.argv[1])["boundaries"]()' "$R/check.py" | diff - <(tail -n 3 "$R/check.txt")
python3.11 -B "$B/check.py"
(cd "$B" && shasum -a 256 -c SHA256SUMS)
~~~
