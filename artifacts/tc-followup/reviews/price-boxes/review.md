# Two prices for fixed selections

26 December 2026 UTC. Internal Codex review of the [plan](../../plans/uncertain.md) and [pinned inputs](inputs.sha256). This carries no outside-author review status.

**Finding.** The [rational per-trial interface](../../probes/price_boxes.py) fixes the [reported failures](../uncertain-block/review.md) involving price ordering, diagnostic overflow and decimal conversion. It rejects the zero-diagonal example. A caller still needs a feasibility witness. The two uncertainty contracts give identical decisions on all 256 archived requests. Both approve 126, miss 10 of 136 good central cases and approve none of 120 bad ones. Each retains every approval of the separately measured remainder test. The full-only box approves 115.

## Why the prices suffice

Use the [support notation](../../probes/support.md) on two supplied 16-of-64 sets. Let $W$ contain the rounded query fits as rows, $M$ the diagonal of switch weights with zeros elsewhere, $T=[I,-W]$ and $J=ss^\top-Kzz^\top$ on candidates. Extend $J$ by zeros for queries when needed. Then

$$D=T^\top(J+KM)T,\qquad L=J-D.$$

Weighted Cauchy gives $M-zz^\top\succeq0$ since $\sum_{z_i\ne0}1/\mu_i\le1$, including identical sets. Hence $D\succeq0$. For any true visible and full Grams $P,F$ with $P,F-P\succeq0$, the support $\langle L,F\rangle+\langle D,P\rangle$ falls below the target $\langle J,F\rangle$ by $\langle D,F-P\rangle\ge0$. A strictly positive lower bound with $1/2<\lambda<2$ gives nonzero updates and cosine above $4/5$.

Use a checked unmodified hidden bank centered at the exact difference of observed entries, with $e>0$. The new code replaces each old error charge by the two new charges. A difference of outward square roots may have either sign. The old assertion assumed an ordering and still fails on the original rational example. The new path takes a supplied trial and returns fractions without numeric proposals or decimal formatting.

Both contracts charge 330 full entries against $L$, at $e$ times the observed diagonal or geometric mean. Query diagonals may round outward. Charge both copies of a symmetric off-diagonal. Entrywise pricing charges the 2,346 visible entries against $D$ and requires exact contractions of that same reported table. Grouping adds the nonnegative padding $e\sum_i |J_{ii}|(U(p_i)^2-p_i)$ for candidate diagonals $p_i$ and upper roots $U$. Aggregate pricing charges 330 visible entries against $-L$ and the visible moments $X,Y,Z$ of the two centered **sums** against the coefficients of $J$. They need separate absolute error bounds $eX,eY,e\sqrt{XY}$.

## Guard limits and trial choice

Take sets $0,\ldots,15$ and $1,\ldots,16$, hidden observations zero, $e=1/1024$. Give only common winner 1 a positive visible diagonal of 16. The compatible moments all equal 9. With reported moments all 1 both margins at trial 1 equal $203/1280$, even though $9(1-e)>1+e$ rules out a witness. With moments all $9+e$, the true value 9 fits the aggregate envelopes, yet the center fails the triangle check. The guard assumes compatible centers. Its checked state alone cannot establish them.

Trial 1 alone reproduces every archived approval and abstention. For a boundary case give only rows 0 and 16 visible values $5/2,7/2$ on one line. The two sums are 1 and 2. At trial 1 the unpriced target is zero and both prices abstain. At $3/2$ the target is $8/45$ and the positive margins are $5821/38400$ and $17263/115200$. [Checks and transcript](check.txt)

## Evidence and accounting

The [scalar check](check.py) compared the 64 input hashes to the primary manifest, checked all eight summaries and reconstructed 876 margins over 438 saved trials. Both prices had 178 positive trials. Aggregate fees were smaller in 355 trials and entrywise fees in 83. The [panel check](panels.py) selected the two requests nearest zero by best joint margin on each side and the sole adverse central attention case. I used both proxies and queries on each selected text panel. I independently tested 15 matrices by exact leading minors, reconstructed rankings, solved the four-query fits and built $D$ densely. The [12 requests](panels.txt) matched the [archived driver](../../selection/check_observations.py) and all 23 trial centers, fees and corrected margins matched exactly. The whole and component sums differ. Both cosine enclosures from the [extra checker](../../selection/extra_observations.py) passed signed-square checks. Their spread including the saved cosine was below $2.71\cdot10^{-16}$ for those requests.

The [receipt](../../selection/results/observations.json.gz) records 18.201 seconds, including 6.498 for 320 positive-definiteness checks, 0.102 for 256 visible triples, 0.835 for 128 joint setups and 3.547 for 256 joint tests. The joint tests include proposals, both prices, comparison with the old support and formatting in [the measured path](../../probes/uncertain.py). Other timers cover reads and baselines. Unitemized work took 0.688 seconds. Total timing ends before serialization. Separate corrected-interface timing, full panel replay, acquisition and empirical error calibration were outside this check.

The [T criterion](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md) still requires cutoff decisions, exact fallback and a savings count. A follow-up is whether a single trial can certify all admissible completions of a paid partial ranking cheaply enough to save evaluations.

## Reproduce

From the repository root with Python 3.11.15 and NumPy 2.3.5 available, run

~~~sh
set -e -o pipefail
x=artifacts/tc-followup
d="$x/reviews/price-boxes"
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3.11 -B -X int_max_str_digits=4300 "$x/reviews/uncertain-block/limits.py" | cmp - "$x/reviews/uncertain-block/limits.txt"
python3.11 -B -X int_max_str_digits=4300 "$x/probes/test_prices.py" | cmp - "$x/probes/test_prices.txt"
python3.11 -B -X int_max_str_digits=4300 "$d/check.py" | cmp - "$d/check.txt"
env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    PYTHONPATH="$HOME/.cache/uv/archive-v0/DfeU47SZjeN3ibpV" \
    python3.11 -B "$d/panels.py" | cmp - "$d/panels.txt"
~~~
