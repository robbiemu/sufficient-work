# Cap 61 with 67 available score levels

This internal Codex audit supports the [sharp risk](../alphabet/review.md) of
$2305/48384<1/20$ for 16 known insiders I and 48 outsiders O. Allow every
injective assignment from the 64 IDs to a known ordered alphabet of 67
levels. The [oracle](../../probes/finite-keys.md) allows adaptive probes
of whole rows. A panel with full top set I is perfect and must assure
almost surely. Risk takes the maximum assurance probability over fixed
failing panels. The [pinned inputs](inputs.sha256) include the reviewed
text and its manifest.

## A finite counting proof

Take the base with I at 52 through 67 and O at 1 through 48. Fix the private
seed and pad decisions to 61 distinct probes. The finitely many perfect
panels used here assure together outside a null set. All panels in the
construction share public data. Each reply depends only on the ID and its
level. Until a changed row is read, even a policy using numerical values
and IDs follows the same path.

Use both rows of the table. Write $k=|X|$ and $n=|Y|$. Move $r\in X$ to
the indicated level to form $P_r$, then $j\in Y$ to 50 to form $S_{rj}$.
Both are perfect. For every $x\ne j$ make one final change.

| X | Y | Level of $r$ | Final level if $x\in X$ | Final level if $x\in Y$ |
|---|---|---:|---:|---|
| I | O | 51 | 49 | base level of $r$ |
| O | I | 49 | 51 | base level of $r$ |

Here $x=r$ is allowed. Each final panel has one exchange. The two rows use
the same actual policy on the original IDs. The [replay](check.py) builds
all $2\cdot16\cdot48\cdot63=96{,}768$ distinct failures.

Fix $r$ and let $v$ count omitted Y on $P_r$. Each $S_{rj}$ omits three
IDs. Every omission except $j$ gives an assuring failure by choosing it as
$x$. The excluded omission occurs for exactly $v$ choices of $j$, giving
$3n-v$ assurances.

Count additional assurances that **read** $x\in X$ and omit $j$. Change
only $x$ on $P_r$ to its final level. This panel is perfect and independent
of $j$. If $x$ is the $(k-3+h)$th X read on $P_r$ with $h>0$, this path
reaches that same probe, hence omits at least $h$ Y. Each supplies a
different $j$. Summing over $h=1,\ldots,v$ gives a total guarantee of
$3n+\binom v2$ for this $r$.

Let $t$ count omitted Y on the base. The $3-t$ omitted X leave $v=t$ when
chosen as $r$. The last $t$ probed X force $v\ge h$ by the same rank
argument. Thus the extra count above $3kn$ is at least
$$
f(t)=(3-t)\binom t2+\sum_{h=1}^t\binom h2.
$$
Adding both orientations, the four possible counts of omitted O give lower
bounds $4612,4610,4610,4612$. Averaging over the seed and the uniform list
of failures gives $4610/96768=2305/48384$. Equality forces at least one
omission in each stratum on the base almost surely.

## Checking all profiles

I fixed the ordered last three positions of each shuffled stratum before
simulating the [policy](../alphabet/review.md#a-matching-adaptive-rule).
In a stratum of size $m$ with $s$ central and $q$ improper rows, passing
requires all $q$ improper rows in the triple. A triple pattern with $d$
ordinary positions represents $q!\,(m-s-q)_d$ ordered ID triples out of
$(m)_3$, with falling factorials. The only remaining randomness is the
schedule choice. The replay uses exact fractions and switches on each
new observation.

Each profile specifies the occupant stratum or vacancy at 49, 50 and 51
and the counts of low I and high O. It must fit in 48 low and 16 high
slots. Of 1,251 feasible profiles, 999 force an initial rejection with
more than three improper rows on one side. All 20 perfect profiles pass surely.
The other 232 probabilities match the source individually. The six maxima
in the [transcript](check.txt) are exactly the profiles in the lower bound.

For example, take **aBL** with O at 49, I at 50 and one improper low I.
The low I must be hidden. Given that event the initial sample sees B with
probability $13/15$ and independently sees a with probability $45/48$.
Seeing only a gives pass probability $(2/3)(1/3)$. Seeing neither gives
$4/9$ since IOI misses the low I with probability $1/3$, and OIO with
probability $(1/3)(1/3)+(2/3)(2/3)$ after accounting for the switch at a.
Together these give
$$
\frac3{16}\left[
\frac{13}{15}\left(\frac{45}{48}\frac{163}{630}+\frac3{48}\frac{1123}{4914}\right)
+\frac2{15}\left(\frac{45}{48}\frac29+\frac3{48}\frac49\right)
\right]=\frac{2305}{48384}.
$$

## Scope

The [classifier](../../probes/same-function.md) supplies the common data
and row-local replies. The readout dot cancels the first hidden term,
leaving $3j\,2^{-34}$ before division by $3/2$. Originally the balanced
axes have norm at most $24/2000$ and the readout exceeds $9/100$.
After one exchange the axes have norm at least $\sqrt2-24/2000>7/5$
and the complementary block has norm below $24/31$.
Splitting the dot across these axes and their complement gives
absolute cosine at most $(24/2000)/(9/100)+(24/31)/(7/5)<4/5$ for both
raw and centered sums. The private matrix coordinates ensure nonzero sums.
Thus the prior works for either direction target. Membership assurance
suffices for the upper bound when every perfect panel has a defined update.

This requires exact level identification for the rule and a family with
the stated common information for the lower bound. Free access to changed
weights breaks the coupling. The cap precedes assurance or abstention.
[T](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md) still
requires deterministic cutoff certificates and savings.

## Replay

Python 3.11.15 from the repository root. The source replays and fresh
transcript matched byte for byte.

~~~sh
set -e
set -o pipefail
root=artifacts/tc-followup
src=$root/reviews/alphabet
audit=$root/reviews/risk67
shasum -a 256 -c "$audit/inputs.sha256"
(cd "$src" && shasum -a 256 -c SHA256SUMS)
for name in alphabet same_function
do
    python3.11 -B "$root/probes/$name.py" | cmp - "$root/probes/$name.txt"
done
python3.11 -B "$src/check.py" | cmp - "$src/check.txt"
python3.11 -B "$audit/check.py" | cmp - "$audit/check.txt"
python3.11 -B - "$src/check.py" "$audit/check.py" <<'PY'
import runpy, sys
source, audit = map(runpy.run_path, sys.argv[1:])
for key, p in audit["enumerate_profiles"]().items():
    args = key.rstrip("Lh"), key.count("L"), key.count("h")
    assert p == source["evaluate"]("sharp", *args), key
PY
(cd "$audit" && shasum -a 256 -c SHA256SUMS)
~~~
