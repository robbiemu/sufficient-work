# Single-row changes on the saved Pythia panels

**Reproduced.** This internal Codex review covers the [measurements](../../omission/README.md) at SHA-256 prefix `ca23f3b0` and [manifest](../../omission/SHA256SUMS) at `c3bf889a`. The [input list](inputs.sha256) pins both in full. The original sweep, summary and split check each reproduced their saved output byte for byte.

The [independent replay](check.py) agrees on all 192 comparisons. First-query key lines passed centered direction 29 times. The strict cut applied on 27 passes, including 11 of 13 perfect sets. Under [the stated observation model](../../omission/theorem.md), each of those 27 permits at most 3.2 expected saved full rows at 5% risk per failing panel. The two remaining passes each had 16 positions detected by (3). Across the 29, the resulting upper bound is $1856-19\cdot1760/20=184$ expected saved rows including fallback.

## Which replacements work?

Holding hidden lengths fixed, the replay found 11 individually vulnerable positions among those 1,856. The two axial directions detect eight. On `160-same`, change just ID 21 or just ID 51. Give it the original hidden length along
$$
u_{25}+u_{54}+u_{59}-u_8-u_{31}-u_{33}-u_{60}.
$$
Here the $u_i$ are the other hidden rows. This direction comes from subtracting the centered hidden sums with the changed row zeroed. Full scoring strictly replaces the changed winner with 31. The new centered cosine is .79992425 or .79764501 respectively. Both axial directions pass for both IDs.

For each position on a passing panel I rebuilt both centered sums with the hidden row removed, trying each membership separately. I checked both axial directions at every power of two from 1 through 64, comparing signed keys and angle margins by exact signs of $a+b\sqrt z$. For each remaining cap $w^\top u\ge t$ the checker proposes positive integers $i,j$ and a nonnegative integer $\mu$. Write $5ijZ-2(i^2 X+j^2 Y)=K+L^\top u$. Every safe branch tested this way had the exact certificate
$$
K+\mu t>r\|L-\mu w\|.
$$
Cauchy and AM–GM give a strict pass throughout the closed cap. For a failure the checker normalizes a proposed vector and verifies strict membership and failure directly. This avoids relying on the boundary tie convention. The original [interval code](../../omission/cap.py) rounds outward and requires decisive signs. Across all 15,232 branches the two methods agree on 3,697 identical sets, 4,212 empty caps, 7,226 other safe branches and 97 failures.

The [counts](check.txt) include a union of (3), fixed-length failures and axial witnesses. In the unrestricted model this raises the detected positions to 1,668 for first-query suffixes, 1,632 for mean-query key lines and 1,585 for mean-query suffixes. No additional panel reaches 64. A safe single omission gives no general guarantee for several omissions.

## Inputs and cost

I used the [integer congruence check](../../scales/positive.py) on 960 component Grams. Each panel splits into readout, embedding, final normalization and each layer's MLP, key lines and remaining attention coordinates. Strict positivity of each gives a common orthogonal realization for all three proxies and both queries. The [90% choice](../../selection/energy_policy.py) uses complete final blocks and the query alone. Every selected depth was proper. This differs from choosing a suffix of key lines in the [earlier study](../depth-lines/review.md).

The query, projections, decisions and actual update cost extra. [All-layer lines](../../selection/depth_lines.py) still require reverse propagation through every block. Computing missing lengths from full gradients already spends all 64 candidates. These paired retrospective results concern the stored dyadic arrays. I ran no checkpoint or training job and verified no network realization of the replacements or runtime savings. [T](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md) still requires deterministic individual cutoff certificates and savings.

## Reproduction

From the repository root with Python 3.11.15 and NumPy 2.3.5, run the [original commands](../../omission/README.md#cost-and-replay) and the independent check.

~~~sh
set -e -o pipefail
r=artifacts/tc-followup/reviews/panel-measurements
shasum -a 256 -c "$r/inputs.sha256"
(cd "$r" && shasum -a 256 -c SHA256SUMS)
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3.11 -B "$r/check.py" | cmp - "$r/check.txt"
~~~
