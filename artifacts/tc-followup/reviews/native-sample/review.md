# Native one-state prices and sample packets

This internal Codex audit reproduced the [summary](../../calibration/native_summary.json)
byte for byte and checked the [sample](../../calibration/native-sample.json)
at the [pinned revisions](inputs.sha256). The [plan](../../plans/native.md)
reuses 14 development and 154 comparison maps. Both methods use the
[same public transform](../../lattices/native.md) at each height.

| Header rule | Norm passes | Bracket passes | Largest upper | Widest interval |
| --- | --- | --- | --- | --- |
| Basic | 119 | 168 | 0.185481 | 1.572e-10 |
| Cubic | 168 | 168 | 0.168071 | 1.448e-10 |

The last two columns round upward. [Independent checks](check.py) matched
all 24 layers across source, Gram and price archives. The Gram diagonals
give both energies and the maximum column norm. In all 336 cases the
weight constraint sets the minimum step, the previous header fails and the
saved rational upper endpoint is below $1/4$. The cubic rule selects a smaller step
and its upper endpoint lies below the basic lower endpoint on every map.
The numerical `minimax` field exceeds the rational upper in 35 cases by
at most $1.154\cdot10^{-15}$. Use rational endpoints for decisions.

The [earlier one-state DCT](../format-receipts/review.md) misses positions
101 and 157 at its original steps on the same inputs. Its subspace test
still misses 157. Both native rules and both one-state DCT tests charge
$16+m+256m+32768$ bits per map, totaling 83,668,608 against 311,427,072
raw output bits. Shape and decoder convention are public. The
[four-state primary comparison](../../plans/finite-prices.md) still
pays two extra bytes per map.

## Numerical witnesses

All 16 cubic receipts report one trial per sign stage, legal centers,
and zero decoded label errors. Peak input and weight ratios were below
0.044922 and 0.724040. The largest individual draw ratio was 0.180335
rounded up. [Both draw ratios for each map](check.txt) include the two
deliberately selected output projections. Packets and original factors
are absent from these receipts.

I independently recomputed the equal-price loss pairs and squared biases
from the 16 small Gram spectra. For eigenpairs $(\lambda_j,v_j)$ let
$a_j=\max(1,\sqrt{\lambda_j/(2\sigma^2)})$ and $b_{ij}$ be the squared
mass of $v_j$ in batch $i$. The ridge residual scales by $1/a_j$,
so the squared bias sums $b_{ij}\lambda_j/a_j^2$. Expected loss sums
$b_{ij}\lambda_j/a_j+\sigma^2a_j$. Both checks agreed within $10^{-9}$
relative error. The [recorded](replay.txt) loss pairs agreed with the
price proposals within $8.22\cdot10^{-14}$.

[Small synthetic tests](packets.py) checked all three transforms, 2,146
scalar centers, seed stages 9 through 12, all 8,210 packet bytes at
height 128, direct inverse decoding and malformed lengths. Binary64
translation maps $2^{-52}$ and zero to the same center. The standalone
scalar helper also accepts the next representable number above 7 or
127 after translation rounds it back onto the boundary. The sampler
checks center ratios before encoding. The [exact law](../../lattices/finite-shifts.md)
requires real probabilities.

All-positive signs exceeded the weight limit at positions 4 and 11 **in
the measured singular frames**. Take $A=I_{128}$ and $B$ equal to the first
64 coordinate vectors scaled by 180. At the least cubic step $179/256$,
the coordinate frame gives an all-positive ratio of 1.840755. Flip both
singular vectors of mode $j$ by $(-1)^{j_0j_1+j_2j_3+j_4j_5}$ using the
six bits of $j$. The largest Walsh coefficient drops from 64 to 8
in magnitude. The ratio falls to 0.230094 with identical expected
loss. Forcing 32 all-positive outer attempts in the first frame
[produced an abstention](packets.txt).

## Scope and replay

The recorded 22.072 seconds for price generation include both estimates
and both exact checks, excluding receipt serialization. Sample time
5.195 seconds includes setup, four layer reads, product and Gram checks,
and 0.622 seconds for reconstruction. That last time includes table setup
and cache lookups, assembly and decoding with the inverse transform.
The [component sums](check.txt) reconcile. I did not remeasure speed,
regenerate source products or draws, or rerun the matrix proofs.
[Price replay](../../calibration/native_prices.py) checks the
[certificates](../brackets/review.md) on the saved coordinates. Mode
`replay` also checks the reconstructed price, ranks and evaluation count
exactly and the losses and ratios to tolerance. Mode `exact` skips that
numerical check. Equivalent trial coordinates may differ.
The [header proof](../native-proof/review.md) supplies admission.
These results cover expected loss at fixed headers under the specified
independence and reuse assumptions. General [GaugeFloors](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md),
product preservation under [C4](../../../../records/c6996cc8-c36b-422c-881b-dab42beecb1e.md)
and sketch costs under [C](../../../../records/6a4393e6-ff85-476e-85d5-4e6aa305c9b8.md)
fall outside this check. A next test could fix singular-vector signs
and bases in repeated singular spaces before comparing all-positive
controls across builds.

From the repository root with Python 3.11.15 and NumPy 2.3.5, run
the following commands. The sample receipt lists NumPy 2.2.6.
The optional manifest hashes compact sorted-key JSON of each proposal's
`price`, `Q` and `X` in position order, basic then cubic.

```sh
set -e -o pipefail
export PYTHONPATH="$HOME/.cache/uv/archive-v0/DfeU47SZjeN3ibpV"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1
R=artifacts/tc-followup/reviews/native-sample
C=artifacts/tc-followup/calibration
shasum -a 256 -c "$R/inputs.sha256"
(cd "$R" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$C/native_summary.py" "$C" "$C/native_summary.json" | diff -u "$R/replay.txt" -
python3.11 -B "$C/test_native.py" | diff -u "$C/test_native.txt" -
python3.11 -B "$R/check.py" | diff -u "$R/check.txt" -
python3.11 -B "$R/packets.py" | diff -u "$R/packets.txt" -
python3.11 -B "$R/check.py" --trial-hashes | shasum -a 256
```
