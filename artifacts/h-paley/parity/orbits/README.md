# A single projective orbit is 2-degenerate at nonuniform histories

A history is nonuniform when at least one of its five restored product sums is nonzero. The graph has distinct ordered pairs $(c,z)$ as edges with a separate copy of the labels on each side. It uses the full four-row histogram without fixing tournament signs. See [the census](../searches.md) for the precise key.

Read the files in this order.

1. `orbit.md` gives signed row transport for either determinant, the deletion-class bound, and the list-size bound within one full projective orbit.
2. `refinement.md` identifies the equality case needed from three-choice lists. `signed.md` supplies an alternative elementary derivation for the common-sign bound. `char3.md` extends the orbit argument to the exceptional characteristic.
3. `core.md` combines this information with a simultaneous finite test of both endpoints. It gives the minimum-three exclusion within one orbit.
4. `boundary.py` verifies the tight one-ended examples and a minimum-three example involving three orbits directly by physical intersections.

Run from this directory with Python 3.11 and its standard library.

~~~sh
python3.11 -B orbit_check.py
python3.11 -B orbit_refine.py
python3.11 -B check_single_core.py
python3.11 -B boundary.py
~~~

Expected outputs include 712 consistent four-choice systems out of 1120, 60 three-choice systems admitting nonzero moving moments out of 896, and zero surviving identities in each of the two 4096-case eliminations. See the [independent audit](../verification.md) for the separate checks of the argument and its characteristic-three case. The exclusion within one orbit does not prove an exclusion for unions.

## How different orbits can meet

For primes, [the pseudoforest argument](unicycle.md) and [the overlap check](two_orbits.md) exclude two orbits at minimum degree four when both moving vectors are nonzero. [The other case](single_moving.md) uses the parity law to distinguish the two last alignments. Thus every nonuniform survivor must use at least **three** full projective orbits, without sign assumptions or local restrictions.

Under the two additional [Klein conditions](klein.md), [the six- and ten-cycle results](many.md) give a 60-edge minimum in the ten-cycle branch and a [four-square test](../faces.md) in the small six-cycle branch when both vectors are nonzero. If one moving vector vanishes, use [the incidence criterion](zero_local.md) and [the quadratic test](../roots.md). The tests in the two branches are different.

Run `python3 -B ../replay.py` from this directory to include the checks on unions. See [the evidence ledger](../verification.md) for larger runs and the precise scopes of the independent reviews.
