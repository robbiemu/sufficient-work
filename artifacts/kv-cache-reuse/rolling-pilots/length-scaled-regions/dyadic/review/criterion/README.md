# A small mass ratio can still force dense completion

The [growth theorem](../../proof.md#expected-discovery-including-every-dense-exit) requires a narrow enclosure on every retained weight. I tested whether bounded purchased mass ratios and the all-light test could replace the range and narrowness hypotheses.

Give all four heads query \(16e_1\). Set every value to \(2^{-133}e_1\), the smallest positive BF16 number in one coordinate. Every key after the retained sink is zero. Use either zero or \(-1024e_1\) for the sink. The suffix supplies a paid reference of zero. In the second case the sink's weight is
\[
  0<\exp(-16384/\sqrt{128})<2^{-1074}.
\]
The outward binary64 interval is \([0,2^{-1074}]\). Its upper endpoint fails the relative-width test even though the true output is the same constant vector in both cases.

The writer substitutes row one for the excluded sink in the projected pages. All transformed eligible points are therefore zero. The sink still contributes to the published maximum key magnitude and the paid retained terms. At the fixed bank, phase and solve, every node has the same positive lower and finite upper endpoints \(l,b\) for a given case. With \(n-1\) nonsink rows,
\[
 \frac UL\le \frac{n\max(1,b)}{(n-1)\min(1,l)} .
\]
Thus the ratio remains bounded under further zero appends. For all sufficiently large lengths the terminal light condition holds since the lower total grows linearly. The tiny sink continues to fail its width check.

## What ran

[The check](boundary.py) runs the actual writer and reader with 192 rows, phase 65471 and seed 97. It also publishes two 512-row pages and checks the rails, balls, maximum key magnitude and node records against the short case. It repeats the shared regional endpoints for the [controller's planning function](../../issue.py) at \(n=2^{26}+64\), with 131,072 regions and 65 retained rows. Only the pre-mark plan runs at that logical length. The script independently computes its exact mass totals, subtracting the sink from the first region.

| Sink coordinate | Purchased \(U/L\) | All unretained weights light | Narrow retained intervals | Available divisors |
| ---: | ---: | :---: | :---: | ---: |
| 0 | \([1,1.0001)\) | yes | yes | \(2^{23}\) |
| −1024 | \([1.0618,1.0619)\) | yes | no | none |

Above \(2^{25}\) rows the controller drops all five early tests. The second plan therefore selects the paid dense path before drawing marks. The sink violates both the score-range and retained-width hypotheses. This example rules out relying on the mass ratio alone. It leaves the stated theorem intact.

## Reproduce

From the repository root, let `Y` be an assertion-enabled CPython 3.12.10 executable with NumPy 2.5.5. No native capture is needed.

~~~sh
P=artifacts/kv-cache-reuse/rolling-pilots/length-scaled-regions/dyadic
export VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
"$Y" -B "$P/review/criterion/boundary.py" "$P" --check
~~~

The [expected receipt](boundary.json) records exact sink weight endpoint words, both tests and available divisors. The field `ratio_floor_1e4` is \(\lfloor 10000\,U/L\rfloor\) using the independently summed rational endpoints.
