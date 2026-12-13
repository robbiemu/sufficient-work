module

public import KVReads.Halfspace.Tree.Audit

/-!
# A paid exact integer halfspace reader

`Tree.build` installs an append-only chronological forest with masked
geometric pages. `Tree.index` exposes one static block for range tests.
`Forest.read` returns counts and signed vector sums at inclusive
thresholds. `Forest.exact` proves the answers correct. On published states
`Forest.range_certificate` bounds operand lengths and bit costs.
`Tree.writer_certificate` covers packed storage and
the expected lifetime bill. `Tree.measured_build_spec` connects that bill
to the separate operation meter on the very same inputs and tape.
-/
