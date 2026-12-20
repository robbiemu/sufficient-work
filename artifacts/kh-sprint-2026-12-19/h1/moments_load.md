# Arbitrary adaptive probes and degree-two Gram certificates

For one all-ones bank row and every sufficiently large order d, consider
the degree-two test of moments.md. Fix any sign Hadamard A. On a transcript
of at most

    q ≤ 2^(−40) d log₂ d

of its sign entries, every proposed mask s admits the violating vector
solution (2) of moments.md. This applies even if any subsequent choice of
an address depends on all earlier answers and computation is unlimited.
In particular, an algorithm demanding a degree-two sum-of-squares proof
from the observed signs, exact sign squares and both Gram equations needs
Ω(d log d) entry reads on every such input. This is a lower bound for that
specific certificate. A near-linear algorithm could spend d log d or more
on probes, or use another certificate. No lower bound for general masks
or for deciding feasibility with actual scalar signs follows.

## The rectangular version

Keep the construction of moments.md. Write a=|R| and b=|C| for the number
of known rows and columns, and let l,h bound the numbers of remaining
specified entries per remaining row and per remaining column respectively.
One may reveal the entire strips at no cost for this argument. These
stronger observations include the original transcript. It suffices that

    a,b,l,h ≤ d^(4/5),         max(ab, al, bh, lh) ≤ γ d,
    γ=2^(−20).                                                       (1)

Here are all changes to the estimates.

* The strip intersection has operator norm at most √(ab). The diagonal
  bounds on I−P and I−Q are 2b/d and 2a/d respectively. Therefore
  ‖M₀‖op≤√(ab) and ‖M₀‖max≤2ab/d.
* For Z supported on Ω the operator norm is at most √(lh) ‖Z‖max.
  The three terms of Z−PZQ have respective entry bounds
  2bh/d, 2al/d and 2√(ab lh)/d times ‖Z‖max. This gives the same
  inverse and interpolation arguments with ‖Z‖op≤3√(lh) for the
  constructed interpolant and free mean at most 20γ before planting.
* Equations (3) and (4) of moments.md hold with T=max(a,b) and
  L=max(l,h). The proofs of those equations use only the strip
  leverages, invertibility bound ‖K⁻¹‖op≤2 and the two residual loads.
* For the masked vector in the target row, Vᵀs_J now has entries of
  absolute value at most λ√d+b by a crude triangle bound. A sharper
  aggregate estimate avoids a b² factor. In fact the original a
  row scores on R have Euclidean norm at most λ√(ad). Cutting off the
  b columns removes D s_C, of norm at most √(ab)√b. Thus

      ‖(I−Q)s_J‖² ≤ (2/d)‖Vᵀs_J‖² ≤ 4a λ² + 4ab²/d ≤ 4a λ²+4γ b.

  This is o(d). The loss from projecting the row coordinate itself
  is at most 2b, and the observed part has squared norm at most l,
  also o(d). Hence the same projected spike with τ=2λ/√d works.
* The final free means are bounded by 20γ+o(1), and ‖N‖op/√d by
  3√γ+o(1). Thus the covariance residual starts at size below 1/100
  by the two projector estimates. The subsequent correction factors
  are O(√((T+L)/d))=o(1) using |I|,|J|≥d/2. This gives exactly the
  same convergent positive semidefinite solution.

## Finding one such scale

Let k=floor(log₂ d) and m=k−21. Use integral indices j from ceil(k/4)
through floor(3k/4) and set

    a_j = 2^j,        b_j = 2^(m−j).

For all sufficiently large k these are positive integers, both at
most d^(3/4), with γ d/4 < a_j b_j ≤ γ d/2. At each scale take the
a_j most queried rows and the b_j most queried columns, breaking ties
arbitrarily. Let l_j be the next row count and h_j the next column
count, using all distinct queried cells. The remaining maximum loads
are at most l_j,h_j since deleting the strips cannot increase them.

In decreasing order of row counts, positions a_j/2+1 through a_j
each have at least l_j observations. These ranges are disjoint.
Applying the same reasoning to columns in reverse scale order gives

    Σ_j (a_j l_j + b_j h_j) ≤ 4q.

There are at least k/3 choices for large k. At some scale both
products are at most 12q/k≤γ d/4. Therefore l_j h_j≤γ d/4 by the
lower bound on a_j b_j. Also l_j≤b_j and h_j≤a_j by the same bound.
This verifies (1) and proves the claim.

## Boundary of this estimate

This scale argument pays once per dyadic scale. To see the limitation,
write d=2^k and give row i, 1≤i≤d, the first floor(d/i) columns.
There are Θ(d log d) cells. After deleting any a rows and b columns
with a,b≤d^(4/5) and ab≤γ d and a≥1, one of the first a+1 rows remains,
with at least floor(d/(a+1))−b entries left. Multiplication by a yields
at least d/2−a−ab>γ d for large d. When a=0 the first row alone
violates the residual load bound. Thus no deletion obeys (1) on this
pattern. The calculation shows where this argument stops. It gives no
certificate that the pattern actually suffices.
