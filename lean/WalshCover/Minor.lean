module

public import WalshCover.Minor.Factorization

/-! # Every leading Walsh minor is nonsingular over the reals -/

public section

namespace WalshCover

/-- Both copies of the subset matrix have determinant one. -/
theorem minor_det (n : ℕ) :
    (minor n).det = ∏ u : Fin n, (-2 : ℝ) ^ (oneBits u.val).card := by
  rw [minor_factorization, Matrix.det_mul, Matrix.det_mul, Matrix.det_transpose,
    subsetZeta_det, one_mul, mul_one, Matrix.det_diagonal]

/-- Nonsingularity holds at every order, including those between powers of two. -/
theorem minor_det_ne_zero (n : ℕ) : (minor n).det ≠ 0 := by
  rw [minor_det]
  exact Finset.prod_ne_zero_iff.mpr fun _ _ => pow_ne_zero _ (neg_ne_zero.mpr two_ne_zero)

end WalshCover
