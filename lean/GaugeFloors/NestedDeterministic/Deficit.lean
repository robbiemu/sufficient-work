module

public import GaugeFloors.NestedDeterministic.SignedCube
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! On the positive signed representative, write the entry deficit as D = NJ − S.
Its total mass bounds its squared Frobenius norm and the second singular value. -/

@[expose] public section

namespace GaugeFloors.NestedDeterministic

open Real Matrix Finset
open scoped BigOperators

variable {n N : ℕ} {K : Matrix (Fin N) (Fin N) ℝ}

noncomputable def SignedCube.deficit (c : SignedCube K) (p : Fin N × Fin N) : ℝ :=
  N - c.S p.1 p.2

noncomputable def SignedCube.total (c : SignedCube K) : ℝ := ∑ p, c.deficit p

theorem SignedCube.deficit_nonneg (c : SignedCube K) (p) : 0 ≤ c.deficit p :=
  sub_nonneg.mpr (c.cap _ _)

theorem SignedCube.deficit_le (c : SignedCube K) (p) : c.deficit p ≤ N := by
  exact sub_le_self _ (c.pos _ _).le

/-- The loss of squared Frobenius mass bounds the total deficit. Comparing the signed
all-ones bilinear form with the operator norm also gives σ₂ ≤ total deficit. -/
theorem deficit_bounds [NeZero n] {K : Matrix (Fin (n+1)) (Fin (n+1)) ℝ}
    (c : SignedCube K) (hnear : NearestMaximum K) :
    c.total < n+1 ∧
    matrixSingularValue K 0 ^ 2 ≤ (n+1 : ℝ)^4 - 2*(n+1 : ℝ)*c.total + c.total^2 ∧
    matrixSingularValue K 1 ≤ c.total := by
  let k : ℝ := n+1
  let m := matrixSingularValue K 0
  let d := matrixSingularValue K 1
  let E := frobeniusSquare K
  let D₂ := ∑ p, c.deficit p ^ 2
  have hsplit (p : Fin (n+1) × Fin (n+1)) : c.S p.1 p.2 = k - c.deficit p := by
    simp [k, SignedCube.deficit]
  have hcount : (∑ _ : Fin (n+1) × Fin (n+1), k ^ 2) = k ^ 4 := by simp [k]; ring
  have hcount' : (∑ _ : Fin (n+1) × Fin (n+1), k) = k ^ 3 := by simp [k]; ring
  have hmass : E = k^4 - 2*k*c.total + D₂ := by
    change frobeniusSquare K = _
    rw [← c.energy_eq, frobeniusSquare, ← Fintype.sum_prod_type']
    change (∑ p : Fin (n+1) × Fin (n+1), c.S p.1 p.2 ^2) = _
    simp_rw [hsplit, sub_sq, Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum, hcount]
    rfl
  have hb (p : Fin (n+1) × Fin (n+1)) : c.deficit p ≤ k := by
    simpa only [Nat.cast_add, Nat.cast_one, k] using c.deficit_le p
  have hD : D₂ ≤ k * c.total := by
    change (∑ p, c.deficit p^2) ≤ k * ∑ p, c.deficit p
    rw [Finset.mul_sum]
    exact Finset.sum_le_sum fun p _ ↦ by
      simpa [sq] using mul_le_mul_of_nonneg_right (hb p) (c.deficit_nonneg p)
  have hD' : D₂ ≤ c.total^2 := Finset.sum_sq_le_sq_sum_of_nonneg (fun p _ ↦ c.deficit_nonneg p)
  have htwo : m^2+d^2 ≤ E := two_term_energy K
  have hdim : 1 ≤ (n : ℝ) := by exact_mod_cast Nat.one_le_iff_ne_zero.mpr (NeZero.ne n)
  have hdim' : 2 ≤ k := by dsimp [k]; linarith
  have hm : k^2-1/2 < m := nearest_major_lower K hnear
  have hm' := (sq_lt_sq₀ (by nlinarith : 0 ≤ k^2-1/2) (matrixSingularValue_nonneg K 0)).mpr hm
  have htt : c.total < k := by
    by_contra! hh
    nlinarith only [hm', htwo, hmass, hD, sq_nonneg d, mul_le_mul_of_nonneg_left hh (by linarith : 0 ≤ k)]
  have hs : k^3-c.total ≤ k*m := by
    have h : (∑ p : Fin (n+1) × Fin (n+1), c.S p.1 p.2) ≤ (n+1 : ℝ)*m := by
      simpa only [Fintype.sum_prod_type, Nat.cast_add, Nat.cast_one] using c.sum_le
    simpa only [hsplit, Finset.sum_sub_distrib, hcount', SignedCube.total, Nat.cast_add, Nat.cast_one] using h
  refine ⟨htt, ?_, ?_⟩
  · change m^2 ≤ k^4 - 2*k*c.total + c.total^2
    linarith only [htwo, sq_nonneg d, hmass, hD']
  · have hlo : d^2 ≤ D₂ := by
      nlinarith only [htwo, hmass, mul_le_mul_of_nonneg_left hs (by linarith : 0 ≤ 2*k), sq_nonneg (k^2-m)]
    exact le_of_sq_le_sq (hlo.trans hD') (Finset.sum_nonneg (fun p _ ↦ c.deficit_nonneg p))

end GaugeFloors.NestedDeterministic
