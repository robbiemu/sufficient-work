module

public import FixedGridQuantization.Scalar.Basic
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Integer index sums before applying either uniform quantizer step. -/

@[expose] public section

namespace FixedGridQuantization.Scalar

/-- The exact finite-level hypothesis for a signed uniform real codebook. -/
def IsSignedUniform (C : Codebook) (δ : ℝ) (L : ℤ) : Prop :=
  ∀ x : ℝ, x ∈ C.codes ↔ ∃ j : ℤ, |j| ≤ L ∧ δ * j = x

def indexSums (k : ℕ) (A B : ℤ) : Set ℤ :=
  {z | ∃ p q : Fin k → ℤ, (∀ i, |p i| ≤ A) ∧ (∀ i, |q i| ≤ B) ∧ ∑ i, p i * q i = z}

private theorem factor_steps {k : ℕ} (p q : Fin k → ℤ) (δ ε : ℝ) :
    dotProduct (fun i => δ * p i) (fun i => ε * q i) = δ * ε * ((∑ i, p i * q i : ℤ) : ℝ) := by
  simp only [dotProduct, Int.cast_sum, Int.cast_mul, Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro i _
  ring

theorem sumset_eq_scaled_indices {A B : Codebook} {δ ε : ℝ} {L M : ℤ}
    (hA : IsSignedUniform A δ L) (hB : IsSignedUniform B ε M) (k : ℕ) :
    sumset k A B = (fun j : ℤ => δ * ε * j) '' indexSums k L M := by
  ext z
  constructor
  · intro hz
    obtain ⟨α, β, hα, hβ, rfl⟩ := mem_sumset_iff.mp hz
    choose p hp hp' using fun i => (hA _).mp (hα i)
    choose q hq hq' using fun i => (hB _).mp (hβ i)
    refine ⟨_, ⟨p, q, hp, hq, rfl⟩, ?_⟩
    simpa only [hp', hq'] using (factor_steps p q δ ε).symm
  · rintro ⟨j, ⟨p, q, hp, hq, rfl⟩, rfl⟩
    exact mem_sumset_iff.mpr ⟨_, _, fun i => (hA _).mpr ⟨p i, hp i, rfl⟩,
      fun i => (hB _).mpr ⟨q i, hq i, rfl⟩, factor_steps p q δ ε⟩

private theorem interval_index_sums {L : ℤ} (hL : 0 ≤ L) (k : ℕ) {j : ℤ}
    (hj : |j| ≤ (k : ℤ) * L) :
    ∃ p : Fin k → ℤ, (∀ i, |p i| ≤ L) ∧ ∑ i, p i = j := by
  induction k generalizing j with
  | zero =>
    have h : j = 0 := by simpa using hj
    exact ⟨0, fun i => Fin.elim0 i, by simp [h]⟩
  | succ k ih =>
    obtain ⟨hlo, hhi⟩ := abs_le.mp hj
    simp only [Nat.cast_succ, add_mul, one_mul] at hlo hhi
    let v := max (-L) (j - (k : ℤ) * L)
    have hk : 0 ≤ (k : ℤ) * L := mul_nonneg (by positivity) hL
    have hv : |v| ≤ L := by rw [abs_le]; dsimp [v]; omega
    have hj' : |j - v| ≤ (k : ℤ) * L := by rw [abs_le]; dsimp [v]; omega
    obtain ⟨p, hp, hsum⟩ := ih hj'
    refine ⟨Fin.cons v p, Fin.cases hv hp, ?_⟩
    simp [Fin.sum_univ_succ, hsum]

private theorem swap_indices {k : ℕ} {A B z : ℤ} (hz : z ∈ indexSums k A B) :
    z ∈ indexSums k B A := by
  obtain ⟨p, q, hp, hq, hprod⟩ := hz
  exact ⟨q, p, hq, hp, by simpa only [mul_comm] using hprod⟩

private theorem coarse_when_ordered {k : ℕ} {A B j : ℤ} (hA : 0 ≤ A) (hB : 0 ≤ B)
    (hj : |j| ≤ (k : ℤ) * A) : B * j ∈ indexSums k A B := by
  obtain ⟨p, hp, he⟩ := interval_index_sums hA k hj
  refine ⟨p, fun _ => B, hp, fun _ => (abs_of_nonneg hB).le, ?_⟩
  rw [← Finset.sum_mul, he, mul_comm]

/-- Holding the smaller factor index at its endpoint gives every coarse multiple. -/
theorem coarse_index_mem {k : ℕ} {A B j : ℤ} (hA : 0 ≤ A) (hB : 0 ≤ B)
    (hj : |j| ≤ (k : ℤ) * max A B) : min A B * j ∈ indexSums k A B := by
  rcases le_total A B with h | h
  · rw [max_eq_right h] at hj
    rw [min_eq_left h]
    exact swap_indices (coarse_when_ordered hB hA hj)
  · rw [max_eq_left h] at hj
    rw [min_eq_right h]
    exact coarse_when_ordered hA hB hj

private theorem single_product_gap {p q A B : ℤ} (hA : 0 < A) (hB : 0 < B)
    (hp : |p| ≤ A) (hq : |q| ≤ B) :
    p * q ≤ A * B - min A B ∨ p * q = A * B := by
  have hmag : p * q ≤ |p| * |q| := by rw [← abs_mul]; exact le_abs_self _
  by_cases hp' : |p| = A
  · by_cases hq' : |q| = B
    · have hfull : |p * q| = A * B := by rw [abs_mul, hp', hq']
      rcases le_or_gt 0 (p * q) with hs | hs
      · exact Or.inr ((abs_of_nonneg hs).symm.trans hfull)
      · have hM : B ≤ A * B := by
          simpa using (mul_le_mul_of_nonneg_right (show 1 ≤ A by omega) hB.le)
        exact Or.inl (by omega)
    · have hb' : |q| ≤ B - 1 := by omega
      have h := mul_le_mul hp hb' (abs_nonneg q) hA.le
      rw [mul_sub, mul_one] at h
      exact Or.inl (by omega)
  · have ha' : |p| ≤ A - 1 := by omega
    have h := mul_le_mul ha' hq (abs_nonneg q) (by omega)
    rw [sub_mul, one_mul] at h
    exact Or.inl (by omega)

theorem index_bounds_gap {k : ℕ} {A B z : ℤ} (hA : 0 < A) (hB : 0 < B)
    (hz : z ∈ indexSums k A B) :
    |z| ≤ (k : ℤ) * (A * B) ∧
      (z ≤ (k : ℤ) * (A * B) - min A B ∨ z = (k : ℤ) * (A * B)) := by
  obtain ⟨p, q, hp, hq, rfl⟩ := hz
  have hpoint (i) : |p i * q i| ≤ A * B := by
    rw [abs_mul]
    exact mul_le_mul (hp i) (hq i) (abs_nonneg _) hA.le
  have hsum : ∑ i : Fin k, (A * B) = (k : ℤ) * (A * B) := by simp
  constructor
  · calc
      |∑ i, p i * q i| ≤ ∑ i, |p i * q i| := Finset.abs_sum_le_sum_abs _ _
      _ ≤ ∑ _ : Fin k, (A * B) := Finset.sum_le_sum (fun i _ => hpoint i)
      _ = _ := hsum
  · by_cases hall : ∀ i, p i * q i = A * B
    · exact Or.inr (by simp only [hall, hsum])
    · obtain ⟨i, hi⟩ := not_forall.mp hall
      have hdrop := (single_product_gap hA hB (hp i) (hq i)).resolve_right hi
      have htotal : A * B - p i * q i ≤ ∑ j, (A * B - p j * q j) :=
        Finset.single_le_sum (fun j _ => sub_nonneg.mpr ((abs_le.mp (hpoint j)).2))
          (Finset.mem_univ i)
      rw [Finset.sum_sub_distrib, hsum] at htotal
      exact Or.inl (by omega)

end FixedGridQuantization.Scalar
