module

public import FixedGridQuantization.Ternary
public import Mathlib.Analysis.Real.Sqrt
import Mathlib.Data.Fintype.Lattice
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Positive channel floors and the exact open endpoint rounding cell. -/

@[expose] public section

open scoped BigOperators

namespace FixedGridQuantization

variable {m k n : Type*}

def Above (A : Matrix m n ℝ) (s : ℝ) : Prop :=
  ∀ i j, s < A i j

def ChannelAbove (X : Matrix m k ℝ) (Y : Matrix k n ℝ) (t : ℝ) : Prop :=
  ∀ i j l, t < X i j * Y j l

/-- Within each inner channel a positive scaling of its column and reciprocal
scaling of its row preserve the exact product and clear both thresholds. -/
theorem rescaleToEndpoints [Fintype m] [Fintype k] [Fintype n] [Nonempty m] [Nonempty n]
    (X : Matrix m k ℝ) (Y : Matrix k n ℝ) (τX τY : ℝ) (hτX : 0 < τX) (hτY : 0 < τY)
    (hX : Above X 0) (hY : Above Y 0) (hfloor : ChannelAbove X Y (τX * τY)) :
    ∃ (P : Matrix m k ℝ) (Q : Matrix k n ℝ), P * Q = X * Y ∧ Above P τX ∧ Above Q τY := by
  classical
  have hxmin (j : k) : ∃ i, ∀ l, X i j ≤ X l j := Finite.exists_min (fun i ↦ X i j)
  have hymin (j : k) : ∃ l, ∀ i, Y j l ≤ Y j i := Finite.exists_min (fun l ↦ Y j l)
  choose iX hiX using hxmin
  choose iY hiY using hymin
  let x (j : k) := X (iX j) j
  let y (j : k) := Y j (iY j)
  have hx (j : k) : 0 < x j := hX _ _
  have hy (j : k) : 0 < y j := hY _ _
  have hlim (j : k) : τX / x j < y j / τY := by
    apply (div_lt_div_iff₀ (hx j) hτY).2
    simpa only [mul_comm (y j) (x j)] using hfloor (iX j) j (iY j)
  let s (j : k) := (τX / x j + y j / τY) / 2
  have hslo (j : k) : τX / x j < s j := by dsimp [s]; linarith [hlim j]
  have hshi (j : k) : s j < y j / τY := by dsimp [s]; linarith [hlim j]
  have hs (j : k) : 0 < s j := (div_pos hτX (hx j)).trans (hslo j)
  let P : Matrix m k ℝ := Matrix.of fun i j ↦ s j * X i j
  let Q : Matrix k n ℝ := Matrix.of fun j l ↦ Y j l / s j
  refine ⟨P, Q, ?_, ?_, ?_⟩
  · ext i l
    rw [Matrix.mul_apply, Matrix.mul_apply]
    refine Finset.sum_congr rfl fun j _ ↦ ?_
    change s j * X i j * (Y j l / s j) = X i j * Y j l
    field_simp [(hs j).ne']
  · intro i j
    change τX < s j * X i j
    exact ((div_lt_iff₀ (hx j)).mp (hslo j)).trans_le
      (mul_le_mul_of_nonneg_left (hiX j i) (hs j).le)
  · intro j l
    change τY < Y j l / s j
    apply (lt_div_iff₀ (hs j)).mpr
    rw [mul_comm]
    exact ((lt_div_iff₀ hτY).mp (hshi j)).trans_le (hiY j l)

theorem endpointProduct_iff [Fintype m] [Fintype k] [Fintype n] [Nonempty m] [Nonempty n]
    (K : Matrix m n ℝ) (τX τY : ℝ) (hτX : 0 < τX) (hτY : 0 < τY) :
    (∃ (P : Matrix m k ℝ) (Q : Matrix k n ℝ), P * Q = K ∧ Above P τX ∧ Above Q τY) ↔
    (∃ (X : Matrix m k ℝ) (Y : Matrix k n ℝ), X * Y = K ∧ Above X 0 ∧ Above Y 0 ∧
      ChannelAbove X Y (τX * τY)) := by
  constructor
  · rintro ⟨P, Q, hK, hP, hQ⟩
    refine ⟨P, Q, hK, fun i j ↦ hτX.trans (hP i j), fun j l ↦ hτY.trans (hQ j l), ?_⟩
    intro i j l
    calc
      _ < P i j * τY := mul_lt_mul_of_pos_right (hP i j) hτY
      _ < _ := mul_lt_mul_of_pos_left (hQ j l) (hτX.trans (hP i j))
  · rintro ⟨X, Y, hK, hX, hY, hfloor⟩
    obtain ⟨P, Q, hpq, hp, hq⟩ := rescaleToEndpoints X Y τX τY hτX hτY hX hY hfloor
    exact ⟨P, Q, hpq.trans hK, hp, hq⟩

noncomputable def allMaximum (n : Type*) [Fintype n] : Matrix n n ℝ :=
  Matrix.of fun _ _ ↦ Fintype.card n

private theorem ternary_mul_le_one (x y : ℝ) : ternary x * ternary y ≤ 1 := by
  rcases ternary_mem x with h | h | h <;> rcases ternary_mem y with h' | h' | h' <;>
    rw [h, h'] <;> norm_num

theorem roundedChannel_unit_of_saturated_entry {m k n : Type*} [Fintype k]
    {X : Matrix m k ℝ} {Y : Matrix k n ℝ} (i : m) (j : k) (l : n)
    (h : (roundMatrix X * roundMatrix Y) i l = Fintype.card k) :
    ternary (X i j) * ternary (Y j l) = 1 := by
  have hsum : ∑ r, ternary (X i r) * ternary (Y r l) = ∑ _ : k, (1 : ℝ) := by
    simpa [Matrix.mul_apply] using h
  have hle (r : k) : ternary (X i r) * ternary (Y r l) ≤ 1 := ternary_mul_le_one _ _
  by_contra hne
  exact (Finset.sum_lt_sum (fun r _ ↦ hle r) ⟨j, Finset.mem_univ _, lt_of_le_of_ne (hle j) hne⟩).ne hsum

private theorem roundedChannel_unit [Fintype n] {X Y : Matrix n n ℝ}
    (h : roundMatrix X * roundMatrix Y = allMaximum n) (i j l : n) :
    ternary (X i j) * ternary (Y j l) = 1 :=
  roundedChannel_unit_of_saturated_entry i j l (by rw [h]; rfl)

/-- A saturated positive symbol can always be normalized by inner signs. -/
theorem allMaximum_iff_positiveFactors [Fintype n] [Nonempty n] (K : Matrix n n ℝ) :
    Attainable K (allMaximum n) ↔
      ∃ (X Y : Matrix n n ℝ), X * Y = K ∧ Above X (1 / 2) ∧ Above Y (1 / 2) := by
  constructor
  · rintro ⟨X, Y, hK, hr⟩
    classical
    let i₀ : n := Classical.choice inferInstance
    let s (j : n) := ternary (X i₀ j)
    have hs_nonzero (j : n) : s j ≠ 0 := by
      intro hz
      have h := roundedChannel_unit hr i₀ j i₀
      change s j * _ = 1 at h
      rw [hz, zero_mul] at h
      exact zero_ne_one h
    have hs (j : n) : s j = -1 ∨ s j = 1 := by
      rcases ternary_mem (X i₀ j) with h | h | h
      · exact Or.inl h
      · exact False.elim (hs_nonzero j h)
      · exact Or.inr h
    have hs_sq (j : n) : s j * s j = 1 := by
      rcases hs j with h | h <;> rw [h] <;> norm_num
    have hY (j l : n) : ternary (Y j l) = s j := by
      calc
        _ = (s j * s j) * ternary (Y j l) := by rw [hs_sq, one_mul]
        _ = s j := by
          rw [mul_assoc, show s j * ternary (Y j l) = 1 from roundedChannel_unit hr i₀ j l,
            mul_one]
    have hX (i j : n) : ternary (X i j) = s j := by
      have h := roundedChannel_unit hr i j i₀
      rw [hY] at h
      calc
        _ = ternary (X i j) * (s j * s j) := by rw [hs_sq, mul_one]
        _ = s j := by rw [← mul_assoc, h, one_mul]
    have hscaled (x ε : ℝ) (hε : ε = -1 ∨ ε = 1) (hx : ternary x = ε) :
        1 / 2 < ε * x := by
      rcases hε with rfl | rfl
      · have hn := (ternary_eq_neg_one_iff x).mp hx
        linarith
      · simpa using (ternary_eq_one_iff x).mp hx
    refine ⟨Matrix.of (fun i j ↦ s j * X i j), Matrix.of (fun j l ↦ s j * Y j l), ?_,
      fun i j ↦ hscaled _ _ (hs j) (hX i j), fun j l ↦ hscaled _ _ (hs j) (hY j l)⟩
    rw [← hK]
    ext i l
    rw [Matrix.mul_apply, Matrix.mul_apply]
    refine Finset.sum_congr rfl fun j _ ↦ ?_
    change (s j * X i j) * (s j * Y j l) = _
    calc
      _ = (s j * s j) * (X i j * Y j l) := by ring
      _ = _ := by rw [hs_sq, one_mul]
  · rintro ⟨X, Y, hK, hX, hY⟩
    refine ⟨X, Y, hK, ?_⟩
    ext i l
    simp only [Matrix.mul_apply, roundMatrix_apply, allMaximum, Matrix.of_apply]
    simp [(fun j ↦ (ternary_eq_one_iff _).mpr (hX i j)), (fun j ↦ (ternary_eq_one_iff _).mpr (hY j l))]

theorem allMaximum_iff_channelFloor [Fintype n] [Nonempty n] (K : Matrix n n ℝ) :
    Attainable K (allMaximum n) ↔
      ∃ (X Y : Matrix n n ℝ), X * Y = K ∧ Above X 0 ∧ Above Y 0 ∧ ChannelAbove X Y (1 / 4) := by
  rw [allMaximum_iff_positiveFactors]
  convert endpointProduct_iff (k := n) K (1 / 2) (1 / 2) (by norm_num) (by norm_num) using 2
  norm_num

end FixedGridQuantization
