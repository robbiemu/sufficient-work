module

public import GaugeFloors.EndpointCoupling.ProbabilityUpper
import Mathlib.Data.Fintype.Lattice
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity

/-! The dominant-mode argument for the identity event under independent factor rounding. -/

@[expose] public section

namespace GaugeFloors.Stochastic

variable {Ω Λ : Type*} [Fintype Ω] [Fintype Λ]

noncomputable def Law.prob (μ : Law Ω) (event : Ω → Prop) [DecidablePred event] : ℝ :=
  μ.expect fun a ↦ if event a then 1 else 0

theorem Law.prob_nonneg (μ : Law Ω) (event : Ω → Prop) [DecidablePred event] :
    0 ≤ μ.prob event := by
  rw [← μ.expect_const 0]
  apply μ.expect_mono
  intro a
  split <;> norm_num

theorem Law.prob_compl (μ : Law Ω) (event : Ω → Prop) [DecidablePred event] :
    μ.prob (fun a ↦ ¬event a) = 1 - μ.prob event := by
  calc
    _ = μ.expect (fun a ↦ 1 - (if event a then 1 else 0)) := by
      unfold Law.prob
      congr 1
      funext a
      by_cases h : event a <;> simp [h]
    _ = _ := by rw [μ.expect_sub, μ.expect_const, Law.prob]

theorem Law.expect_bound_on_event (μ : Law Ω) (event : Ω → Prop) [DecidablePred event]
    (f : Ω → ℝ) {b c : ℝ} (hb : ∀ a, event a → f a ≤ b)
    (hc : ∀ a, ¬event a → f a ≤ c) :
    μ.expect f ≤ μ.prob event * b + (1-μ.prob event)*c := by
  calc
    _ ≤ μ.expect (fun a ↦ (if event a then 1 else 0) * b + (if ¬event a then 1 else 0)*c) := by
      apply μ.expect_mono
      intro a
      by_cases he : event a
      · simpa [he] using hb a he
      · simpa [he] using hc a he
    _ = _ := by
      simp_rw [mul_comm _ b, mul_comm _ c]
      rw [μ.expect_add, μ.expect_smul, μ.expect_smul]
      change b * μ.prob event + c * μ.prob (fun a ↦ ¬event a) = _
      rw [μ.prob_compl]

noncomputable def identityProbability {μ : Law Ω} {ν : Law Λ}
    (U : Ω → Plane ℤ) (V : Λ → Plane ℤ) : ℝ :=
  μ.expect fun a ↦ ν.prob fun b ↦ U a * V b = 1

private theorem inverse_unique_right {A B C : Plane ℤ} (hB : A*B = 1) (hC : A*C = 1) : B = C := by
  calc
    B = B*(A*C) := by rw [hC, mul_one]
    _ = (B*A)*C := (mul_assoc ..).symm
    _ = C := by rw [mul_eq_one_comm.mp hB, one_mul]

private theorem inverse_unique_left {A B C : Plane ℤ} (hA : A*C = 1) (hB : B*C = 1) : A = B :=
  inverse_unique_right (mul_eq_one_comm.mp hA) (mul_eq_one_comm.mp hB)

private theorem law_has_atom (μ : Law Ω) : Nonempty Ω := by
  by_contra h
  let _ : IsEmpty Ω := not_nonempty_iff.mp h
  simpa using μ.total

private theorem conditional_identity {ν : Law Λ} (V : Λ → Plane ℤ) (A : Plane ℤ)
    {b : Λ} (hb : A*V b = 1) :
    ν.prob (fun c ↦ A*V c = 1) = ν.prob (fun c ↦ V c = V b) := by
  unfold Law.prob
  congr 1
  funext c
  have he : A*V c = 1 ↔ V c = V b := ⟨fun hc ↦ inverse_unique_right hc hb, fun hc ↦ hc ▸ hb⟩
  simp [he]

private theorem conditional_le_mode {ν : Law Λ} (V : Λ → Plane ℤ) (A : Plane ℤ)
    (b : Λ) (hmode : ∀ c, ν.prob (fun d ↦ V d = V c) ≤ ν.prob (fun d ↦ V d = V b)) :
    ν.prob (fun c ↦ A*V c = 1) ≤ ν.prob (fun c ↦ V c = V b) := by
  by_cases he : ∃ c, A*V c = 1
  · obtain ⟨c, hc⟩ := he
    rw [conditional_identity V A hc]
    exact hmode c
  · have hz : ν.prob (fun c ↦ A*V c = 1) = 0 := by
      simp [Law.prob, fun c ↦ not_exists.mp he c, ν.expect_const]
    rw [hz]
    exact ν.prob_nonneg _

theorem identityProbability_swap {μ : Law Ω} {ν : Law Λ}
    (U : Ω → Plane ℤ) (V : Λ → Plane ℤ) :
    identityProbability (μ := μ) (ν := ν) U V = identityProbability (μ := ν) (ν := μ) V U := by
  unfold identityProbability Law.prob Law.expect
  simp_rw [Finset.mul_sum]
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro b _
  apply Finset.sum_congr rfl
  intro a _
  by_cases h : U a*V b = 1
  · simp [h, mul_eq_one_comm.mp h, mul_comm]
  · have h' : V b*U a ≠ 1 := fun he ↦ h (mul_eq_one_comm.mp he)
    simp [h, h']

/-- The identity event is bounded by either modal code mass. If the two modes
are inverses, the matched modal and matched complementary masses bound it. If
they are not inverses, the crossed masses bound it. -/
theorem identityProbability_modes (μ : Law Ω) (ν : Law Λ) (U : Ω → Plane ℤ) (V : Λ → Plane ℤ) :
    ∃ a : Ω, ∃ b : Λ,
      let g := μ.prob (fun a' ↦ U a' = U a)
      let h := ν.prob (fun b' ↦ V b' = V b)
      let w := identityProbability (μ := μ) (ν := ν) U V
      w ≤ g ∧ w ≤ h ∧
      (U a*V b = 1 → w ≤ g*h+(1-g)*(1-h)) ∧
      (U a*V b ≠ 1 → w ≤ g*(1-h)+(1-g)*h) := by
  let _ := law_has_atom μ
  let _ := law_has_atom ν
  obtain ⟨a, ha⟩ := Finite.exists_max (fun a : Ω ↦ μ.prob (fun a' ↦ U a' = U a))
  obtain ⟨b, hb⟩ := Finite.exists_max (fun b : Λ ↦ ν.prob (fun b' ↦ V b' = V b))
  let w := identityProbability (μ := μ) (ν := ν) U V
  let g := μ.prob (fun a' ↦ U a' = U a)
  let h := ν.prob (fun b' ↦ V b' = V b)
  let f (a' : Ω) := ν.prob (fun b' ↦ U a'*V b' = 1)
  have wf : w = μ.expect f := rfl
  have wh (a' : Ω) : f a' ≤ h := conditional_le_mode V (U a') b hb
  have opposite {a' : Ω} (he : U a'*V b ≠ 1) : f a' ≤ 1-h := by
    change _ ≤ 1-ν.prob (fun b' ↦ V b' = V b)
    rw [← ν.prob_compl]
    apply ν.expect_mono
    intro b'
    by_cases hb' : U a'*V b' = 1
    · have hne : V b' ≠ V b := fun hEq ↦ he (hEq ▸ hb')
      simp [hb', hne]
    · by_cases hEq : V b' = V b <;> simp [hb', hEq, he]
  refine ⟨a, b, ?_, ?_, ?_, ?_⟩
  · change w ≤ g
    rw [show w = _ from identityProbability_swap U V, identityProbability, ← ν.expect_const g]
    exact ν.expect_mono fun b' ↦ conditional_le_mode U (V b') a ha
  · change w ≤ h
    rw [wf, ← μ.expect_const h]
    exact μ.expect_mono wh
  · intro hmatch
    change w ≤ g*h+(1-g)*(1-h)
    rw [wf]
    apply μ.expect_bound_on_event (fun a' ↦ U a' = U a) f (fun a' _ ↦ wh a')
    intro a' hne
    exact opposite (fun he ↦ hne (inverse_unique_left he hmatch))
  · intro hmismatch
    change w ≤ g*(1-h)+(1-g)*h
    rw [wf]
    apply μ.expect_bound_on_event (fun a' ↦ U a' = U a) f ?_ (fun a' _ ↦ wh a')
    intro a' he
    exact opposite (he.symm ▸ hmismatch)

/-- A dominant ternary code constrains the coefficients of its unrounded factor.
The bound on modal zeros controls clipping as well. -/
def ModalBounds (X : Plane ℝ) (A : Plane ℤ) (g : ℝ) : Prop :=
  ∀ i j, (A i j = 0 → |X i j| ≤ 1-g) ∧
    (A i j = 1 → g ≤ X i j) ∧ (A i j = -1 → X i j ≤ -g)

theorem modalBounds_of_rounding {μ : Law Ω} {X : Plane ℝ} (U : Rounding μ X) (a : Ω)
    {g : ℝ} (hg : 0 < g) (hm : μ.prob (fun a' ↦ U.code a' = U.code a) = g) :
    ModalBounds X (U.code a) g := by
  intro i j
  have hr (b : Ω) : |(U.code b i j : ℝ)| ≤ 1 := by
    rcases EndpointCoupling.roundedCode_ternary U b i j with h | h | h <;> norm_num [h]
  have hlow (hn : U.code a i j ≠ 0) : g ≤ |X i j| := by
    rw [← hm]
    have point (b : Ω) : (if U.code b = U.code a then (1 : ℝ) else 0) ≤ |(U.code b i j : ℝ)| := by
      by_cases he : U.code b = U.code a
      · rcases EndpointCoupling.roundedCode_ternary U a i j with h | h | h
        · norm_num [he, h]
        · exact (hn h).elim
        · norm_num [he, h]
      · simp [he, abs_nonneg]
    have hle := μ.expect_mono point
    rw [EndpointCoupling.expected_abs_code] at hle
    exact hle.trans (min_le_right _ _)
  refine ⟨?_, ?_, ?_⟩
  · intro hzero
    have hupper : min 1 |X i j| ≤ 1-g := by
      rw [← hm, ← μ.prob_compl, ← EndpointCoupling.expected_abs_code U i j]
      apply μ.expect_mono
      intro b
      by_cases he : U.code b = U.code a
      · simp [he, hzero]
      · simpa [he] using hr b
    by_contra! h
    have hbad : 1-g < min 1 |X i j| := lt_min (by linarith) h
    exact (not_lt_of_ge hupper) hbad
  · intro he
    have hs : 0 < X i j := by simpa [Adjacent, he] using U.adjacent a i j
    simpa [abs_of_pos hs] using hlow (by rw [he]; decide)
  · intro he
    have hs : X i j < 0 := by simpa [Adjacent, he] using U.adjacent a i j
    have hl := hlow (by rw [he]; decide)
    rw [abs_of_neg hs] at hl
    linarith

end GaugeFloors.Stochastic
