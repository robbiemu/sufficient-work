module

public import GaugeFloors.Rotations.Spectrum
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/-! Appendix A's finite alphabet. Both inclusions in the 15-profile table are checked on integer
products. The casting lemmas identify the exhaustive integer inputs with the real ternary factors. -/

@[expose] public section

namespace GaugeFloors

open Matrix FixedGridQuantization

abbrev Profile := ℤ × ℤ

/-- The non-maximum profiles, in manuscript table order. -/
def reducedProfiles : List Profile :=
  [(0,0), (1,0), (2,0), (2,1), (3,1), (4,0), (4,2), (5,0),
   (6,1), (6,2), (7,1), (8,0), (8,4), (10,0)]

def maximumProfile : Profile := (16,0)

def allProfiles : List Profile := maximumProfile :: reducedProfiles

/-- Intrinsic profile of a real representative in the finite alphabet. -/
def HasProfile (Z : M₂) (p : Profile) : Prop :=
  energy Z = (p.1 : ℝ) ∧ |Z.det| = (p.2 : ℝ)

noncomputable def siteMajor (p : Profile) : ℝ :=
  (Real.sqrt ((p.1 : ℝ) + 2 * p.2) + Real.sqrt ((p.1 : ℝ) - 2 * p.2)) / 2

noncomputable def siteMinor (p : Profile) : ℝ :=
  (Real.sqrt ((p.1 : ℝ) + 2 * p.2) - Real.sqrt ((p.1 : ℝ) - 2 * p.2)) / 2

noncomputable def siteLoss (m d : ℝ) (p : Profile) : ℝ :=
  (m - siteMajor p)^2 + (d - siteMinor p)^2

theorem HasProfile.spectrum {Z : M₂} {p : Profile} (hp : HasProfile Z p) :
    major Z = siteMajor p ∧ minor Z = siteMinor p := by
  obtain ⟨hd, hm, he, hdet⟩ := hasSpectrum Z
  obtain ⟨hpE, hpD⟩ := hp
  have hplus : (p.1 : ℝ) + 2 * p.2 = (major Z + minor Z)^2 := by nlinarith
  have hminus : (p.1 : ℝ) - 2 * p.2 = (major Z - minor Z)^2 := by nlinarith
  unfold siteMajor siteMinor
  rw [hplus, hminus, Real.sqrt_sq (by linarith), Real.sqrt_sq (by linarith)]
  constructor <;> ring

private structure CodeArray where
  a : ℤ
  b : ℤ
  c : ℤ
  d : ℤ
deriving DecidableEq

private def digits : List ℤ := [-1, 0, 1]

private def codeInputs : List CodeArray := do
  let a ← digits
  let b ← digits
  let c ← digits
  let d ← digits
  return ⟨a, b, c, d⟩

private def CodeArray.mul (u v : CodeArray) : CodeArray :=
  ⟨u.a*v.a + u.b*v.c, u.a*v.b + u.b*v.d, u.c*v.a + u.d*v.c, u.c*v.b + u.d*v.d⟩

private def CodeArray.profile (z : CodeArray) : Profile :=
  (z.a^2 + z.b^2 + z.c^2 + z.d^2, |z.a*z.d-z.b*z.c|)

private def CodeArray.toReal (u : CodeArray) : M₂ :=
  !![(u.a : ℝ), (u.b : ℝ); (u.c : ℝ), (u.d : ℝ)]

private theorem mem_codeInputs (u : CodeArray) :
    u ∈ codeInputs ↔ u.a ∈ digits ∧ u.b ∈ digits ∧ u.c ∈ digits ∧ u.d ∈ digits := by
  cases u
  simp [codeInputs, List.bind_eq_flatMap]

private theorem digits_real (k : ℤ) (h : k ∈ digits) :
    (k : ℝ) = -1 ∨ (k : ℝ) = 0 ∨ (k : ℝ) = 1 := by
  simp [digits] at h
  rcases h with rfl | rfl | rfl <;> norm_num

private theorem ternary_to_digit (x : ℝ) (h : x = -1 ∨ x = 0 ∨ x = 1) :
    ∃ k ∈ digits, (k : ℝ) = x := by
  rcases h with rfl | rfl | rfl
  · exact ⟨-1, by decide, by norm_num⟩
  · exact ⟨0, by decide, by norm_num⟩
  · exact ⟨1, by decide, by norm_num⟩

private theorem code_to_real {u : CodeArray} (hu : u ∈ codeInputs) : TernaryMatrix u.toReal := by
  obtain ⟨ha, hb, hc, hd⟩ := (mem_codeInputs u).mp hu
  intro i j
  fin_cases i <;> fin_cases j
  · exact digits_real _ ha
  · exact digits_real _ hb
  · exact digits_real _ hc
  · exact digits_real _ hd

private theorem real_to_code {U : M₂} (hU : TernaryMatrix U) :
    ∃ u ∈ codeInputs, u.toReal = U := by
  obtain ⟨a, ha, ra⟩ := ternary_to_digit _ (hU 0 0)
  obtain ⟨b, hb, rb⟩ := ternary_to_digit _ (hU 0 1)
  obtain ⟨c, hc, rc⟩ := ternary_to_digit _ (hU 1 0)
  obtain ⟨d, hd, rd⟩ := ternary_to_digit _ (hU 1 1)
  refine ⟨⟨a,b,c,d⟩, (mem_codeInputs _).mpr ⟨ha,hb,hc,hd⟩, ?_⟩
  ext i j
  fin_cases i <;> fin_cases j
  · exact ra
  · exact rb
  · exact rc
  · exact rd

private theorem code_product_profile (u v : CodeArray) :
    HasProfile (u.toReal * v.toReal) (u.mul v).profile := by
  constructor
  · simp [energy_entries, CodeArray.toReal, CodeArray.mul, CodeArray.profile]
  · simp [Matrix.det_fin_two, CodeArray.toReal, CodeArray.mul, CodeArray.profile]

set_option maxRecDepth 16384 in
set_option maxHeartbeats 2000000 in
private theorem all_products_checked :
    codeInputs.all (fun u ↦ codeInputs.all (fun v ↦ decide ((u.mul v).profile ∈ allProfiles))) =
      true := by decide +kernel

set_option maxRecDepth 16384 in
set_option maxHeartbeats 2000000 in
private theorem all_profiles_hit :
    allProfiles.all (fun p ↦ codeInputs.any (fun u ↦
      codeInputs.any (fun v ↦ decide ((u.mul v).profile = p)))) = true := by decide +kernel

/-- Every real ternary product is classified, including products with singular factors. -/
theorem product_alphabet_profile {Z : M₂} (hz : ProductAlphabet (k := Fin 2) Z) :
    ∃ p ∈ allProfiles, HasProfile Z p := by
  obtain ⟨U, V, hU, hV, rfl⟩ := hz
  obtain ⟨u, hu, rfl⟩ := real_to_code hU
  obtain ⟨v, hv, rfl⟩ := real_to_code hV
  have h : ∀ a ∈ codeInputs, ∀ b ∈ codeInputs, (a.mul b).profile ∈ allProfiles := by
    simpa only [List.all_eq_true, decide_eq_true_eq] using all_products_checked
  exact ⟨_, h u hu v hv, code_product_profile u v⟩

/-- Every listed profile has a real ternary product witness, giving the converse inclusion. -/
theorem profile_mem_iff (p : Profile) :
    p ∈ allProfiles ↔ ∃ Z, ProductAlphabet (k := Fin 2) Z ∧ HasProfile Z p := by
  constructor
  · intro hp
    have h : ∀ q ∈ allProfiles, ∃ u ∈ codeInputs, ∃ v ∈ codeInputs, (u.mul v).profile = q := by
      simpa only [List.all_eq_true, List.any_eq_true, decide_eq_true_eq] using all_profiles_hit
    obtain ⟨u, hu, v, hv, rfl⟩ := h p hp
    exact ⟨_, ⟨u.toReal, v.toReal, code_to_real hu, code_to_real hv, rfl⟩,
      code_product_profile u v⟩
  · rintro ⟨Z, hz, hp⟩
    obtain ⟨q, hq, h⟩ := product_alphabet_profile hz
    have he : (p.1 : ℝ) = q.1 := hp.1.symm.trans h.1
    have hd : (p.2 : ℝ) = q.2 := hp.2.symm.trans h.2
    have he' : p.1 = q.1 := by exact_mod_cast he
    have hd' : p.2 = q.2 := by exact_mod_cast hd
    exact (Prod.ext he' hd') ▸ hq

end GaugeFloors
