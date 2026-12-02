module

public import GaugeFloors.Rotations.Spectrum
import FixedGridQuantization.FiniteTernary
import Mathlib.Data.Fintype.Pi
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

private def integerProfile (Z : Matrix (Fin 2) (Fin 2) ℤ) : Profile :=
  (∑ i, ∑ j, Z i j ^ 2, |Z.det|)

private theorem integerProfile_cast (Z : Matrix (Fin 2) (Fin 2) ℤ) :
    HasProfile (Z.map Int.cast) (integerProfile Z) := by
  constructor
  · simp [integerProfile, energy_entries, Fin.sum_univ_two, add_assoc]
  · simp [integerProfile, Matrix.det_fin_two]

private theorem code_product_profile (U V : TernaryDigits (Fin 2) (Fin 2)) :
    HasProfile (decodeTernary U * decodeTernary V)
      (integerProfile (decodeTernary U * decodeTernary V)) := by
  let X : Matrix (Fin 2) (Fin 2) ℤ := decodeTernary U
  let Y : Matrix (Fin 2) (Fin 2) ℤ := decodeTernary V
  have hmap : (X * Y).map (Int.castRingHom ℝ) =
      decodeTernary U * decodeTernary V := by
    rw [Matrix.map_mul (f := Int.castRingHom ℝ)]
    exact congrArg₂ (· * ·) (decodeTernary_map (Int.castRingHom ℝ) U)
      (decodeTernary_map (Int.castRingHom ℝ) V)
  rw [← hmap]
  exact integerProfile_cast (X * Y)

set_option maxRecDepth 32768 in
set_option maxHeartbeats 4000000 in
private theorem all_products_checked : ∀ U V : TernaryDigits (Fin 2) (Fin 2),
    integerProfile (decodeTernary U * decodeTernary V) ∈ allProfiles := by decide +kernel

set_option maxRecDepth 32768 in
set_option maxHeartbeats 4000000 in
private theorem all_profiles_hit :
    allProfiles.all (fun p ↦ decide (∃ U V : TernaryDigits (Fin 2) (Fin 2),
      integerProfile (decodeTernary U * decodeTernary V) = p)) = true := by decide +kernel

/-- Every real ternary product is classified, including products with singular factors. -/
theorem product_alphabet_profile {Z : M₂} (hz : ProductAlphabet (k := Fin 2) Z) :
    ∃ p ∈ allProfiles, HasProfile Z p := by
  obtain ⟨U, V, hU, hV, rfl⟩ := hz
  obtain ⟨d, rfl⟩ := exists_decodeTernary U hU
  obtain ⟨e, rfl⟩ := exists_decodeTernary V hV
  exact ⟨_, all_products_checked d e, code_product_profile d e⟩

/-- Every listed profile has a real ternary product witness, giving the converse inclusion. -/
theorem profile_mem_iff (p : Profile) :
    p ∈ allProfiles ↔ ∃ Z, ProductAlphabet (k := Fin 2) Z ∧ HasProfile Z p := by
  constructor
  · intro hp
    have h : ∀ q ∈ allProfiles, ∃ U V : TernaryDigits (Fin 2) (Fin 2),
        integerProfile (decodeTernary U * decodeTernary V) = q := by
      simpa only [List.all_eq_true, decide_eq_true_eq] using all_profiles_hit
    obtain ⟨U, V, rfl⟩ := h p hp
    exact ⟨_, ⟨decodeTernary U, decodeTernary V, decodeTernary_entry U, decodeTernary_entry V, rfl⟩,
      code_product_profile U V⟩
  · rintro ⟨Z, hz, hp⟩
    obtain ⟨q, hq, h⟩ := product_alphabet_profile hz
    have he : (p.1 : ℝ) = q.1 := hp.1.symm.trans h.1
    have hd : (p.2 : ℝ) = q.2 := hp.2.symm.trans h.2
    have he' : p.1 = q.1 := by exact_mod_cast he
    have hd' : p.2 = q.2 := by exact_mod_cast hd
    exact (Prod.ext he' hd') ▸ hq

end GaugeFloors
