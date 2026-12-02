module

public import GaugeFloors.Rotations.Profiles
public import GaugeFloors.Rotations.Saturated
public import Mathlib.Data.Finset.Max
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum.RealSqrt

/-! The filtered spectral optimum reduces to the fourteen closed-cell attainment certificates.
The reduction retains all tied nearest sites and excludes the maximum at the threshold itself. -/

@[expose] public section

namespace GaugeFloors

open FixedGridQuantization

def OnReducedCell (m d : ℝ) (p : Profile) : Prop :=
  p ∈ reducedProfiles ∧ ∀ q ∈ reducedProfiles, siteLoss m d p ≤ siteLoss m d q

/-- A rounded factorization at spectral alignment for the stated profile. -/
def AlignedCode (K : M₂) (p : Profile) : Prop :=
  ∃ T Z, OuterOrbit K T ∧ Attainable T Z ∧ HasProfile Z p ∧
    matrixLoss T Z = siteLoss (major K) (minor K) p

noncomputable def retainedProfiles (K : M₂) : List Profile :=
  if 1 < Real.sqrt (major K) - Real.sqrt (minor K) then allProfiles else reducedProfiles

def attainableLosses (K : M₂) : Set ℝ :=
  {e | ∃ T Z, OuterOrbit K T ∧ Attainable T Z ∧ matrixLoss T Z = e}

def retainedDistances (K : M₂) : Set ℝ :=
  {e | ∃ p ∈ retainedProfiles K, siteLoss (major K) (minor K) p = e}

private theorem mem_retained_iff {K : M₂} {p : Profile} :
    p ∈ retainedProfiles K ↔ p ∈ reducedProfiles ∨
      p = maximumProfile ∧ 1 < Real.sqrt (major K) - Real.sqrt (minor K) := by
  unfold retainedProfiles
  split <;> simp_all [allProfiles, or_comm]

theorem aligned_maximum_profile {K : M₂}
    (h : 1 < Real.sqrt (major K) - Real.sqrt (minor K)) : AlignedCode K maximumProfile := by
  obtain ⟨horb, hatt, he⟩ := allMaximum_alignment h
  refine ⟨_, allMaximum (Fin 2), horb, hatt, ?_, ?_⟩
  · constructor <;> norm_num [maximumProfile, energy_entries, allMaximum, Matrix.det_fin_two]
  · norm_num [siteLoss, siteMajor, siteMinor, maximumProfile]
    exact he

/-- Every exact rounded loss dominates a retained profile. This already gives the filtered
lower bound before any of the fourteen non-maximum cell charts are used. -/
theorem retained_spectral_lower_bound {K T Z : M₂} (hT : OuterOrbit K T) (hZ : Attainable T Z) :
    ∃ p ∈ retainedProfiles K, HasProfile Z p ∧
      siteLoss (major K) (minor K) p ≤ matrixLoss T Z := by
  obtain ⟨p, hp, hz⟩ := product_alphabet_profile (attainable_mem_alphabet hZ)
  have hkeep : p ∈ retainedProfiles K := by
    rw [mem_retained_iff]
    obtain hp | hp := List.mem_cons.mp (show p ∈ maximumProfile :: reducedProfiles from hp)
    · subst p
      refine Or.inr ⟨rfl, (maximum_spectrum_iff_gap K).mp ⟨T, Z, hT, hZ, ?_⟩⟩
      refine ⟨by norm_num, by norm_num, ?_, ?_⟩
      · have he := hz.1
        norm_num [maximumProfile] at he
        linarith
      · have hd := hz.2
        norm_num [maximumProfile] at hd
        simp [hd]
    · exact Or.inl hp
  refine ⟨p, hkeep, hz, ?_⟩
  simpa only [siteLoss, ← hz.spectrum.1, ← hz.spectrum.2] using orbit_spectral_lower_bound hT Z

/-- Each nearest retained site attains its error if the reduced-cell chart implications hold.
This quantifies over ties, including ties at the maximum-site cutoff. -/
theorem nearest_retained_aligned_of_charts (K : M₂)
    (charts : ∀ p, OnReducedCell (major K) (minor K) p → AlignedCode K p)
    {p : Profile} (hp : p ∈ retainedProfiles K)
    (hne : ∀ q ∈ retainedProfiles K, siteLoss (major K) (minor K) p ≤ siteLoss (major K) (minor K) q) :
    AlignedCode K p := by
  rcases mem_retained_iff.mp hp with hp' | ⟨rfl, hgap⟩
  · exact charts p ⟨hp', fun q hq ↦ hne q (mem_retained_iff.mpr (Or.inl hq))⟩
  · exact aligned_maximum_profile hgap

/-- The deterministic minimum and least retained squared distance coincide and are both attained
as soon as the reduced spectral cells carry the prescribed aligned charts. -/
theorem filtered_spectral_minimum_of_charts (K : M₂)
    (charts : ∀ p, OnReducedCell (major K) (minor K) p → AlignedCode K p) :
    ∃ e, IsLeast (attainableLosses K) e ∧ IsLeast (retainedDistances K) e := by
  let sites := (retainedProfiles K).toFinset
  have hn : sites.Nonempty :=
    ⟨(0,0), List.mem_toFinset.mpr (mem_retained_iff.mpr (Or.inl (by decide)))⟩
  obtain ⟨p, hp, hmin⟩ := sites.exists_min_image (siteLoss (major K) (minor K)) hn
  have hp' : p ∈ retainedProfiles K := List.mem_toFinset.mp hp
  have hq q (hq' : q ∈ retainedProfiles K) := hmin q (List.mem_toFinset.mpr hq')
  obtain ⟨T, Z, hT, hZ, _, he⟩ := nearest_retained_aligned_of_charts K charts hp' hq
  refine ⟨_, ⟨⟨T, Z, hT, hZ, he⟩, ?_⟩, ⟨⟨p, hp', rfl⟩, ?_⟩⟩
  · rintro _ ⟨S, W, hS, hW, rfl⟩
    obtain ⟨q, hkeep, _, hlo⟩ := retained_spectral_lower_bound hS hW
    exact (hq q hkeep).trans hlo
  · rintro _ ⟨q, hkeep, rfl⟩
    exact hq q hkeep

end GaugeFloors
