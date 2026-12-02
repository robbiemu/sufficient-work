module

public import GaugeFloors.Singular.Orbit
public import GaugeFloors.Singular.Charts
public import GaugeFloors.Singular.Maximum
public import GaugeFloors.Atlas.InRange
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Deterministic planar attainment for the actual supplied factors in every
singular rank pattern, including a vanishing product of nonzero factors. -/

@[expose] public section

namespace GaugeFloors.Singular

open Matrix FixedGridQuantization Atlas

private theorem minor_of_det_zero {K : M₂} (hk : K.det = 0) : minor K = 0 := by
  obtain ⟨hd,hm,_,hprod⟩ := hasSpectrum K
  rw [hk, abs_zero] at hprod
  rcases mul_eq_zero.mp hprod with h | h
  · linarith
  · exact h

/-- Rescale the supplied factors reciprocally until the entire left code is
zero. This covers all ranks, including two nonzero factors with zero product. -/
theorem zero_product_output {A B : M₂} (h : A*B = 0) : SuppliedOutput A B 0 0 := by
  obtain ⟨ij,hmax⟩ := Finite.exists_max (fun c : Fin 2 × Fin 2 ↦ |A c.1 c.2|)
  let a := |A ij.1 ij.2|
  have ha : 0 ≤ a := abs_nonneg _
  let c := 1/(2*(1+a))
  have hc : 0 < c := by dsimp [c]; positivity
  let G : M₂ := c • 1
  have hu : IsUnit G.det := isUnit_iff_ne_zero.mpr (by simp [G, hc.ne'])
  have hleft : roundMatrix (A*G) = 0 := by
    rw [show A*G = c • A by simp [G]]
    ext i j
    apply (ternary_eq_zero_iff _).mpr
    change -(1/2 : ℝ) ≤ c*A i j ∧ c*A i j ≤ 1/2
    apply abs_le.mp
    rw [abs_mul, abs_of_pos hc]
    have hbound : |A i j| ≤ a := hmax (i,j)
    change 1/(2*(1+a))*|A i j| ≤ 1/2
    rw [one_div, inv_mul_eq_div]
    apply (div_le_iff₀ (by positivity)).mpr
    linarith
  exact ⟨1,1,G,hu,by simp [h],by simp [hleft]⟩

theorem zero_product_attained {A B : M₂} (h : A*B = 0) : 0 ∈ suppliedLosses A B :=
  ⟨0,0,zero_product_output h,by simp [matrixLoss]⟩

private theorem left_chart {m : ℝ} (hm : 0 ≤ m) {p : Profile} (hp : p ∈ allProfiles)
    (hne : ∀ q ∈ allProfiles, siteLoss m 0 p ≤ siteLoss m 0 q) (singularLeft : Bool) :
    ∃ X Y : M₂, (X.det = 0 ↔ singularLeft = true) ∧ Y.det = 0 ∧ HasSpectrum (X*Y) m 0 ∧
      HasProfile (roundMatrix X*roundMatrix Y) p ∧
      matrixLoss (X*Y) (roundMatrix X*roundMatrix Y) = siteLoss m 0 p := by
  rcases List.mem_cons.mp hp with hp | hp
  · subst p
    exact maximum_left_chart (hne _ (by decide)) singularLeft
  · obtain ⟨i,rfl⟩ := row_of_mem hp
    have hc : OnReducedCell m 0 (profile i) := ⟨hp,fun q hq ↦ hne q (List.mem_cons_of_mem _ hq)⟩
    cases singularLeft
    · obtain ⟨X,Y,hX,hY,hs,hp',hl⟩ := invertible_left_chart hm hc
      exact ⟨X,Y,by simp [hX],hY,hs,hp',hl⟩
    · obtain ⟨X,Y,hX,hY,hs,hp',hl⟩ := singular_chart hm hc
      exact ⟨X,Y,by simp [hX],hY,hs,hp',hl⟩

private theorem transpose_spectrum {K : M₂} {m d : ℝ} (h : HasSpectrum K m d) :
    HasSpectrum Kᵀ m d := by
  refine ⟨h.1,h.2.1,?_,by simpa using h.2.2.2⟩
  rw [h.2.2.1]
  simp only [energy_entries, Matrix.transpose_apply]
  ring

private theorem transpose_loss (K Z : M₂) : matrixLoss Kᵀ Zᵀ = matrixLoss K Z := by
  simp [matrixLoss, Fin.sum_univ_two]
  ring

private theorem transpose_profile {Z : M₂} {p : Profile} (h : HasProfile Z p) : HasProfile Zᵀ p := by
  refine ⟨?_,by simpa using h.2⟩
  rw [← h.1]
  simp only [energy_entries, Matrix.transpose_apply]
  ring

private theorem zero_profile_of_zero_loss {p : Profile} (hp : p ∈ allProfiles)
    (hl : siteLoss 0 0 p = 0) : HasProfile (0 : M₂) p := by
  obtain ⟨Z,_,hZ⟩ := (profile_mem_iff p).mp hp
  have hs := hasSpectrum Z
  have hsum : (major Z)^2 + (minor Z)^2 = 0 := by
    simpa only [siteLoss,zero_sub,neg_sq,← hZ.spectrum.1,← hZ.spectrum.2] using hl
  have hmaj : (major Z)^2 = 0 := by linarith only [hsum,sq_nonneg (minor Z),sq_nonneg (major Z)]
  have hz : major Z = 0 := by simpa using hmaj
  have ht : energy Z = 0 := hs.2.2.1.symm.trans hsum
  have hd : |Z.det| = 0 := by rw [← hs.2.2.2,hz,zero_mul]
  exact ⟨by simpa [energy_entries] using ht.symm.trans hZ.1,
    by simpa using hd.symm.trans hZ.2⟩

/-- Every minimizing profile, including each individual site of a tie, occurs
as the actual rounded product at spectral alignment in the supplied orbit. -/
theorem nearest_profile_realized (A B : M₂) (hk : (A*B).det = 0) {p : Profile}
    (hp : p ∈ allProfiles)
    (hne : ∀ q ∈ allProfiles, siteLoss (major (A*B)) (minor (A*B)) p ≤
      siteLoss (major (A*B)) (minor (A*B)) q) :
    ∃ T Z, SuppliedOutput A B T Z ∧ HasProfile Z p ∧
      matrixLoss T Z = siteLoss (major (A*B)) (minor (A*B)) p := by
  have hd := minor_of_det_zero hk
  rw [hd] at hne ⊢
  let m := major (A*B)
  have hm : 0 ≤ m := (hasSpectrum (A*B)).1.trans (hasSpectrum (A*B)).2.1
  by_cases hz : A*B = 0
  · have hm0 : m = 0 := (spectrum_iff.mp (show HasSpectrum (A*B) 0 0 by
      rw [hz]; norm_num [HasSpectrum, energy_entries])).1
    have hlo := hne (0,0) (by decide)
    change siteLoss m 0 p ≤ siteLoss m 0 (0,0) at hlo
    have h0 : siteLoss m 0 p = 0 := by
      rw [hm0] at hlo ⊢
      rw [show siteLoss 0 0 (0,0) = 0 by norm_num [siteLoss, siteMajor, siteMinor]] at hlo
      exact le_antisymm hlo (by unfold siteLoss; positivity)
    refine ⟨0,0,zero_product_output hz,zero_profile_of_zero_loss hp (hm0 ▸ h0),?_⟩
    change matrixLoss (0 : M₂) 0 = siteLoss m 0 p
    simp [matrixLoss,h0]
  have realize {X Y : M₂} (hX : A.det = 0 ↔ X.det = 0) (hY : B.det = 0 ↔ Y.det = 0)
      (hs : HasSpectrum (X*Y) m 0) (hp' : HasProfile (roundMatrix X*roundMatrix Y) p)
      (hl : matrixLoss (X*Y) (roundMatrix X*roundMatrix Y) = siteLoss m 0 p) :
      ∃ T Z, SuppliedOutput A B T Z ∧ HasProfile Z p ∧ matrixLoss T Z = siteLoss m 0 p :=
    ⟨_,_,output_of_rank_pattern (outerOrbit_iff_spectrum.mpr ⟨(spectrum_iff.mp hs).1,
      (spectrum_iff.mp hs).2.trans hd.symm⟩) hz hX hY,hp',hl⟩
  by_cases hb : B.det = 0
  · obtain ⟨X,Y,hX,hY,hs,hp',hl⟩ := left_chart hm hp hne (decide (A.det = 0))
    exact realize (by simpa using hX.symm) (by simp [hb,hY]) hs hp' hl
  · have ha : A.det = 0 := (mul_eq_zero.mp (Matrix.det_mul A B ▸ hk)).resolve_right hb
    obtain ⟨X,Y,hX,hY,hs,hp',hl⟩ := left_chart hm hp hne false
    have hX' : X.det ≠ 0 := by simpa using hX
    apply realize (X := Yᵀ) (Y := Xᵀ) (by simp [ha,hY]) (by simp [hb,hX'])
    · rw [← Matrix.transpose_mul]
      exact transpose_spectrum hs
    · change HasProfile ((roundMatrix Y)ᵀ*(roundMatrix X)ᵀ) p
      rw [← Matrix.transpose_mul]
      exact transpose_profile hp'
    · change matrixLoss (Yᵀ*Xᵀ) ((roundMatrix Y)ᵀ * (roundMatrix X)ᵀ) = _
      rw [← Matrix.transpose_mul, ← Matrix.transpose_mul, transpose_loss]
      exact hl

theorem nearest_profile_attained (A B : M₂) (hk : (A*B).det = 0) {p : Profile}
    (hp : p ∈ allProfiles)
    (hne : ∀ q ∈ allProfiles, siteLoss (major (A*B)) (minor (A*B)) p ≤
      siteLoss (major (A*B)) (minor (A*B)) q) :
    siteLoss (major (A*B)) (minor (A*B)) p ∈ suppliedLosses A B := by
  obtain ⟨T,Z,ho,_,he⟩ := nearest_profile_realized A B hk hp hne
  exact ⟨T,Z,ho,he⟩

/-- For every singular supplied product the attained minimum over its actual
orthogonal and inner gauges equals the minimum over the full spectral alphabet. -/
theorem supplied_spectral_minimum (A B : M₂) (hk : (A*B).det = 0) :
    ∃ e, IsLeast (suppliedLosses A B) e ∧ IsLeast (fullSpectralDistances (A*B)) e := by
  let K := A*B
  let f := siteLoss (major K) (minor K)
  have hn : allProfiles.toFinset.Nonempty := ⟨maximumProfile,by simp [allProfiles]⟩
  obtain ⟨p,hp,hm⟩ := allProfiles.toFinset.exists_min_image f hn
  have hp' : p ∈ allProfiles := List.mem_toFinset.mp hp
  have hmin (q : Profile) (hq : q ∈ allProfiles) := hm q (List.mem_toFinset.mpr hq)
  refine ⟨f p,⟨nearest_profile_attained A B hk hp' hmin,?_⟩,⟨⟨p,hp',rfl⟩,?_⟩⟩
  · rintro _ ⟨T,Z,⟨L,R,G,_,rfl,rfl⟩,rfl⟩
    let Z := roundMatrix ((L : M₂)*A*G) * roundMatrix (G⁻¹*(B*(R : M₂)ᵀ))
    obtain ⟨q,hq,hs⟩ := product_alphabet_profile (Z := Z)
      ⟨_,_,roundMatrix_ternary _,roundMatrix_ternary _,rfl⟩
    apply (hmin q hq).trans
    have horb : OuterOrbit K ((L : M₂)*K*(R : M₂)ᵀ) := ⟨L,R,rfl⟩
    simpa only [f,siteLoss,← hs.spectrum.1,← hs.spectrum.2] using orbit_spectral_lower_bound horb Z
  · rintro _ ⟨q,hq,rfl⟩
    exact hmin q hq

end GaugeFloors.Singular
