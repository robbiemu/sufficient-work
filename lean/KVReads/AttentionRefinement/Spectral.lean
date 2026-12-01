module

public import KVReads.AttentionRefinement.Guard
public import KVReads.AttentionRefinement.SpectralCost
public import KVReads.AttentionRefinement.SpectralSubset

/-! Appendix A supplies a second key bound to the existing head guard at its
actual candidate. It uses the visible representatives and the same paged rows
as the key numerator in the output decomposition. -/

@[expose] public section

open Matrix
open scoped BigOperators

namespace KVReads.AttentionRefinement

variable {P D : Type*} {I : P → Type*} [Fintype P] [∀ c, Fintype (I c)] [Fintype D]

/-- Query-time Gram of the discrepancies `p c i - x`, with one radius per visible row. -/
noncomputable def keyGram (ρ : (c : P) → I c → ℝ)
    (p : (c : P) → I c → EuclideanSpace ℝ D) (x : EuclideanSpace ℝ D) : Matrix D D ℝ :=
  weightedGram (fun s : Sigma I ↦ ρ s.1 s.2) fun s ↦ ⇑(p s.1 s.2 - x)

omit [Fintype D] in
theorem keyGram_isHermitian (ρ : (c : P) → I c → ℝ)
    (p : (c : P) → I c → EuclideanSpace ℝ D) (x : EuclideanSpace ℝ D) :
    (keyGram ρ p x).IsHermitian := weightedGram_isHermitian _ _

/-- A Rayleigh upper bound on the query-time Gram certifies the paged key numerator. -/
theorem keyNumerator_le_spectral (w m ρ : (c : P) → I c → ℝ)
    (p : (c : P) → I c → EuclideanSpace ℝ D) (x : EuclideanSpace ℝ D)
    (hρ : ∀ c i, |w c i - m c i| ≤ ρ c i) {cap : ℝ} (hcap : RayleighUpper (keyGram ρ p x) cap) :
    ‖keyNumerator w m p x‖ ≤ Real.sqrt (mass ρ * cap) := by
  rw [keyNumerator_eq_sum_rows, mass, ← Fintype.sum_sigma']
  exact norm_weighted_key_le_of_rayleigh (fun s : Sigma I ↦ w s.1 s.2 - m s.1 s.2)
    (fun s ↦ ρ s.1 s.2) (fun s ↦ p s.1 s.2 - x) (fun s ↦ hρ s.1 s.2) hcap

/-- The manuscript's largest-eigenvalue inequality for the guard's own `keyNumerator`. -/
theorem keyNumerator_le_largestEigenvalue [DecidableEq D] [Nonempty D]
    (w m ρ : (c : P) → I c → ℝ) (p : (c : P) → I c → EuclideanSpace ℝ D)
    (x : EuclideanSpace ℝ D) (hρ : ∀ c i, |w c i - m c i| ≤ ρ c i) :
    ‖keyNumerator w m p x‖ ≤ Real.sqrt (mass ρ * largestEigenvalue (keyGram_isHermitian ρ p x)) :=
  keyNumerator_le_spectral w m ρ p x hρ ((rayleighUpper_iff_largestEigenvalue_le _ _).2 le_rfl)

variable {w m : (c : P) → I c → ℝ} {v p : (c : P) → I c → EuclideanSpace ℝ D}
variable {x : EuclideanSpace ℝ D}

/-- Tighten only the key term when a second bound applies to this certificate's numerator. -/
noncomputable def HeadCertificate.tightenKey (cert : HeadCertificate w m v p x) {newCap : ℝ}
    (hnew : ‖keyNumerator w m p x‖ ≤ newCap) : HeadCertificate w m v p x :=
  { cert with keyCap := min cert.keyCap newCap, key_le := le_min cert.key_le hnew }

/-- Keep the better certified key cap alongside the original represented and page caps. -/
noncomputable def HeadCertificate.withSpectralKey (cert : HeadCertificate w m v p x)
    (ρ : (c : P) → I c → ℝ) (hρ : ∀ c i, |w c i - m c i| ≤ ρ c i)
    {cap : ℝ} (hcap : RayleighUpper (keyGram ρ p x) cap) : HeadCertificate w m v p x :=
  cert.tightenKey (keyNumerator_le_spectral w m ρ p x hρ hcap)

/-- The subset bound can tighten the same key cap using only stored representative
norm bounds for rows outside the selected set. -/
noncomputable def HeadCertificate.withSubsetSpectralKey [DecidableEq (Sigma I)]
    (cert : HeadCertificate w m v p x) (S : Finset (Sigma I)) (ρ repNorm : (c : P) → I c → ℝ)
    (hρ : ∀ c i, |w c i - m c i| ≤ ρ c i)
    (hrep : ∀ s ∈ Sᶜ, ‖p s.1 s.2‖ ≤ repNorm s.1 s.2) {cap : ℝ}
    (hcap : RayleighUpper (selectedGram S (fun s ↦ ρ s.1 s.2) fun s ↦ ⇑(p s.1 s.2 - x)) cap) :
    HeadCertificate w m v p x :=
  cert.tightenKey (keyNumerator_le_subset_spectral S w m ρ repNorm p x hρ hrep hcap)

/-- Direct application of the residual-row and entrywise witnesses to the normalized guard. -/
theorem guard_sound_of_gramDefect [DecidableEq D] (cert : HeadCertificate w m v p x)
    (ρ : (c : P) → I c → ℝ) (hρ : ∀ c i, |w c i - m c i| ≤ ρ c i)
    (estimate L : Matrix D D ℝ) (hs : estimate.IsHermitian) (α η rowCap : ℝ)
    (he : ∀ j k, |keyGram ρ p x j k - estimate j k| ≤ η)
    (hr : ∀ j, ∑ k, |gramDefect estimate L α j k| ≤ rowCap)
    (hz : 0 < mass w) (den : DenominatorLower (mass w) (valueScale v)) {ε : ℝ}
    (pass : cert.representedCap + min cert.keyCap
      (Real.sqrt (mass ρ * (α + rowCap + Fintype.card D * η))) + ∑ c, cert.pageCap c ≤ ε * den.lower) :
    ‖denseOutput w v - x‖ ≤ ε * valueScale v :=
  guard_sound (cert.withSpectralKey ρ hρ
    (rayleighUpper_of_gramDefect L (keyGram_isHermitian ρ p x) hs α η rowCap he hr)) hz den pass

section Checked

variable [DecidableEq D] (cert : HeadCertificate w m v p x) (ρ : (c : P) → I c → ℝ)
variable (hρ : ∀ c i, |w c i - m c i| ≤ ρ c i) (G estimate L : Matrix D D ℚ) (α η rowCap : ℚ)
variable (gram_eq : G.map ((↑) : ℚ → ℝ) = keyGram ρ p x)

/-- When rational entries represent the true query Gram, a passing witness may
tighten the head certificate. A failed check returns the original certificate. -/
noncomputable def HeadCertificate.withCheckedSpectralKey : HeadCertificate w m v p x :=
  if ok : checkSpectralWitness G estimate L α η rowCap = true then
    have hs : (G.map ((↑) : ℚ → ℝ)).IsHermitian := gram_eq.symm ▸ keyGram_isHermitian ρ p x
    have hcap := checkSpectralWitness_sound G estimate L α η rowCap hs ok
    cert.withSpectralKey ρ hρ (gram_eq ▸ hcap)
  else cert

/-- The key cap selected by a checked witness, including its fallback. -/
theorem HeadCertificate.withCheckedSpectralKey_keyCap :
    (cert.withCheckedSpectralKey ρ hρ G estimate L α η rowCap gram_eq).keyCap =
      if checkSpectralWitness G estimate L α η rowCap then
        min cert.keyCap (Real.sqrt (mass ρ * ((α : ℝ) + rowCap + Fintype.card D * η)))
      else cert.keyCap := by
  by_cases ok : checkSpectralWitness G estimate L α η rowCap = true <;>
    simp [HeadCertificate.withCheckedSpectralKey, HeadCertificate.withSpectralKey,
      HeadCertificate.tightenKey, ok]

end Checked

end KVReads.AttentionRefinement
