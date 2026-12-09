module

public import KVReads.SharedMarks.ChargedInstalledMark

/-! Sequential paid comparisons on a single retained prefix of the birth-band uniform. -/

@[expose] public section

open MeasureTheory Set
open scoped ENNReal

namespace KVReads.SharedMarks.ChargedSeedCall

open ChargedBandLaw ChargedGapLaw ChargedReader ChargedBF16Call ChargedScores ChargedBits
open ChargedLevelArithmetic ChargedRefinement ChargedWorkMeasure

structure PrefixCache where
  width : ℕ
  code : ℤ
  deriving Repr, DecidableEq

def PrefixCache.empty : PrefixCache := ⟨0,0⟩

def PrefixCache.append (c : PrefixCache) (bit : Bool) : PrefixCache :=
  ⟨c.width+1, appendBit c.code bit⟩

/-- Attempt one requested comparison. A success returns the live prefix, so
another level or head never needs to read those bits again. -/
def cachedRefine {X : Type*} (stage : ℕ → ℤ → Option X) (bit : ℕ → Bool) :
    ℕ → PrefixCache → Option (X × PrefixCache)
  | 0, _ => none
  | f+1, c =>
    match stage c.width c.code with
    | some x => some (x,c)
    | none => cachedRefine stage bit f (c.append (bit c.width))

/-- This is the original precision retry, with the final code also returned. -/
theorem cachedRefine_uniform {X : Type*} (stage : ℕ → ℤ → Option X) (w : ℝ) (f b : ℕ) :
    cachedRefine stage (uniformBit w) f ⟨b,prefixWord b w⟩ =
      (refine stage (uniformBit w) b (prefixWord b w) f).map
        (fun xr => (xr.1, ⟨xr.2,prefixWord xr.2 w⟩)) := by
  induction f generalizing b with
  | zero => rfl
  | succ f ih =>
    cases hs : stage b (prefixWord b w) with
    | some x => simp [cachedRefine, refine, hs]
    | none =>
      simp only [cachedRefine, refine, hs, PrefixCache.append, append_uniformBit]
      exact ih (b+1)

private theorem cachedRefine_strict_bound {X : Type*} (stage : ℕ → ℤ → Option X) (bit : ℕ → Bool)
    {f : ℕ} {c c' : PrefixCache} {x : X}
    (hh : cachedRefine stage bit f c = some (x,c')) : c'.width < c.width + f := by
  induction f generalizing c with
  | zero => simp [cachedRefine] at hh
  | succ f ih =>
    cases hs : stage c.width c.code with
    | some a =>
      simp only [cachedRefine, hs, Option.some.injEq, Prod.mk.injEq] at hh
      rw [← hh.2]
      omega
    | none =>
      simp only [cachedRefine, hs] at hh
      have hr := ih hh
      simp only [PrefixCache.append] at hr
      omega

/-- Every extra bit corresponds to an actual failure on the prefix it extends. -/
theorem cachedRefine_spec {X : Type*} (stage : ℕ → ℤ → Option X) (w : ℝ)
    {f b : ℕ} {c' : PrefixCache} {x : X}
    (hh : cachedRefine stage (uniformBit w) f ⟨b,prefixWord b w⟩ = some (x,c')) :
    b ≤ c'.width ∧ c'.code = prefixWord c'.width w ∧ stage c'.width c'.code = some x ∧
    ∀ t, b ≤ t → t < c'.width → stage t (prefixWord t w) = none := by
  induction f generalizing b with
  | zero => simp [cachedRefine] at hh
  | succ f ih =>
    cases hs : stage b (prefixWord b w) with
    | some a =>
      simp only [cachedRefine, hs, Option.some.injEq, Prod.mk.injEq] at hh
      rcases hh with ⟨rfl,rfl⟩
      exact ⟨le_rfl,rfl,hs,fun _ hl hu => (not_lt_of_ge hl hu).elim⟩
    | none =>
      simp only [cachedRefine, hs, PrefixCache.append, append_uniformBit] at hh
      rcases ih hh with ⟨hw, hc, hstage, hfail⟩
      refine ⟨(Nat.le_succ _).trans hw, hc, hstage, fun t hl hu => ?_⟩
      rcases hl.eq_or_lt with he | he
      · simpa [← he] using hs
      · exact hfail t he hu

/-- A fuel bound for a finite replay of paid queries. Each query resumes the
same cache and can only append at the next unread address. -/
def cachedChecks {Q X : Type*} (stage : Q → ℕ → ℤ → Option X) (bit : ℕ → Bool)
    (maxWidth : ℕ) : List Q → PrefixCache → Option (List X × PrefixCache)
  | [], c => some ([],c)
  | q :: qs, c => do
    let (x,c') ← cachedRefine (stage q) bit (maxWidth + 1 - c.width) c
    let (xs,c'') ← cachedChecks stage bit maxWidth qs c'
    pure (x::xs,c'')

/-- Once all allowed tests resolve together at `R`, a sequence in any order
succeeds by that width. Each crossed width witnessed an ambiguous requested test. -/
theorem cachedChecks_spec {Q X : Type*} (stage : Q → ℕ → ℤ → Option X) (answer : Q → X)
    (w : ℝ) (R : ℕ) (resolve : ∀ q, (stage q R (prefixWord R w)).isSome = true)
    (sound : ∀ q b x, stage q b (prefixWord b w) = some x → x = answer q) (qs : List Q)
    (b : ℕ) (hb : b ≤ R) :
    ∃ c', cachedChecks stage (uniformBit w) R qs ⟨b,prefixWord b w⟩ = some (qs.map answer,c') ∧
      b ≤ c'.width ∧ c'.width ≤ R ∧ c'.code = prefixWord c'.width w ∧
      ∀ t, b ≤ t → t < c'.width → ∃ q ∈ qs, stage q t (prefixWord t w) = none := by
  induction qs generalizing b with
  | nil => exact ⟨_,rfl,le_rfl,hb,rfl,fun _ hl hu => (not_lt_of_ge hl hu).elim⟩
  | cons q qs ih =>
    have hr : (stage q (b+(R-b)) (prefixWord (b+(R-b)) w)).isSome = true := by
      simpa only [Nat.add_sub_of_le hb] using resolve q
    have hok := refine_uniform_success (stage q) w b (R-b) hr
    obtain ⟨⟨x,t⟩, he⟩ := Option.isSome_iff_exists.1 hok
    have hfee : R + 1 - b = R - b + 1 := by omega
    have hfirst : cachedRefine (stage q) (uniformBit w) (R+1-b) ⟨b,prefixWord b w⟩ =
        some (x,⟨t,prefixWord t w⟩) := by
      rw [hfee, cachedRefine_uniform, he]
      rfl
    obtain ⟨hb',_,hstage,hfail⟩ := cachedRefine_spec _ _ hfirst
    have hu := cachedRefine_strict_bound _ _ hfirst
    change t < b + (R+1-b) at hu
    have ht : t ≤ R := by omega
    obtain ⟨c',hc, htc, hbound, hcode, htail⟩ := ih t ht
    refine ⟨c', ?_, hb'.trans htc, hbound, hcode, fun v hv hv' => ?_⟩
    · simp [cachedChecks, hfirst, hc, sound q t x hstage]
    · by_cases hh : v < t
      · exact ⟨q, List.mem_cons_self, hfail v hv hh⟩
      · obtain ⟨a,ha,ha'⟩ := htail v (Nat.le_of_not_gt hh) hv'
        exact ⟨a,List.mem_cons_of_mem q ha,ha'⟩

section

variable {H κ : Type*} [Fintype H] {n d : ℕ}

/-- Every row, every birth band, and every finite paid sequence uses the same cached
local word and returns exactly the complete controller tests. Every appended bit has a
failed test at the preceding width, as charged by the full-family ambiguity event. -/
theorem ae_cached_installed_checks (input : Data H κ n d) (p : Parameters H) (k : ℕ) (hd : 0 < d)
    (hB : ∀ h, 1 ≤ p.upper h) : ∀ᵐ z ∂seedMeasure p n k, ∀ (i : Fin n) (birth : Fin (k+1)),
    z.1 ∈ entered p k birth i →
    let w := localWord p k z birth i
    let stages := fun q : H × Fin (k+1) => markStage (input.numerator q.1 i) d (fixedCap d)
      (n+1) (target p k) k birth q.2 (p.upper q.1)
    let answer := fun q : H × Fin (k+1) => completeTest p input.weight (assembled p n k z) q.2 q.1 i
    ∃ R, ∀ qs : List (H × Fin (k+1)), ∃ c,
      cachedChecks stages (uniformBit w) R qs PrefixCache.empty = some (qs.map answer,c) ∧
      c.width ≤ R ∧ c.code = prefixWord c.width w ∧ ∀ t < c.width,
        w ∈ markAmbiguity (fun h => input.numerator h i) p.upper d (fixedCap d) (n+1) (target p k) k birth t := by
  filter_upwards [ae_installed_resolves input p k hd hB,
    (measurePreserving_snd (μ := gapSeedsLaw n (cutoffs p n k))).quasiMeasurePreserving.ae
      (ae_validLocals n (cutoffs p n k))] with z hresolve hlocal
  intro i birth hborn w stages answer
  obtain ⟨R,hR⟩ := hresolve i birth
  refine ⟨R,fun qs => ?_⟩
  have hw : w ∈ Ioc (0:ℝ) 1 := hlocal (cutoffIndex p n k birth).castSucc i
  have hzero : prefixWord 0 w = 0 := by
    simpa only [readPrefix] using (readPrefix_uniform w hw 0).symm
  obtain ⟨c,hc,_,hbound,hcode,hfail⟩ :=
    cachedChecks_spec stages answer w R (fun q => hR q.1 q.2)
      (fun q b x hx => installed_stage_exact input p k z birth q.2 i q.1 hd (hB _) hborn b x hx)
      qs 0 (Nat.zero_le _)
  refine ⟨c, by simpa only [PrefixCache.empty, hzero] using hc, hbound, hcode, fun t ht => ?_⟩
  obtain ⟨q,_,hq⟩ := hfail t (Nat.zero_le _) ht
  exact ⟨q.1,q.2,hq⟩

end
end KVReads.SharedMarks.ChargedSeedCall
