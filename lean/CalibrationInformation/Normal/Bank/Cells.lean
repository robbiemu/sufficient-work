module

public import CalibrationInformation.Normal.Bank.Format
import Mathlib.Tactic.FinCases

/-! The four normal activation scales reveal a unique BF16 maximum.
For each signed letter, the endpoints round the integer midpoint bounds
outward to the next legal BF16 value inside the cell. -/

@[expose] public section

namespace CalibrationInformation.Normal

open Necessary

def ScaleClass.word : ScaleClass → HalfWord
  | .paired => 3967 | .small => 3072 | .medium => 10240 | .high => 12288

theorem scaleClass_fields (s : ScaleClass) :
    scaleWord 127 (scalar s.peak) = s.word ∧ halfValue s.word = scalar s.scale := by
  cases s <;> decide +kernel

theorem aWord_eq (c : Col) : aWord c = (scaleClass c).word := (scaleClass_fields _).1

theorem aHalfValue (c : Col) : halfValue (aWord c) = scalar (aScale c) := by
  rw [aWord_eq]
  exact (scaleClass_fields _).2

theorem aScale_pos (c : Col) : 0 < aScale c := by
  unfold aScale
  cases scaleClass c <;> decide

/-- Check a peak only once for all four scale words. -/
private def matchesPeak (e : Fin 18) (f : Fin 128) : Prop :=
  let n := magnitude e f
  let a := (scaleWord 127 (scalar n)).val
  (a = 3967 → n = 243712) ∧ (a = 3072 → n = 130048) ∧
  (a = 10240 → n = 16646144) ∧ (a = 12288 → n = 66584576)

private instance (e : Fin 18) (f : Fin 128) : Decidable (matchesPeak e f) := by
  unfold matchesPeak
  infer_instance

set_option maxRecDepth 16000 in
set_option maxHeartbeats 4000000 in
private theorem peaks_checked (e : Fin 18) : ∀ f, matchesPeak e f := by
  fin_cases e <;> decide +kernel

theorem unique_scale_peak (s : ScaleClass) {z : ℤ} (hz : Allowed z)
    (h : scaleWord 127 (scalar z.natAbs) = s.word) : (z.natAbs : ℤ) = s.peak := by
  rcases hz with rfl | ⟨e,f,hz⟩
  · cases s <;> exfalso <;> revert h <;> decide +kernel
  · rw [hz] at h ⊢
    have all := peaks_checked e f
    have eq := congrArg Fin.val h
    cases s <;> dsimp only [ScaleClass.peak]
    · exact_mod_cast all.1 eq
    · exact_mod_cast all.2.1 eq
    · exact_mod_cast all.2.2.1 eq
    · exact_mod_cast all.2.2.2 eq

theorem allowed_iff {z : ℤ} :
    Allowed z ↔ z = 0 ∨ ∃ e : Fin 18, let k := z.natAbs / 2^(e.val+1)
      128 ≤ k ∧ k < 256 ∧ z.natAbs = k * 2^(e.val+1) := by
  constructor
  · rintro (h | ⟨e,f,h⟩)
    · exact Or.inl h
    · refine Or.inr ⟨e, ?_⟩
      dsimp only
      rw [h, magnitude, Nat.mul_div_cancel _ (by positivity)]
      exact ⟨by omega, by omega, rfl⟩
  · rintro (h | ⟨e,lo,hi,h⟩)
    · exact Or.inl h
    · let k := z.natAbs / 2^(e.val+1)
      change 128 ≤ k at lo
      change k < 256 at hi
      refine Or.inr ⟨e, ⟨k - 128, by omega⟩, ?_⟩
      unfold magnitude
      rw [Nat.add_sub_of_le lo]
      exact h

instance (z : ℤ) : Decidable (Allowed z) := decidable_of_iff _ allowed_iff.symm

instance (s : ScaleClass) (letter z : ℤ) : Decidable (InCell s letter z) := by
  unfold InCell
  infer_instance

def snapDown (n : ℕ) : ℕ :=
  let step := 2^(n.log2-7)
  if n < 256 then 0 else (n/step)*step

def snapUp (n : ℕ) : ℕ :=
  let step := 2^(n.log2-7)
  if n = 0 then 0 else max 256 (((n+step-1)/step)*step)

def positiveLo (s : ScaleClass) (q : ℕ) : ℕ :=
  let a := (2*q-1)*s.scale.toNat
  snapUp (if q%2 = 0 then (a+1)/2 else a/2+1)

def positiveHi (s : ScaleClass) (q : ℕ) : ℕ :=
  let a := (2*q+1)*s.scale.toNat
  snapDown (if 127 ≤ q then s.peak.toNat else min s.peak.toNat ((a-q%2)/2))

/-- Tight signed endpoints, in source units. All integer letters −127,…,127
have nonempty cells in each of the four scale classes. -/
def cellLo (s : ScaleClass) (q : ℤ) : ℤ :=
  if q ≤ 0 then -(positiveHi s q.natAbs : ℤ) else positiveLo s q.natAbs

def cellHi (s : ScaleClass) (q : ℤ) : ℤ := -cellLo s (-q)

@[simp] theorem cellLo_neg (s : ScaleClass) (q : ℤ) : cellLo s (-q) = -cellHi s q := by
  simp [cellHi]

@[simp] theorem cellHi_neg (s : ScaleClass) (q : ℤ) : cellHi s (-q) = -cellLo s q := by
  simp [cellHi]

private theorem code_neg (cap : ℕ) {s : ℤ} (hs : 0 < s) (z : ℤ) :
    codeUnits cap s (-z) = -codeUnits cap s z := by
  rcases lt_trichotomy z 0 with hn | rfl | hp
  · simp [codeUnits, hn, hn.le]
  · have : 0 < s.toNat := by omega
    simp [codeUnits, nearest, this]
  · simp [codeUnits, hp, hp.not_gt]

private theorem class_pos (s : ScaleClass) : 0 < s.scale := by cases s <;> decide

private theorem neg_cell {s : ScaleClass} {q x : ℤ} (h : InCell s q x) : InCell s (-q) (-x) := by
  rcases h with ⟨ha,hm,hq⟩
  refine ⟨?_, by simpa using hm, by rw [code_neg _ (class_pos _), hq]⟩
  rcases ha with rfl | ⟨e,f,h⟩
  · exact Or.inl (by simp)
  · exact Or.inr ⟨e,f,by simpa using h⟩

private def covers (s : ScaleClass) (n : ℕ) : Prop :=
  let q := codeUnits 127 s.scale n
  (n : ℤ) ≤ s.peak → cellLo s q ≤ n ∧ (n : ℤ) ≤ cellHi s q

private instance (s : ScaleClass) (n : ℕ) : Decidable (covers s n) := by
  unfold covers
  infer_instance

set_option maxRecDepth 16000 in
set_option maxHeartbeats 4000000 in
private theorem covers_levels (s : ScaleClass) : ∀ e f, covers s (magnitude e f) := by
  cases s <;> decide +kernel

theorem cell_bounds {s : ScaleClass} {q z : ℤ} (h : InCell s q z) :
    cellLo s q ≤ z ∧ z ≤ cellHi s q := by
  rcases h with ⟨ha,hm,hq⟩
  rcases ha with rfl | ⟨e,f,h⟩
  · subst q
    exact (show covers s 0 by cases s <;> decide +kernel) hm
  · obtain pos | neg := Int.natAbs_eq z
    · have eq : z = (magnitude e f : ℤ) := by omega
      simpa only [← eq, hq] using covers_levels s e f (h ▸ hm)
    · have eq : z = -(magnitude e f : ℤ) := by omega
      rw [eq, code_neg _ (class_pos _)] at hq
      have hp := covers_levels s e f (h ▸ hm)
      have hq' : codeUnits 127 s.scale (magnitude e f) = -q := by omega
      rw [hq', cellLo_neg, cellHi_neg] at hp
      omega

set_option maxRecDepth 16000 in
set_option maxHeartbeats 4000000 in
private theorem endpoints_nonneg (s : ScaleClass) : ∀ f : Fin 128,
    InCell s f.val (cellLo s f.val) ∧ InCell s f.val (cellHi s f.val) := by
  cases s <;> decide +kernel

theorem cell_endpoints (s : ScaleClass) {q : ℤ} (hq : q.natAbs < 128) :
    InCell s q (cellLo s q) ∧ InCell s q (cellHi s q) := by
  have hp := endpoints_nonneg s ⟨q.natAbs, hq⟩
  rcases Int.natAbs_eq q with h | h
  · rwa [← h] at hp
  · exact ⟨by simpa only [← cellLo_neg, ← h] using neg_cell hp.2,
           by simpa only [← cellHi_neg, ← h] using neg_cell hp.1⟩

end CalibrationInformation.Normal
