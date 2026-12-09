module

public import KVReads.SharedMarks.IntervalLaw
public import Mathlib.Data.Nat.Log

/-! # Binary inversion of a bounded geometric gap

The final index `m` denotes no success among the `m` remaining rows. Each
comparison uses the same random coordinate. The proof gives the interval
of uniforms for every possible answer, including the two endpoint rates.
-/

@[expose] public section

open MeasureTheory Set
open scoped ENNReal

namespace KVReads.SharedMarks.ChargedBits

/-- Largest accepted index in a block of size `2 ^ depth` starting at `lo`.
The second output counts threshold tests. -/
def bisect (test : ℕ → Bool) : ℕ → ℕ → ℕ × ℕ
  | 0, lo => (lo, 0)
  | depth + 1, lo =>
    let mid := lo + 2 ^ depth
    let next := if test mid then mid else lo
    let (answer, comparisons) := bisect test depth next
    (answer, comparisons + 1)

theorem bisect_tests (test : ℕ → Bool) (depth lo : ℕ) :
    (bisect test depth lo).2 = depth := by
  induction depth generalizing lo <;> simp_all [bisect]

private theorem bisect_exact {test : ℕ → Bool} {answer : ℕ}
    (htest : ∀ i, test i = decide (i ≤ answer)) (depth lo : ℕ)
    (hlo : lo ≤ answer) (hhi : answer < lo + 2 ^ depth) :
    (bisect test depth lo).1 = answer := by
  induction depth generalizing lo with
  | zero =>
    simp only [pow_zero] at hhi
    change lo = answer
    omega
  | succ depth ih =>
    rw [pow_succ] at hhi
    by_cases h : lo + 2 ^ depth ≤ answer
    · simpa [bisect, htest, h] using ih _ h (by omega)
    · simpa [bisect, htest, h] using ih _ hlo (by omega)

/-- The paid index width. -/
def addressBits (n : ℕ) : ℕ := Nat.clog 2 (n + 1)

theorem lt_addressWidth (n : ℕ) : n < 2 ^ addressBits n :=
  Nat.lt_of_succ_le (Nat.le_pow_clog (by decide : 1 < 2) (n + 1))

/-- The executable binary search can be called with any Boolean power
comparison primitive. Real comparison here specifies its exact answer. -/
noncomputable def inverse (q w : ℝ) (m : ℕ) : ℕ :=
  (bisect (fun k => decide (k ≤ m ∧ w ≤ q ^ k)) (addressBits m) 0).1

/-- A rank is skipped exactly on the corresponding survival event. -/
theorem inverse_survival {q w : ℝ} (hq0 : 0 ≤ q) (hq1 : q ≤ 1) (hw1 : w ≤ 1)
    {i m : ℕ} : i ≤ inverse q w m ↔ i ≤ m ∧ w ≤ q ^ i := by
  let answer := Nat.findGreatest (fun k => w ≤ q ^ k) m
  have hm : answer ≤ m := Nat.findGreatest_le m
  have hw : w ≤ q ^ answer :=
    Nat.findGreatest_spec (P := fun k => w ≤ q ^ k) (m := 0) (Nat.zero_le _) (by simpa using hw1)
  have hspec (k : ℕ) : (k ≤ m ∧ w ≤ q ^ k) ↔ k ≤ answer := by
    constructor
    · rintro ⟨hk, hwk⟩
      exact Nat.le_findGreatest hk hwk
    · intro h
      exact ⟨h.trans hm, hw.trans (pow_le_pow_of_le_one hq0 hq1 h)⟩
  have heq (k : ℕ) : decide (k ≤ m ∧ w ≤ q ^ k) = decide (k ≤ answer) := by
    by_cases h : k ≤ answer
    · simp [h, (hspec k).mpr h]
    · simp [h, mt (hspec k).mp h]
  rw [inverse, bisect_exact heq _ _ (Nat.zero_le _) (by simpa using hm.trans_lt (lt_addressWidth m))]
  exact (hspec i).symm

theorem inverse_le {q w : ℝ} (hq0 : 0 ≤ q) (hq1 : q ≤ 1) (hw1 : w ≤ 1) (m : ℕ) :
    inverse q w m ≤ m := ((inverse_survival hq0 hq1 hw1).mp le_rfl).1

theorem inverse_terminal_iff {q w : ℝ} (hq0 : 0 ≤ q) (hq1 : q ≤ 1) (hw1 : w ≤ 1) (m : ℕ) :
    inverse q w m = m ↔ w ≤ q ^ m := by
  rw [Nat.eq_iff_le_and_ge, and_iff_right (inverse_le hq0 hq1 hw1 m),
    inverse_survival hq0 hq1 hw1, and_iff_right le_rfl]

theorem inverse_hit_iff {q w : ℝ} (hq0 : 0 ≤ q) (hq1 : q ≤ 1) (hw1 : w ≤ 1)
    {g m : ℕ} (hg : g < m) :
    inverse q w m = g ↔ w ∈ Ioc (q ^ (g + 1)) (q ^ g) := by
  have hfirst := inverse_survival (w := w) hq0 hq1 hw1 (i := g) (m := m)
  have hnext := inverse_survival (w := w) hq0 hq1 hw1 (i := g + 1) (m := m)
  rw [and_iff_right hg.le] at hfirst
  rw [and_iff_right (show g + 1 ≤ m by omega)] at hnext
  change _ ↔ _ < w ∧ w ≤ _
  constructor
  · intro h
    refine ⟨lt_of_not_ge (fun hw => ?_), hfirst.mp h.ge⟩
    have := hnext.mpr hw
    omega
  · rintro ⟨hl, hu⟩
    have := hfirst.mpr hu
    have h : ¬g + 1 ≤ inverse q w m := fun k => hl.not_ge (hnext.mp k)
    omega

/-- The terminal probability also covers an empty complement and both
deterministic rates. Only the support of the uniform is included. -/
theorem inverse_terminal_mass {q : ℝ} (hq0 : 0 ≤ q) (hq1 : q ≤ 1) (m : ℕ) :
    intervalLaw 0 1 {w ∈ Ioc (0 : ℝ) 1 | inverse q w m = m} = ENNReal.ofReal (q ^ m) := by
  have he : {w ∈ Ioc (0 : ℝ) 1 | inverse q w m = m} = Ioc 0 (q ^ m) := by
    ext w
    constructor
    · rintro ⟨hw, hg⟩
      exact ⟨hw.1, (inverse_terminal_iff hq0 hq1 hw.2 m).mp hg⟩
    · intro hw
      have h1 := hw.2.trans (pow_le_one₀ hq0 hq1)
      exact ⟨⟨hw.1, h1⟩, (inverse_terminal_iff hq0 hq1 h1 m).mpr hw.2⟩
  rw [he, intervalLaw_subinterval (by norm_num) le_rfl (pow_le_one₀ hq0 hq1)]
  simp

theorem inverse_hit_mass {q : ℝ} (hq0 : 0 ≤ q) (hq1 : q ≤ 1) {g m : ℕ} (hg : g < m) :
    intervalLaw 0 1 {w ∈ Ioc (0 : ℝ) 1 | inverse q w m = g} =
      ENNReal.ofReal (q ^ g * (1 - q)) := by
  have he : {w ∈ Ioc (0 : ℝ) 1 | inverse q w m = g} = Ioc (q ^ (g + 1)) (q ^ g) := by
    ext w
    constructor
    · rintro ⟨hw, hg'⟩
      exact (inverse_hit_iff hq0 hq1 hw.2 hg).mp hg'
    · intro hw
      have h1 := hw.2.trans (pow_le_one₀ hq0 hq1)
      exact ⟨⟨lt_of_le_of_lt (pow_nonneg hq0 _) hw.1, h1⟩, (inverse_hit_iff hq0 hq1 h1 hg).mpr hw⟩
  rw [he, intervalLaw_subinterval (by norm_num) (pow_nonneg hq0 _) (pow_le_one₀ hq0 hq1)]
  congr 1
  rw [pow_succ]
  ring

theorem inverse_endpoints {w : ℝ} (hw : w ∈ Ioc (0 : ℝ) 1) (m : ℕ) :
    inverse 1 w m = m ∧ inverse 0 w m = 0 := by
  refine ⟨(inverse_terminal_iff (by norm_num) le_rfl hw.2 m).mpr (by simpa using hw.2), ?_⟩
  cases m with
  | zero => exact Nat.le_zero.mp (inverse_le le_rfl (by norm_num) hw.2 0)
  | succ m =>
    exact (inverse_hit_iff le_rfl (by norm_num) hw.2 (Nat.zero_lt_succ m)).mpr (by simpa using hw)

end KVReads.SharedMarks.ChargedBits
