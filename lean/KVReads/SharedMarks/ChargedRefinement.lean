module

public import KVReads.SharedMarks.ChargedLevelArithmetic
public import KVReads.SharedMarks.ChargedBitsWork

/-! A precision retry consumes one new bit and retains the old prefix. -/

@[expose] public section

open MeasureTheory Set
open scoped ENNReal NNReal

namespace KVReads.SharedMarks.ChargedRefinement

open ChargedBits ChargedLevelArithmetic

def appendBit (code : ℤ) (bit : Bool) : ℤ := 2 * code + if bit then 1 else 0

def readPrefix (readBit : ℕ → Bool) : ℕ → ℤ
  | 0 => 0
  | b+1 => appendBit (readPrefix readBit b) (readBit b)

theorem prefix_successor (w : ℝ) (b : ℕ) :
    prefixWord (b + 1) w = 2 * prefixWord b w ∨
    prefixWord (b + 1) w = 2 * prefixWord b w + 1 := by
  have low := prefix_mem b w
  have hb : (0 : ℝ) < 2^b := by positivity
  have h₁ : (prefixWord b w : ℝ) < w * 2^b := (div_lt_iff₀ hb).1 low.1
  have h₂ : w * 2^b ≤ (prefixWord b w : ℝ) + 1 := (le_div_iff₀ hb).1 low.2
  have hc₁ : (2 * prefixWord b w : ℤ) < ⌈w * (2:ℝ)^(b+1)⌉ := by
    rw [Int.lt_ceil, Int.cast_mul, Int.cast_ofNat, pow_succ, ← mul_assoc]
    linarith
  have hc₂ : ⌈w * (2:ℝ)^(b+1)⌉ ≤ 2 * prefixWord b w + 2 := by
    rw [Int.ceil_le, Int.cast_add, Int.cast_mul, Int.cast_ofNat, pow_succ, ← mul_assoc]
    linarith
  unfold prefixWord at *
  omega

/-- Projection of a reference uniform to bits. All finite cylinders and
conditional child bits have the checked fair law. -/
noncomputable def uniformBit (w : ℝ) (b : ℕ) : Bool :=
  decide (prefixWord (b + 1) w = 2 * prefixWord b w + 1)

theorem append_uniformBit (w : ℝ) (b : ℕ) :
    appendBit (prefixWord b w) (uniformBit w b) = prefixWord (b+1) w := by
  rcases prefix_successor w b with h | h
  · simp [appendBit, uniformBit, h]
  · have ht : prefixWord (b+1) w = 2 * prefixWord b w + 1 := h
    unfold appendBit uniformBit
    rw [decide_eq_true ht, ite_eq_left rfl, ← h]

theorem readPrefix_uniform (w : ℝ) (hw : w ∈ Ioc (0:ℝ) 1) (b : ℕ) :
    readPrefix (uniformBit w) b = prefixWord b w := by
  induction b with
  | zero =>
    change 0 = prefixWord 0 w
    exact ((prefixWord_iff 0 w 0).2 (by simpa [cell] using hw)).symm
  | succ b ih =>
    rw [readPrefix, ih, append_uniformBit]

/-- A positive fuel counts available precision stages. A successful result
returns the original starting precision plus the bits actually appended. -/
def refine {X : Type*} (stage : ℕ → ℤ → Option X) (readBit : ℕ → Bool) :
    ℕ → ℤ → ℕ → Option (X × ℕ)
  | _, _, 0 => none
  | b, code, fuel+1 =>
    match stage b code with
    | some x => some (x, b)
    | none => refine stage readBit (b+1) (appendBit code (readBit b)) fuel

def refineFrom {X : Type*} (stage : ℕ → ℤ → Option X) (readBit : ℕ → Bool)
    (b fuel : ℕ) : Option (X × ℕ) :=
  refine stage readBit b (readPrefix readBit b) fuel

theorem refine_uniform_sound {X : Type*} (stage : ℕ → ℤ → Option X) (w : ℝ)
    (b fuel : ℕ) {x : X} {r : ℕ}
    (h : refine stage (uniformBit w) b (prefixWord b w) fuel = some (x, r)) :
    b ≤ r ∧ stage r (prefixWord r w) = some x := by
  induction fuel generalizing b with
  | zero => simp [refine] at h
  | succ fuel ih =>
    cases hs : stage b (prefixWord b w) with
    | none =>
      rw [refine, hs, append_uniformBit] at h
      obtain ⟨h₁, h₂⟩ := ih (b+1) h
      exact ⟨(Nat.le_succ b).trans h₁, h₂⟩
    | some out =>
      simp only [refine, hs, Option.some.injEq, Prod.mk.injEq] at h
      obtain ⟨rfl, rfl⟩ := h
      exact ⟨le_rfl, hs⟩

theorem refine_uniform_success {X : Type*} (stage : ℕ → ℤ → Option X) (w : ℝ)
    (b r : ℕ) (h : (stage (b + r) (prefixWord (b + r) w)).isSome = true) :
    (refine stage (uniformBit w) b (prefixWord b w) (r + 1)).isSome = true := by
  induction r generalizing b with
  | zero =>
    cases hval : stage b (prefixWord b w) <;> simp_all [refine]
  | succ r ih =>
    cases hs : stage b (prefixWord b w) with
    | none =>
      rw [refine, hs, append_uniformBit]
      exact ih (b+1) (by simpa only [Nat.add_succ, Nat.succ_add] using h)
    | some x => simp [refine, hs]

def gapAmbiguity (q : ℚ) (n r : ℕ) : Set ℝ :=
  let b := 2 * addressBits n + 5 + r
  {w | ∃ m ≤ n, gapStage q m b (prefixWord b w) = none}

theorem gapAmbiguity_measurable (q : ℚ) (n r : ℕ) : MeasurableSet (gapAmbiguity q n r) := by
  let b := 2 * addressBits n + 5 + r
  exact measurable_prefix_event b (fun j => ∃ m ≤ n, gapStage q m b j = none)

theorem gap_resolves_all {q : ℚ} (h₀ : 0 ≤ q) (h₁ : q ≤ 1) (n : ℕ) :
    ∀ᵐ w ∂intervalLaw 0 1, ∃ r, ∀ m ≤ n,
      (gapStage q m (2 * addressBits n + 5 + r) (prefixWord (2 * addressBits n + 5 + r) w)).isSome =
        true := by
  have h := ae_resolves (intervalLaw 0 1) (gapAmbiguity q n) (1/4) (fun r => by
    refine (gap_uniform_tail h₀ h₁ n r).trans ?_
    have hfour : ENNReal.ofReal (1/4 : ℝ) = ((1/4 : ℝ≥0) : ℝ≥0∞) := by
      rw [one_div, ENNReal.ofReal_inv_of_pos (by norm_num : (0:ℝ) < 4)]
      norm_num
    have hhalf : ENNReal.ofReal (1/2 : ℝ) = (2 : ℝ≥0∞)⁻¹ := by
      rw [one_div, ENNReal.ofReal_inv_of_pos (by norm_num : (0:ℝ) < 2)]
      norm_num
    calc
      _ = ENNReal.ofReal ((1/4:ℝ)*(1/2:ℝ)^r) := by
        congr 1
        simp only [one_div, mul_inv, inv_pow]
      _ ≤ _ := by rw [ENNReal.ofReal_mul (by norm_num), ENNReal.ofReal_pow (by norm_num), hfour, hhalf])
  filter_upwards [h] with w hw
  rcases hw with ⟨r, hr⟩
  refine ⟨r, fun m hm => ?_⟩
  have he : gapStage q m (2 * addressBits n + 5 + r) (prefixWord (2 * addressBits n + 5 + r) w) ≠ none :=
    fun hnone => hr ⟨m, hm, hnone⟩
  exact (Option.isSome_iff_ne_none).2 he

/-- On a unit-uniform seed, the implemented gap loop returns the corresponding
exact truncated inverse. It reads one more bit only on a failed stage. -/
theorem gap_refine_correct {q : ℚ} (h₀ : 0 ≤ q) (h₁ : q ≤ 1) {m n : ℕ} (hm : m ≤ n) :
    ∀ᵐ w ∂intervalLaw 0 1, ∃ fuel r, refineFrom (gapStage q m) (uniformBit w)
      (2*addressBits n+5) fuel = some (inverse q w m, r) := by
  have hs : ∀ᵐ w ∂intervalLaw 0 1, w ∈ Ioc (0:ℝ) 1 := by
    have he : intervalLaw 0 1 = volume.restrict (Ioc (0:ℝ) 1) := by
      simp [intervalLaw, ProbabilityTheory.cond, Real.volume_Ioc]
    rw [he]
    exact ae_restrict_mem measurableSet_Ioc
  filter_upwards [gap_resolves_all h₀ h₁ n, hs] with w hresolve hw
  obtain ⟨r, hr⟩ := hresolve
  let b := 2*addressBits n+5
  have hok := refine_uniform_success (gapStage q m) w b r (hr m hm)
  rw [Option.isSome_iff_exists] at hok
  rcases hok with ⟨⟨g, precision⟩, he⟩
  have hg := gapStage_sound h₀ h₁ m precision w
    (refine_uniform_sound (gapStage q m) w b (r+1) he).2
  exact ⟨r+1, precision, by simpa only [refineFrom, readPrefix_uniform _ hw, ← hg] using he⟩

end KVReads.SharedMarks.ChargedRefinement
