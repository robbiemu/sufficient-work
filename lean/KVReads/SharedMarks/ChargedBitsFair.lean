module

public import KVReads.SharedMarks.ChargedRefinement

/-! # Fairness of the input digits used by the refinement loop

The finite-dimensional distribution of the digit stream is proved for
every possible word. This also identifies independent finite prefixes
whenever the requested uniform coordinates are independent.
-/

@[expose] public section

open MeasureTheory Set
open scoped ENNReal NNReal

namespace KVReads.SharedMarks.ChargedBits

open ChargedRefinement

def wordCode : {b : ℕ} → (Fin b → Bool) → ℕ
  | 0, _ => 0
  | b+1, f => 2 * wordCode (fun i => f i.castSucc) + (f (Fin.last b)).toNat

private theorem code_lt {b : ℕ} (f : Fin b → Bool) : wordCode f < 2 ^ b := by
  induction b with
  | zero => simp [wordCode]
  | succ b ih =>
    have h := ih (fun i => f i.castSucc)
    cases hb : f (Fin.last b) <;> simp [wordCode, hb, pow_succ] <;> omega

private theorem code_inj {b : ℕ} (f g : Fin b → Bool) (he : wordCode f = wordCode g) : f = g := by
  induction b with
  | zero => funext i; exact i.elim0
  | succ b ih =>
    simp only [wordCode] at he
    have hprefix : wordCode (fun i => f i.castSucc) = wordCode (fun i => g i.castSucc) := by
      cases h : f (Fin.last b) <;> cases h' : g (Fin.last b) <;> simp [h,h'] at he <;> omega
    have hpre := ih (fun i => f i.castSucc) (fun i => g i.castSucc) hprefix
    funext i
    refine Fin.lastCases ?_ (fun k => congrFun hpre k) i
    cases h : f (Fin.last b) <;> cases h' : g (Fin.last b) <;> simp_all

private theorem readPrefix_code (bits : ℕ → Bool) (b : ℕ) :
    readPrefix bits b = (wordCode fun i : Fin b => bits i.val : ℤ) := by
  induction b with
  | zero => rfl
  | succ b ih =>
    cases h : bits b <;> simp [readPrefix, wordCode, appendBit, ih, h]

/-- Every finite digit cylinder has its independent fair-bit probability. -/
theorem digit_cylinder_mass {b : ℕ} (bits : Fin b → Bool) :
    intervalLaw 0 1 {w | (fun i : Fin b => uniformBit w i.val) = bits} =
      ENNReal.ofReal (1/(2:ℝ)^b) := by
  let j : Fin (2^b) := ⟨wordCode bits, code_lt bits⟩
  have hs : ∀ᵐ w ∂intervalLaw 0 1, w ∈ Ioc (0:ℝ) 1 := by
    have hu : intervalLaw 0 1 = volume.restrict (Ioc (0:ℝ) 1) := by
      simp [intervalLaw, ProbabilityTheory.cond, Real.volume_Ioc]
    rw [hu]; exact ae_restrict_mem measurableSet_Ioc
  apply (measure_congr (t := {w | prefixWord b w = (j.val:ℤ)}) (hs.mono ?_)).trans (prefix_mass b j)
  intro w hw
  change ((fun i : Fin b => uniformBit w i.val) = bits) ↔ _
  have he := (readPrefix_uniform w hw b).symm.trans (readPrefix_code (uniformBit w) b)
  constructor
  · intro hb
    rw [hb] at he
    exact he
  · intro hb
    apply code_inj
    exact_mod_cast (he.symm.trans hb)

/-- Arbitrary finite prefixes on distinct source coordinates have the product
of their fair-word probabilities, even when the requested lengths differ. -/
theorem independent_prefix_mass {I : Type*} [Fintype I] (width : I → ℕ)
    (bits : (i : I) → Fin (width i) → Bool) :
    (Measure.pi fun _ : I => intervalLaw 0 1)
        {z | ∀ i, (fun b : Fin (width i) => uniformBit (z i) b.val) = bits i} =
      ∏ i, ENNReal.ofReal (1/(2:ℝ)^(width i)) := by
  let events (i : I) := {w : ℝ | (fun b : Fin (width i) => uniformBit w b.val) = bits i}
  have he : {z | ∀ i, (fun b : Fin (width i) => uniformBit (z i) b.val) = bits i} =
      Set.univ.pi events := by ext z; simp [events]
  rw [he, Measure.pi_pi]
  exact Finset.prod_congr rfl fun i _ => digit_cylinder_mass (bits i)

end KVReads.SharedMarks.ChargedBits
