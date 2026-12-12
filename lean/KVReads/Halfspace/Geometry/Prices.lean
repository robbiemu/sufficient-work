module

public import KVReads.Halfspace.Geometry.Tariff
public import Mathlib.Tactic.GCongr

/-! Uniform upper bounds for the charged operation counts and widths. -/

@[expose] public section

namespace KVReads.Halfspace.Geometry

variable {s s' v v' c c' b t : ℕ}

theorem nodeEvents_mono (hs : s ≤ s') (hv : v ≤ v') (hc : c ≤ c') :
    nodeEvents s v c ≤ nodeEvents s' v' c' := by unfold nodeEvents; gcongr

theorem labelEvents_mono (hv : v ≤ v') (hc : c ≤ c') :
    labelEvents v c ≤ labelEvents v' c' := by unfold labelEvents; gcongr

theorem signatureEvents_mono (hv : v ≤ v') :
    signatureEvents v ≤ signatureEvents v' := by
  exact Nat.add_le_add (Nat.mul_le_mul_left 2 hv)
    (labelEvents_mono hv (Nat.mul_le_mul_left 4 hv))

theorem writerEvents_mono (hs : s ≤ s') (hv : v ≤ v') (hc : c ≤ c') :
    writerEvents s v c ≤ writerEvents s' v' c' := by
  unfold writerEvents
  refine Nat.add_le_add (Nat.add_le_add (Nat.add_le_add
    (nodeEvents_mono hs hv le_rfl) ?_) ?_) (signatureEvents_mono hv) <;> gcongr

private theorem four_le (a b c e : ℕ) :
    a ≤ a+b+c+e ∧ b ≤ a+b+c+e ∧ c ≤ a+b+c+e ∧ e ≤ a+b+c+e := by omega

theorem caps :
    nodeEvents sampleCap vertexCap candidateCap ≤ eventCap ∧
    labelEvents vertexCap (2 * vertexCap) ≤ eventCap ∧
    signatureEvents vertexCap ≤ eventCap ∧
    writerEvents sampleCap vertexCap vertexCap ≤ eventCap :=
  four_le _ _ _ _

-- Keep natural-number arithmetic symbolic. Expanding the factorials and
-- the entire local address space is unnecessary for any inequality.
private theorem width_mul (D F L C : ℕ) (hb : b ≤ C * (t+1)) :
    4 * (D * (F * (D * (8 * (b+1))))) + L + 8 ≤
      (4 * (D * (F * (D * 8))) + L + 8) * (C+1) * (t+1) := by
  have ht : b+1 ≤ (C+1) * (t+1) := by rw [Nat.succ_mul]; omega
  let W := 4 * (D * (F * (D * 8))) + L + 8
  calc
    _ ≤ W * (b+1) := by
      unfold W
      rw [Nat.add_mul, Nat.add_mul]
      simp only [Nat.mul_assoc]
      exact Nat.add_le_add (Nat.add_le_add le_rfl
        (Nat.le_mul_of_pos_right _ (Nat.succ_pos _))) (Nat.le_mul_of_pos_right _ (Nat.succ_pos _))
    _ ≤ W * (C+1) * (t+1) := by rw [Nat.mul_assoc W]; exact Nat.mul_le_mul_left _ ht

theorem bitWidth_le (hb : b ≤ vertexFactor * (t+1)) :
    bitWidth b ≤ widthConstant * (vertexFactor+1) * (t+1) :=
  by
    unfold bitWidth checkWidth solutionWidth productWidth inputWidth widthConstant
    exact width_mul (dotFactor 130) (solveFactor 130) localBits vertexFactor hb

private theorem fee_mul (E w W : ℕ) (h : w ≤ W * (t+1)) :
    E * (128 * w ^ 3) ≤ E * (128 * W^3) * (t+1)^3 := by
  rw [Nat.mul_assoc E _ ((t+1)^3), Nat.mul_assoc 128 _ ((t+1)^3), ← Nat.mul_pow]
  exact Nat.mul_le_mul_left _ (Nat.mul_le_mul_left _ (Nat.pow_le_pow_left h _))

theorem eventFee_le (hb : b ≤ vertexFactor * (t+1)) :
    eventFee b ≤ eventSteps * (128 * (widthConstant * (vertexFactor+1))^3) * (t+1)^3 :=
  fee_mul eventSteps (bitWidth b) (widthConstant * (vertexFactor+1)) (bitWidth_le hb)

private theorem tariff_mul {bits events rate S E R : ℕ} (hs : bits ≤ S * (t+1))
    (he : events ≤ E) (hr : rate ≤ R * (t+1)^3) :
    bits + events * rate ≤ (S + E * R) * (t+1)^3 := by
  rw [Nat.add_mul, Nat.mul_assoc E]
  exact Nat.add_le_add (hs.trans (Nat.mul_le_mul_left _
    (show t+1 ≤ (t+1)^3 by
      simpa only [pow_one] using Nat.pow_le_pow_right (Nat.succ_pos t) (by decide : 1 ≤ 3))))
    (Nat.mul_le_mul he hr)

theorem charge_le {bits events : ℕ} (hs : bits ≤ storageConstant * (t+1))
    (he : events ≤ eventCap) (hb : b ≤ vertexFactor * (t+1)) :
    charge bits events b ≤ costConstant * (t+1)^costExponent :=
  tariff_mul hs he (eventFee_le hb)

theorem source_bound (t : ℕ) : t ≤ vertexFactor * (t+1) :=
  (Nat.le_succ t).trans (Nat.le_mul_of_pos_left _ vertexFactor_pos)

end KVReads.Halfspace.Geometry
