module

public import KVReads.Halfspace.Tree.Compiler

/-!
# Pricing a checked page and its labels

A page may remove some coordinates. The projected query and every
sampled key retain the original magnitude bound. The adjusted threshold
has exponent at most `2B+8`. This explains the factor `9^3` below.
Each geometric packet gets its own aligned transfer, including any
padding, in addition to the bit-work charge for using its contents.
-/

@[expose] public section

namespace KVReads.Halfspace

variable {n d k w B : ℕ}

def packetConstant : ℕ := Geometry.storageConstant + 1024

def recordConstant : ℕ := 1024 * Wire.margin + packetConstant

def rangeConstant : ℕ :=
  Wire.fixedConstant + packetConstant + Geometry.costConstant * 9^3

def rangeExponent : ℕ := 3

def rangeUnit (B : ℕ) : ℕ := rangeConstant * (B+1)^rangeExponent

def spaceUnit (B : ℕ) : ℕ := recordConstant * (B+1)

namespace Wire

private theorem first_part {a b c : ℕ} : a ≤ a + b + c :=
  (Nat.le_add_right ..).trans (Nat.le_add_right ..)

theorem fixed_range (hw : w ≤ B) : fixedCost w ≤ rangeUnit B :=
  (fixedCost_le hw).trans (Nat.mul_le_mul_right _ first_part)

theorem fixed_space (hw : w ≤ B) : fixedBits w ≤ spaceUnit B :=
  (fixedBits_le hw).trans (Nat.mul_le_mul_right _ (Nat.le_add_right ..))

structure RecordBound (B bits work : ℕ) : Prop where
  bits_le : bits ≤ Geometry.storageConstant * (B+1)
  work_le : work ≤ Geometry.costConstant * 9^3 * (B+1)^3

namespace RecordBound

variable {bits work : ℕ}

private theorem padded {cap : ℕ} (h : bits ≤ cap * (B+1)) :
    aligned bits ≤ (cap + 1024) * (B+1) := by
  have pad : 1024 ≤ 1024 * (B+1) := Nat.le_mul_of_pos_right _ (Nat.succ_pos _)
  refine (aligned_spec _).2.1.le.trans ?_
  rw [Nat.add_mul cap 1024]
  exact Nat.add_le_add h pad

theorem transfer (ok : RecordBound B bits work) :
    aligned bits ≤ packetConstant * (B+1) :=
  padded ok.bits_le

theorem space (ok : RecordBound B bits work) (hw : w ≤ B) :
    fixedBits w + aligned bits ≤ spaceUnit B := by
  rw [spaceUnit, recordConstant, Nat.add_mul (1024 * Wire.margin)]
  exact Nat.add_le_add (fixedBits_le hw) ok.transfer

private theorem add_costs {x y z a b c : ℕ}
    (hx : x ≤ a * (B+1)^3) (hy : y ≤ b * (B+1)) (hz : z ≤ c * (B+1)^3) :
    x + y + z ≤ (a+b+c) * (B+1)^3 := by
  rw [Nat.add_mul (a+b), Nat.add_mul a]
  exact Nat.add_le_add (Nat.add_le_add hx
    (hy.trans (Nat.mul_le_mul_left _ (Nat.le_self_pow (by decide) _)))) hz

theorem range (ok : RecordBound B bits work) (hw : w ≤ B) :
    fixedCost w + aligned bits + work ≤ rangeUnit B :=
  add_costs (fixedCost_le hw) ok.transfer ok.work_le

end RecordBound

private theorem lift_cost {cost c t : ℕ} (bound : cost ≤ c * (t+1)^3)
    (width : t ≤ 2*B+8) : cost ≤ c * 9^3 * (B+1)^3 := by
  rw [Nat.mul_assoc c, ← Nat.mul_pow]
  exact bound.trans (Nat.mul_le_mul_left _ (Nat.pow_le_pow_left (by omega) _))

variable {K : Fin n → Fin d → ℤ} {rows : Finset (Fin n)}
  {groups : Fin k → Finset (Fin n)} {h : Page d} {tags : Fin k → Tag}

/-- The pricing hypotheses follow from local checked geometry, including
the fact that each child label is realized by an original row. -/
theorem records (split : Split rows groups) (ok : geometryCheck K k rows groups h tags)
    (Q : Fin d → ℤ) (T : ℤ) (hd : d ≤ 128)
    (hk : ∀ i j, (K i j).natAbs ≤ 2^B)
    (hq : ∀ j, (Q j).natAbs ≤ 2^B) (ht : T.natAbs ≤ 2^B) :
    RecordBound B ((geometryFees d).headerBits h) ((geometryFees d).header h Q T) ∧
    ∀ c, RecordBound B ((geometryFees d).labelBits (tags c))
      ((geometryFees d).label h (tags c)) := by
  obtain ⟨valid, labels, rfl, page⟩ := ok
  have width := valid.width_le.trans hd
  have nonempty : rows.Nonempty := Finset.card_pos.mp (lt_of_lt_of_le (by decide) split.size)
  have sample : ∀ x ∈ h.data.sample, ∀ j, (x j).natAbs ≤ 2^B := by
    intro x hx
    obtain ⟨i, _, rfl⟩ := page.source x hx
    exact h.mask.project_le _ (hk i)
  have adjust := valid.adjust_le Q T hd nonempty (fun i _ => hk i) hq ht
  have lift : 2^B ≤ (2 : ℕ)^(2*B+8) :=
    Nat.pow_le_pow_right (by decide) (by omega)
  constructor
  · constructor
    · change Geometry.headerBits h.data ≤ _
      rw [page.built]
      exact Geometry.headerBits_le _ width page.cap sample
    · change Geometry.nodePrice h.data _ _ ≤ _
      rw [page.built]
      exact lift_cost (Geometry.nodePrice_le _ _ _ width page.cap
        (fun x hx j => (sample x hx j).trans lift)
        (fun j => (h.mask.project_le Q hq j).trans lift) adjust) le_rfl
  · intro c
    obtain ⟨i, hi⟩ := split.occupied c
    simp only [geometryFees, withTag_tag]
    rw [page.uniform c i hi]
    constructor
    · change Geometry.labelBits (Geometry.signature h.data _) ≤ _
      rw [page.built]
      exact Geometry.labelBits_le _ _ width page.cap sample
    · rw [page.built]
      exact lift_cost (Geometry.labelPrice_le _ _ width page.cap sample) (by omega)

end Wire

end KVReads.Halfspace
