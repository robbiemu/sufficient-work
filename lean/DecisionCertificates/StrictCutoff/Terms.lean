module

public import DecisionCertificates.StrictCutoff.Gain

/-! From normalized approximations to the positive terms used before
cancellation. The measured reader sums in floating point, so the exact
summary equalities of Overlap are deliberately not assumed here. -/

@[expose] public section

namespace DecisionCertificates.StrictCutoff.Guard

open Std Lean.Grind OrderedRing Field.IsOrdered Signs Overlap Mass Inflation

variable {ι α : Type} [Field α] [LE α] [LT α] [IsLinearOrder α]
    [LawfulOrderLT α] [OrderedRing α] {E : Exp α} {a b c d x y : α}
    {rows : List ι} {K J : ι → Bool} {p q : ι → α} {v w : Row ι α}

private theorem dots (hv : Close E rows v p c) (hw : Close E rows w q d) (test : ι → Bool) :
    Near E (dot (rows.filter test) v.value w.value) (dot (rows.filter test) p q) (c+d) := by
  apply sum_close (by have := hv.2.cost; have := hw.2.cost; grind)
  intro i hi
  have hm := (List.mem_filter.mp hi).1
  exact (hv.1 i hm).mul (hw.1 i hm)

private theorem masked (hv : Close E rows v p c) (filter : ι → Bool) :
    ∀ i ∈ rows, Near E (mask filter v.value i) (mask filter p i) c := by
  intro i hi
  unfold mask
  split
  · exact (Near.refl E (le_refl 0)).weaken hv.2.cost
  · exact hv.1 i hi

section Max
variable [Max α] [LawfulOrderSup α]

private theorem maximum (h : Near E a b c) (k : Near E x y c) :
    Near E (max a x) (max b y) c := by
  have m := le_of_lt (E.pos c)
  exact ⟨le_trans h.left left_le_max, le_trans h.right left_le_max, h.cost,
    max_le_iff.mpr ⟨le_trans h.upper (mul_le_mul_of_nonneg_right left_le_max m),
      le_trans k.upper (mul_le_mul_of_nonneg_right right_le_max m)⟩,
    max_le_iff.mpr ⟨le_trans h.lower (mul_le_mul_of_nonneg_right left_le_max m),
      le_trans k.lower (mul_le_mul_of_nonneg_right right_le_max m)⟩⟩

theorem peak_close (hc : 0 ≤ c) (h : ∀ i ∈ rows, Near E (p i) (q i) c) :
    Near E (peak rows p) (peak rows q) c := by
  induction rows with
  | nil => exact (Near.refl E (le_refl 0)).weaken hc
  | cons i l ih =>
    exact maximum (h i List.mem_cons_self) (ih fun j hj => h j (List.mem_cons_of_mem _ hj))

end Max

section Min
variable [Min α] [LawfulOrderInf α]

omit [LT α] [LawfulOrderLT α] [OrderedRing α] in
private theorem minimum (h : Near E a b c) (k : Near E x y c) :
    Near E (min a x) (min b y) c := by
  refine ⟨le_min_iff.mpr ⟨h.left, k.left⟩, le_min_iff.mpr ⟨h.right, k.right⟩, h.cost, ?_, ?_⟩
  · rcases le_total (a := b) (b := y) with hb | hy
    · rw [show min b y = b from le_antisymm min_le_left (le_min_iff.mpr ⟨le_refl _, hb⟩)]; exact le_trans min_le_left h.upper
    · rw [show min b y = y from le_antisymm min_le_right (le_min_iff.mpr ⟨hy, le_refl _⟩)]; exact le_trans min_le_right k.upper
  · rcases le_total (a := a) (b := x) with ha | hx
    · rw [show min a x = a from le_antisymm min_le_left (le_min_iff.mpr ⟨le_refl _, ha⟩)]; exact le_trans min_le_left h.lower
    · rw [show min a x = x from le_antisymm min_le_right (le_min_iff.mpr ⟨hx, le_refl _⟩)]; exact le_trans min_le_right k.lower

end Min

variable [Max α] [LawfulOrderSup α] [Min α] [LawfulOrderInf α] [DecidableEq ι]
    {s : Reading α} {i j : ι}

/-- A term's nominal value is formed from the computed operands with exact
arithmetic. The trees model their actual final positive reductions, including
both joins and the label product when present. The tail has two reductions
followed by a minimum. Empty terms may use the zero tree. -/
structure Terms (rows : List ι) (v w : Row ι α) (i j : ι) (K J : ι → Bool)
    (s : Reading α) : Prop where
  positive : Reduction s.a (inspected rows v.value w.value K J + if i = j then v.off * w.off else 0)
  negative : Reduction s.b (v.value j * w.off + w.value i * v.off)
  tail : ∃ l r, s.u = min l r ∧
    Reduction l (peak rows (mask K v.value) * total rows (mask J w.value)) ∧
    Reduction r (total rows (mask K v.value) * peak rows (mask J w.value))

theorem positive_terms (hi : i ∈ rows) (hj : j ∈ rows)
    (hv : Close E rows v p c) (hw : Close E rows w q d)
    (steps : Terms rows v w i j K J s) :
    let e := reductionCost α + (c+d)
    Near E s.a (known rows p q i j K J) e ∧ Near E s.b (negative rows p q i j) e ∧
      Near E s.u (tailBound rows p q K J) e := by
  refine ⟨reduce_close steps.positive ?_, reduce_close steps.negative ?_, ?_⟩
  · have h := (dots hv hw J).add (dots hv hw (fun l => K l && !J l))
    apply h.add
    unfold labelTerm
    split
    · exact hv.2.mul hw.2
    · exact (Near.refl E (le_refl 0)).weaken h.cost
  · apply ((hv.1 j hj).mul hw.2).add
    rw [Semiring.add_comm c d]
    exact (hw.1 i hi).mul hv.2
  · obtain ⟨l, r, he, hl, hr⟩ := steps.tail
    have f := masked hv K
    have g := masked hw J
    rw [he]
    exact minimum
      (reduce_close hl ((peak_close hv.2.cost f).mul (sum_close hw.2.cost g)))
      (reduce_close hr ((sum_close hv.2.cost f).mul (peak_close hw.2.cost g)))

omit [Max α] [LawfulOrderSup α] [Min α] [LawfulOrderInf α] in
private theorem inflate {gain : α} (h : Near E a b c) (g : E.exp c ≤ gain) :
    a ≤ b * gain ∧ b ≤ a * gain :=
  ⟨le_trans h.upper (mul_le_mul_of_nonneg_left g h.right),
   le_trans h.lower (mul_le_mul_of_nonneg_left g h.left)⟩

theorem budget {r : α → α} {rx ry H : α}
    (hi : i ∈ rows) (hj : j ∈ rows)
    (hv : Close E rows v p (entryCost rx)) (hw : Close E rows w q (entryCost ry))
    (steps : Terms rows v w i j K J s) (gain : GainSteps r rx ry s.G)
    (feature : s.hLo ≤ H ∧ H ≤ s.hHi) :
    Budget s H (known rows p q i j K J) (negative rows p q i j) (tailBound rows p q K J) := by
  have g := gain_bound E gain
  rw [scoreCost, Semiring.add_comm] at g
  obtain ⟨pos, neg, tail⟩ := positive_terms hi hj hv hw steps
  exact ⟨lt_of_lt_of_le (E.pos _) g, feature, inflate pos g, inflate neg g, (inflate tail g).2⟩

end DecisionCertificates.StrictCutoff.Guard
