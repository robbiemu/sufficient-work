module

public import DecisionCertificates.StrictCutoff.DotRadius
public import DecisionCertificates.StrictCutoff.Inflation
public import DecisionCertificates.StrictCutoff.MassChallenge

/-! Positive reductions for the dense scorer and one-block compact reader.
The arithmetic model charges every leaf and addition on the actual path.
Shifted mass errors, reduction errors, division and masking are separate. -/

@[expose] public section

namespace DecisionCertificates.StrictCutoff.Guard

open Std Lean.Grind OrderedRing Field.IsOrdered Signs Overlap Mass

attribute [local instance] Semiring.natCast

variable {ι α : Type} [Field α] [LE α] [LT α] [IsLinearOrder α]
    [LawfulOrderLT α] [OrderedRing α] {E : Exp α} {a b c : α}

def reductionCost (α : Type) [Field α] : α := 1 / 34359738368

def entryCost (r : α) := 2 * (tolerance α + r + reductionCost α) + δ α

def scoreCost (r s : α) := entryCost r + entryCost s + reductionCost α

theorem reduction_pos : (0 : α) < reductionCost α := by unfold reductionCost; grind

/-- Same exponent charge through an exact sum. -/
theorem sum_close {l : List ι} {x y : ι → α} (hc : 0 ≤ c)
    (h : ∀ i ∈ l, Near E (x i) (y i) c) : Near E (total l x) (total l y) c := by
  induction l with
  | nil => exact (Near.refl E (le_refl 0)).weaken hc
  | cons i l ih =>
    exact (h i List.mem_cons_self).add (ih (fun j hj => h j (List.mem_cons_of_mem _ hj)))

section Reduction

variable [Max α] [LawfulOrderSup α]

/-- The two sums identify the nominal expression and require a positive
reduction. A compact dot has up to 200000 entries followed by a final
join and the label term. Extra padded zero additions also count. -/
def Reduction (reported exact : α) : Prop :=
  ∃ (t : Dot.Tree α) (f : Nat → α), t.Valid (u α) ∧ t.depth ≤ 200004 ∧
    t.sum f = exact ∧ t.sum (Dot.mag ∘ f) = exact ∧ t.rounded f = reported

private theorem reduced_loss (E : Exp α) (hx : 0 ≤ a)
    (h : Dot.mag (b-a) ≤ 1 / 40000000000 * a) : Near E b a (reductionCost α) := by
  obtain ⟨hh, hl⟩ := max_le_iff.mp h
  have hb : 0 ≤ b := by grind
  have e := E.tangent (reductionCost α)
  have h1 := mul_le_mul_of_nonneg_left e hx
  have h2 := mul_le_mul_of_nonneg_left e hb
  refine ⟨hb, hx, le_of_lt reduction_pos, ?_, ?_⟩ <;> unfold reductionCost at * <;> grind

theorem reduced (E : Exp α) (h : Reduction b a) (hx : 0 ≤ a) :
    Near E b a (reductionCost α) := by
  obtain ⟨t, f, valid, depth, plain, positive, result⟩ := h
  have hu : (0 : α) ≤ u α := le_of_lt u_pos
  have size : 2 * ((200004 : Nat) : α) * u α ≤ 1 := by unfold u; grind
  have gap : Dot.gamma 200004 (u α) ≤ 1 / 40000000000 := by
    unfold Dot.gamma u
    grind
  have bound := Dot.Tree.roundoff hu valid depth f
  rw [plain, positive, result] at bound
  have coeff := le_trans (Dot.gamma_bound hu size).1 gap
  exact reduced_loss E hx (le_trans bound (mul_le_mul_of_nonneg_right coeff hx))

theorem reduce_close {x y : α} (r : Reduction x y) (h : Near E y a c) :
    Near E x a (reductionCost α + c) :=
  (reduced E r h.left).trans h

end Reduction
/-- Every normalized off-label entry and the separately reduced off-label
total use a common computed denominator. This includes a zero label slot. -/
structure Row (ι α : Type) where
  value : ι → α
  off : α

variable {rows : List ι} {label : ι} {x y : ι → α} {r : α → α}
    {v : Row ι α} {radius : α} [DecidableEq ι]

def Close (E : Exp α) (rows : List ι) (v : Row ι α) (p : ι → α) (c : α) : Prop :=
  (∀ i ∈ rows, Near E (v.value i) (p i) c) ∧ Near E v.off (total rows p) c

omit [LE α] [LT α] [IsLinearOrder α] [LawfulOrderLT α] [OrderedRing α] in
theorem off_sum (rows : List ι) (label : ι) (y : ι → α) :
    total rows (offLabel label (normalize rows y)) = total rows (offLabel label y) / total rows y := by
  suffices ∀ l : List ι, total l (offLabel label (normalize rows y)) =
      total l (offLabel label y) / total rows y from this rows
  intro l
  induction l with
  | nil => simp [total, Field.div_eq_mul_inv, Semiring.zero_mul]
  | cons i l ih =>
    change offLabel label (normalize rows y) i + total l _ =
      (offLabel label y i + total l _) / _
    rw [ih]
    simp only [offLabel, normalize, Field.div_eq_mul_inv]
    split <;> grind

variable [Max α] [LawfulOrderSup α]

/-- The mass bounds need only hold for the supplied IDs. The nominal
shifted masses are y. The positive sum supplies the softmax denominator. -/
structure Computed (E : Exp α) (rows : List ι) (label : ι) (radius : α)
    (x y : ι → α) (den rest : α) (r : α → α) (v : Row ι α) : Prop where
  radiusNonneg : 0 ≤ radius
  weights : ∀ i ∈ rows, Near E (x i) (y i) (tolerance α + radius)
  positive : 0 < total rows y
  denominator : Reduction den (total rows x)
  numerator : Reduction rest (total rows (offLabel label x))
  entries : ∀ i ∈ rows,
    let q := offLabel label x i / den
    Rounded r q ∧ v.value i = r q
  off : Rounded r (rest / den) ∧ v.off = r (rest / den)

omit [Max α] [LawfulOrderSup α] [DecidableEq ι] in
private theorem ratio {m M d D z : α} (hm : Near E m M c) (hd : Near E d D c)
    (hD : 0 < D) (hz : Rounded r (m/d) ∧ z = r (m/d)) :
    Near E z (M/D) (2*c + δ α) := by
  have h := hm.div hd hD
  rw [hz.2]
  exact ((hz.1.near E h.left).trans h).weaken (by grind)

theorem normalized_close {den rest : α}
    (h : Computed E rows label radius x y den rest r v) :
    Close E rows v (offLabel label (normalize rows y)) (entryCost radius) := by
  have cr : 0 ≤ tolerance α + radius := by
    have := h.radiusNonneg
    unfold tolerance
    grind
  have reducedDen := reduce_close h.denominator (sum_close cr h.weights)
  have off : ∀ i ∈ rows,
      Near E (offLabel label x i) (offLabel label y i) (tolerance α + radius) := by
    intro i hi
    unfold offLabel
    split
    · exact (Near.refl E (le_refl 0)).weaken cr
    · exact h.weights i hi
  constructor
  · intro i hi
    have hnum := (off i hi).weaken (show tolerance α + radius ≤
        reductionCost α + (tolerance α + radius) by have : 0 < reductionCost α := reduction_pos; grind)
    have hc := ratio hnum reducedDen h.positive (h.entries i hi)
    have heq : offLabel label (normalize rows y) i = offLabel label y i / total rows y := by
      simp only [offLabel, normalize, Field.div_eq_mul_inv]
      split <;> grind
    rw [heq]
    exact hc.weaken (by unfold entryCost; grind)
  · have hnum := reduce_close h.numerator (sum_close cr off)
    rw [off_sum]
    exact (ratio hnum reducedDen h.positive h.off).weaken (by unfold entryCost; grind)

end DecisionCertificates.StrictCutoff.Guard
