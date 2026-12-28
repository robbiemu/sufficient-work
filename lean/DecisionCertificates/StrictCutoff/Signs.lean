module

/-!
The two sign tests in drafts/tc-selection-conditions.md, equations (2) and (3).
The list enumerates class IDs. P is the anchor mass, ω its candidate multiplier,
and r the unnormalized validation residual. Only P and r enter the setup sums.
-/

@[expose] public section

namespace DecisionCertificates.StrictCutoff.Signs

open Std Lean.Grind

variable {ι α : Type}

section Ring

variable [CommRing α]

def total (rows : List ι) (f : ι → α) : α := (rows.map f).sum

private theorem total_linear (rows : List ι) (f g h : ι → α) (d v : α)
    (row : ∀ i, f i * d = g i - h i * v) :
    total rows f * d = total rows g - total rows h * v := by
  induction rows with
  | nil => simp [total, Semiring.zero_mul, AddCommGroup.sub_self]
  | cons i rows ih =>
    have := row i
    simp only [total, List.map_cons, List.sum_cons] at ih ⊢
    grind

def psi (rows : List ι) (P r ω : ι → α) (s : α) : α :=
  total rows fun i => P i * ω i * (r i - s)

variable [LE α] [LT α] [IsLinearOrder α] [LawfulOrderLT α] [OrderedRing α]

/-- Multiplicative box on the candidate masses. -/
def InBox (P ω : ι → α) : Prop :=
  ∀ i, 0 < P i ∧ 1 ≤ ω i ∧ ω i ≤ 2

variable {rows : List ι} {P r ω : ι → α} {a b : α}

private theorem total_pos {f : ι → α} (h : ∀ i, 0 < f i) (hn : rows ≠ []) :
    0 < total rows f := by
  induction rows with
  | nil => contradiction
  | cons i rows ih =>
    have tail : 0 ≤ total rows f := by
      by_cases empty : rows = []
      · subst rows
        exact le_refl _
      · exact le_of_lt (ih empty)
    have := h i
    change 0 < f i + total rows f
    grind

theorem InBox.mass_pos (box : InBox P ω) (i : ι) : 0 < P i * ω i :=
  OrderedRing.mul_pos (box i).1 (lt_of_lt_of_le OrderedRing.zero_lt_one (box i).2.1)

theorem psi_antitone (box : InBox P ω) (hab : a ≤ b) :
    psi rows P r ω b ≤ psi rows P r ω a := by
  induction rows with
  | nil => exact le_refl _
  | cons i rows ih =>
    have hsub : r i - b ≤ r i - a := by grind
    exact OrderedAdd.add_le_add
      (OrderedRing.mul_le_mul_of_nonneg_left hsub (le_of_lt (box.mass_pos i))) ih

variable [DecidableLE α]

def A (rows : List ι) (P r : ι → α) (s : α) : α :=
  total rows fun i => P i * (if s ≤ r i then r i - s else 0)

def B (rows : List ι) (P r : ι → α) (s : α) : α :=
  total rows fun i => P i * (if s ≤ r i then 0 else s - r i)

private theorem row_bounds {p w : α} (r s : α) (hp : 0 < p) (lo : 1 ≤ w) (hi : w ≤ 2) :
    let a := p * (if s ≤ r then r - s else 0)
    let b := p * (if s ≤ r then 0 else s - r)
    a - 2 * b ≤ p * w * (r - s) ∧ p * w * (r - s) ≤ 2 * a - b := by
  dsimp only
  by_cases hs : s ≤ r
  · have h := OrderedRing.mul_nonneg (le_of_lt hp) (OrderedAdd.sub_nonneg_iff.mpr hs)
    have := OrderedRing.mul_le_mul_of_nonneg_right lo h
    have := OrderedRing.mul_le_mul_of_nonneg_right hi h
    grind
  · have h := OrderedRing.mul_nonneg (le_of_lt hp) (OrderedAdd.sub_nonneg_iff.mpr
      (le_of_lt (not_le.mp hs)))
    have := OrderedRing.mul_le_mul_of_nonneg_right lo h
    have := OrderedRing.mul_le_mul_of_nonneg_right hi h
    simp only [ite_eq_right hs, Semiring.mul_zero]
    rw [show p * w * (r - s) = -(w * (p * (s - r))) by grind]
    grind

/-- Equation (3) holds for every boundary, independently of the label. -/
theorem split_bounds (box : InBox P ω) (s : α) :
    A rows P r s - 2 * B rows P r s ≤ psi rows P r ω s ∧
    psi rows P r ω s ≤ 2 * A rows P r s - B rows P r s := by
  induction rows with
  | nil => simp [A, B, psi, total, Semiring.mul_zero, AddCommGroup.sub_self]
  | cons i rows ih =>
    obtain ⟨hp, lo, hi⟩ := box i
    have h := row_bounds (r i) s hp lo hi
    simp only [A, B, psi, total, List.map_cons, List.sum_cons] at ih ⊢
    grind

/-- Both bounds are attained when the multipliers can vary independently.
The witnesses need not arise from a common feature displacement. -/
theorem sharp (rows : List ι) (r : ι → α) (s : α) (positive : ∀ i, 0 < P i) :
    ∃ lo hi, InBox P lo ∧ InBox P hi ∧
      psi rows P r lo s = A rows P r s - 2 * B rows P r s ∧
      psi rows P r hi s = 2 * A rows P r s - B rows P r s := by
  refine ⟨fun i => if s ≤ r i then 1 else 2, fun i => if s ≤ r i then 2 else 1, ?_, ?_, ?_⟩
  · intro i
    exact ⟨positive i, by grind⟩
  · intro i
    exact ⟨positive i, by grind⟩
  · induction rows with
    | nil => simp [A, B, psi, total, Semiring.mul_zero, AddCommGroup.sub_self]
    | cons i rows ih =>
      simp only [A, B, psi, total, List.map_cons, List.sum_cons] at ih ⊢
      by_cases hs : s ≤ r i <;> simp only [hs, ↓reduceIte] <;> grind

/-- The flags apply independently. The label may equal a boundary.
The comparison with the exact zero cutoff is strict, even for H = 0. -/
def Decisions (rows : List ι) (P r : ι → α) (y : ι) (H S sL sH : α) : Prop :=
  (H = 0 → S = 0) ∧
  (r y ≤ sL → 2 * B rows P r sL < A rows P r sL → (0 < S ↔ 0 < H) ∧ (S < 0 ↔ H < 0)) ∧
  (sH ≤ r y → 2 * A rows P r sH < B rows P r sH → (0 < S ↔ H < 0) ∧ (S < 0 ↔ 0 < H))

/-- The denominator-cleared form of (2) suffices over any linearly ordered
commutative ring. No approximation of the multiplier or score is used. -/
theorem flag_decisions {y : ι} {S H D : α} (box : InBox P ω) (hD : 0 < D)
    (score : S * D = H * psi rows P r ω (r y)) (sL sH : α) :
    Decisions rows P r y H S sL sH := by
  have sign (u v : α) (eq : u * D = v * psi rows P r ω (r y)) :
      0 < u ↔ (0 < v ∧ 0 < psi rows P r ω (r y)) ∨ (v < 0 ∧ psi rows P r ω (r y) < 0) := by
    simpa [OrderedRing.mul_pos_iff, hD, not_lt_of_ge (le_of_lt hD)] using
      iff_of_eq (congrArg (0 < ·) eq)
  have above := sign S H score
  have below := sign (-S) (-H) (by rw [Ring.neg_mul, Ring.neg_mul, score])
  rw [OrderedAdd.neg_pos_iff, OrderedAdd.neg_pos_iff, OrderedAdd.neg_lt_iff,
    AddCommGroup.neg_zero] at below
  refine ⟨?_, ?_, ?_⟩
  · intro h
    grind
  · intro hy flag
    have lower := (split_bounds (rows := rows) (r := r) box sL).1
    have pos := lt_of_lt_of_le (OrderedAdd.sub_pos_iff.mpr flag)
      (le_trans lower (psi_antitone box hy))
    simp [above, below, pos, not_lt_of_ge (le_of_lt pos)]
  · intro hy flag
    have upper := (split_bounds (rows := rows) (r := r) box sH).2
    have neg : psi rows P r ω (r y) < 0 :=
      lt_of_le_of_lt (le_trans (psi_antitone box hy) upper) (by grind)
    simp [above, below, neg, not_lt_of_ge (le_of_lt neg)]

end Ring

section Field

variable [Field α] [DecidableEq ι]

def oneHot (y i : ι) : α := if y = i then 1 else 0

/-- This is R off t and R_t minus the entire validation mass at t. -/
def residual (rows : List ι) (R : ι → α) (t i : ι) : α :=
  R i - oneHot t i * total rows R

def gradientScore (rows : List ι) (P R ω : ι → α) (y t : ι) (H : α) : α :=
  H * total rows fun i =>
    (P i * ω i / total rows (fun j => P j * ω j) - oneHot y i) *
    (R i / total rows R - oneHot t i)

variable {rows : List ι} {P R ω : ι → α} {y : ι}

private theorem total_oneHot (distinct : rows.Nodup) (hy : y ∈ rows) (r : ι → α) :
    total rows (fun i => oneHot y i * r i) = r y := by
  suffices total rows (fun i => oneHot y i * r i) = if y ∈ rows then r y else 0 by
    rwa [ite_eq_left hy] at this
  clear hy
  induction rows with
  | nil => simp [total]
  | cons i rows ih =>
    obtain ⟨hi, rest⟩ := List.nodup_cons.mp distinct
    have tail := ih rest
    simp only [total, oneHot, List.map_cons, List.sum_cons, List.mem_cons] at tail ⊢
    grind

/-- Equation (2), from normalized masses and the two one-hot vectors. -/
theorem score_identity (distinct : rows.Nodup) (hy : y ∈ rows)
    (hZ : total rows (fun i => P i * ω i) ≠ 0) (hV : total rows R ≠ 0)
    (t : ι) (H : α) :
    let r := residual rows R t
    gradientScore rows P R ω y t H * (total rows (fun i => P i * ω i) * total rows R) =
      H * psi rows P r ω (r y) := by
  intro r
  let M := fun i => P i * ω i
  let Z := total rows M
  let V := total rows R
  let dot := fun i => (M i / Z - oneHot y i) * (R i / V - oneHot t i)
  have cleared := total_linear rows dot (fun i => M i * r i) (fun i => oneHot y i * r i)
      (Z * V) Z (by
    intro i
    have hm : M i / Z * Z = M i := Field.div_mul_cancel hZ
    have hr : R i / V * V = R i := Field.div_mul_cancel hV
    change (M i / Z - oneHot y i) * (R i / V - oneHot t i) * (Z * V) =
      M i * (R i - oneHot t i * V) - oneHot y i * (R i - oneHot t i * V) * Z
    grind)
  rw [total_oneHot distinct hy r] at cleared
  have shifted := total_linear rows (fun i => M i * (r i - r y)) (fun i => M i * r i)
      M 1 (r y) (by intro i; grind)
  rw [Semiring.mul_one] at shifted
  change H * total rows dot * (Z * V) = H * total rows (fun i => M i * (r i - r y))
  rw [Semiring.mul_assoc, cleared, shifted, CommRing.mul_comm (r y) Z]

variable [LE α] [LT α] [IsLinearOrder α] [LawfulOrderLT α] [OrderedRing α] [DecidableLE α]

/-- For normalized masses the denominators are positive and (2) follows.
The caller supplies the box and the label's side of each setup boundary.
No logit, exponential, feature-range or band estimate is assumed proved here. -/
theorem gradient_decisions (distinct : rows.Nodup) (hy : y ∈ rows)
    (box : InBox P ω) (positive : ∀ i, 0 < R i) (t : ι) (H sL sH : α) :
    Decisions rows P (residual rows R t) y H (gradientScore rows P R ω y t H) sL sH := by
  have hn := List.ne_nil_of_mem hy
  have hZ := total_pos box.mass_pos hn
  have hV := total_pos positive hn
  exact flag_decisions box (OrderedRing.mul_pos hZ hV)
    (score_identity distinct hy (Preorder.ne_of_gt hZ) (Preorder.ne_of_gt hV) t H) sL sH

end Field

/-- For t = 0 the residuals on these three classes are (-5, 1, 4).
Both flags hold at anchor mass 8. Lowering that mass to 4 makes the low
test an equality and the exact score zero. A multiplier of 5 instead of 2
reverses the low decision despite unchanged setup sums. -/
theorem three_classes :
    let rows := [0, 1, 2]
    let P := fun (a : Rat) (i : Nat) => if i = 2 then a else 1
    let R := P 4
    let r := residual rows R 0
    let ω := fun (w : Rat) (i : Nat) => if i = 0 then w else 1
    2 * B rows (P 8) r 1 < A rows (P 8) r 1 ∧
    2 * A rows (P 8) r 4 < B rows (P 8) r 4 ∧
    gradientScore rows (P 8) R (ω 2) 1 0 1 = 2 / 11 ∧
    gradientScore rows (P 8) R (ω 2) 2 0 (-1) = 7 / 22 ∧
    2 * B rows (P 4) r 1 = A rows (P 4) r 1 ∧
    gradientScore rows (P 4) R (ω 2) 1 0 1 = 0 ∧
    gradientScore rows (P 8) R (ω 5) 1 0 1 = -1 / 14 := by decide +kernel

end DecisionCertificates.StrictCutoff.Signs
