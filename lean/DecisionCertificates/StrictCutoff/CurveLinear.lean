module

public import DecisionCertificates.StrictCutoff.Curve
public import DecisionCertificates.StrictCutoff.Linear

/-! One rational coordinate for each claimed label. Initial point zero
represents no change to the supplied head. Transcripts may be adaptive. -/

@[expose] public section

namespace DecisionCertificates.StrictCutoff.Curve

open Std Lean.Grind OrderedRing Field.IsOrdered Mass Prefix.Coefficients

attribute [local instance] Semiring.natCast

variable {ι α : Type} {n k : Nat} [Field α] [LE α] [LT α] [IsLinearOrder α]
  [LawfulOrderLT α] [OrderedRing α]

/-- The intended interpretation is the usual embedding of the rationals.
Only the following properties of the embedding are needed. -/
structure Lift (α : Type) [Field α] [LE α] where
  val : Rat → α
  zero : val 0 = 0
  one : val 1 = 1
  neg : val (-1) = -1
  mul : ∀ x y, val (x*y) = val x * val y
  unit : ∀ x, x.abs ≤ 1 → val x ≤ 1

/-- The selected distinct labels may be a subset of the batch. Each uses
the same underlying head, validation example, and template. The scale
at selected label i is 3 divided by its positive integer position. -/
structure Panel (ι α : Type) [Field α] [LE α] [LT α] (n : Nat) where
  rows : List ι
  high : ι
  target : ι
  W : ι → Row α
  pos : ι → α
  bits : ι → Bool
  selected : Fin n → ι
  key : ι → Option (Fin n)
  index : ∀ i, key (selected i) = some i
  skipHigh : key high = none
  skipTarget : key target = none
  rest : Fin n → List ι
  left : Fin n → List ι
  right : Fin n → List ι
  dv : ι → Nat
  dc : Fin n → ι → Nat
  z : Fin n → α
  layout : ∀ i, Layout rows (rest i) (left i) (right i) W pos high target
    (selected i) dv (dc i) (z i)
  pass : ∀ i, budget (selected i :: rest i) W pos bits ≤ 1/16
  scale : Vec n
  cast : Lift α
  positive : ∀ i, 0 < scale i
  step : ∀ i, pos (selected i) * cast.val (scale i) = 3

namespace Panel

variable (p : Panel ι α n)

def delta (x : Vec n) (r : ι) : α :=
  match p.key r with
  | none => 0
  | some i => p.cast.val (x i)

def move (x : Vec n) (r : ι) : Row α :=
  { p.W r with w1 := (p.W r).w1 + p.delta x r }

def sign (i : Fin n) : Rat := if p.bits (p.selected i) then 1 else -1

def impact (x : Vec n) (i : Fin n) (r : ι) : α :=
  p.pos (p.selected i) * p.delta x r

omit [IsLinearOrder α] [LawfulOrderLT α] [OrderedRing α] in
theorem variation (x : Vec n) (i : Fin n) (r : ι) :
    eval (p.move x r) (p.pos (p.selected i)) (p.z i) =
      eval (p.W r) (p.pos (p.selected i)) (p.z i) + p.impact x i r := by
  unfold eval move impact
  simp only
  grind

theorem face (i : Fin n) (v : Vec n) (small : ∀ j, (v j).abs ≤ 1)
    (own : v i = p.sign i) :
    let u := p.impact (fun j => p.scale i * v j) i
    u p.high = 0 ∧ u p.target = 0 ∧ (∀ j, u j ≤ 3) ∧
      base (p.bits (p.selected i)) + u (p.selected i) = base (!p.bits (p.selected i)) := by
  dsimp only
  have hi := p.step i
  have entry (r : ι) (j : Fin n) (eq : p.key r = some j) :
      p.impact (fun l => p.scale i * v l) i r = 3 * p.cast.val (v j) := by
    simp only [impact, delta, eq, p.cast.mul, ← Semiring.mul_assoc, hi]
  refine ⟨by simp [impact, delta, p.skipHigh, Semiring.mul_zero],
    by simp [impact, delta, p.skipTarget, Semiring.mul_zero], ?_, ?_⟩
  · intro r
    cases e : p.key r with
    | none =>
      simp only [impact, delta, e, Semiring.mul_zero]
      grind
    | some j =>
      rw [entry r j e]
      have := p.cast.unit _ (small j)
      grind
  · rw [entry _ _ (p.index i), own]
    cases e : p.bits (p.selected i) <;>
      simp only [sign, base, e, Bool.not_true, Bool.not_false, Bool.false_eq_true,
        ↓reduceIte, p.cast.neg, p.cast.one] <;> grind

variable [DecidableEq ι] [DecidableLT α] (E : Exp α)

/-- This is the actual strict decision on the changed weight rows. The
validation logits are unchanged because the first coordinates are fixed. -/
def decisions (x : Vec n) (i : Fin n) : Bool :=
  decide (1/4 < truth E p.rows (p.move x) p.pos (p.selected i) p.target (p.z i) (fun _ => 0))

theorem original (i : Fin n) :
    p.decisions E (fun _ => 0) i = p.bits (p.selected i) := by
  have h : p.move (fun _ => 0) = p.W := by
    funext r
    cases e : p.key r <;> simp [move, delta, e, p.cast.zero, Semiring.add_zero]
  unfold decisions
  rw [h]
  exact answer E (p.layout i) (p.pass i)

theorem flips : Linear.Flips (fun _ => 0) (p.decisions E) p.sign p.scale := by
  intro i
  refine ⟨by unfold sign; split <;> simp, p.positive i, ?_⟩
  intro v small own
  let x := fun j => p.scale i * v j
  have moveEq : truth E p.rows (p.move x) p.pos (p.selected i) p.target (p.z i) (fun _ => 0) =
      truth E p.rows p.W p.pos (p.selected i) p.target (p.z i) (p.impact x i) := by
    unfold truth
    simp only [Semiring.add_zero, variation]
    rfl
  obtain ⟨h1, h2, h3, h4⟩ := p.face i v small own
  have ans := solve E _ _ _ _ _ _ _ _ _ _ _ _ _ (p.layout i) (p.pass i)
    (p.impact x i) (!(p.bits (p.selected i))) h1 h2 (fun r _ => h3 r) h4
  simp only [Rat.zero_add, original]
  change p.decisions E x i ≠ p.bits (p.selected i)
  unfold decisions
  rw [moveEq]
  cases e : p.bits (p.selected i) with
  | false =>
    have := ans.1 (by rw [e]; rfl)
    rw [decide_eq_true this]
    decide
  | true =>
    have := ans.2 (by rw [e]; rfl)
    rw [decide_eq_false (not_lt_of_ge (le_of_lt this))]
    decide

/-- A universally sound adaptive linear certifier claiming n selected
labels at the checked head requires at least n scalar reads. -/
theorem necessary {t : Vec n → Fin n → Option Bool}
    (reads : Linear.Reads (fun _ => 0) k t)
    (claimed : ∀ i, ∃ b, t (fun _ => 0) i = some b)
    (sound : ∀ x i b, t x i = some b → b = p.decisions E x i) : n ≤ k :=
  Linear.certified (p.flips E) reads claimed sound

end Panel

end DecisionCertificates.StrictCutoff.Curve
