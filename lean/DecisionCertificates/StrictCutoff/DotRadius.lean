module

public import DecisionCertificates.StrictCutoff.Dot

/-!
The measured radius in scripts/replay_tc_t2_certified.py. The products and
additions in each norm obey the Reduction model. The nonnegative square root
and the four operations forming the radius obey the local binary64 model.
The packing difference, the two scalar constants and the widening casts
must be exact. This is a theorem about arithmetic, conditional on the
implementation realizing these operations and their local error bounds.
-/

@[expose] public section

namespace DecisionCertificates.StrictCutoff.Dot

open Std Lean.Grind

attribute [local instance] Semiring.natCast

variable {α : Type} [Field α] [Max α] [LE α] [LT α] [IsLinearOrder α]
  [LawfulOrderLT α] [OrderedRing α] [LawfulOrderSup α] {d : Nat}

/-- Local relative error for one operation on a nonnegative exact result. -/
def Rounded64 (x y : α) : Prop := mag (y - x) ≤ 1 / (2 : α) ^ 53 * x

private theorem Rounded64.lower {x y : α} (h : Rounded64 x y) :
    (1 - 1 / (2 : α) ^ 53) * x ≤ y := by
  have := (max_le_iff.mp h).2
  grind

/-- A measured norm can be bounded above by a maximum across rows.
The first case also allows a bypass for the unpacked feature difference. -/
def Measured (d : Nat) (x : Nat → α) (M : α) : Prop :=
  (0 ≤ M ∧ ∀ j < d, x j = 0) ∨
    ∃ (t : Tree α) (q m : α), Reduction t d ∧ 0 ≤ q ∧
      q ^ 2 = t.rounded (fun j => x j ^ 2) ∧ Rounded64 q m ∧ m ≤ M

/-- Two extra bits of slack beyond the reduction bound cover the square root. -/
theorem measured_norm {x : Nat → α} {M : α} (h : Measured d x M) :
    NormBound d x ((1 + 1 / (2 : α) ^ 40) * M) := by
  rcases h with ⟨pos, zero⟩ | ⟨t, q, m, ht, hq, sq, root, upper⟩
  · have empty : sumTo d (fun j => x j ^ 2) = 0 := by
      induction d with
      | zero => rfl
      | succ d ih =>
        change sumTo d _ + x d ^ 2 = 0
        rw [ih (fun j hj => zero j (by omega)), zero d (by omega)]
        grind
    exact ⟨by grind, empty ▸ OrderedRing.sq_nonneg⟩
  · let f := fun j => x j ^ 2
    have pos : 0 ≤ (1 - 1 / (2 : α) ^ 53) * q := by grind
    have lb := le_trans root.lower upper
    have under := le_trans (OrderedRing.mul_le_mul_of_nonneg_right lb pos)
      (OrderedRing.mul_le_mul_of_nonneg_left lb (le_trans pos lb))
    have sum := reduction_error ht f
    have id : mag ∘ f = f := by
      funext j
      have hn : 0 ≤ f j := OrderedRing.sq_nonneg
      exact le_antisymm (max_le_iff.mpr ⟨le_refl _, by grind⟩) left_le_max
    rw [id, show t.rounded f = q ^ 2 from sq.symm] at sum
    have lower := (max_le_iff.mp sum).2
    have positive : 0 ≤ M ^ 2 := OrderedRing.sq_nonneg
    exact ⟨by grind, by grind⟩

/-- M, E and Z are the reported maximum weight norm, packing norm and used
feature norm. The argument t is D u, with 2t exact in the wide arithmetic. -/
def Radius (M E Z t r : α) : Prop :=
  ∃ a b s : α,
    Rounded64 ((1 + 1 / (2 : α) ^ 32) * E) a ∧ Rounded64 (2 * t * Z) b ∧
    Rounded64 (a + b) s ∧ Rounded64 (M * s) r

omit [Max α] [LawfulOrderSup α] in
private theorem gamma_tight {D : Nat} {u : α} (hu : 0 ≤ u) (small : 3 * (D : α) * u ≤ 1) :
    gamma D u ≤ 3 / 2 * (D : α) * u := by
  have pos : 0 < 1 - (D : α) * u := by grind
  have nonneg := OrderedRing.mul_nonneg (OrderedRing.natCast_nonneg (a := D)) hu
  have := OrderedRing.mul_nonneg nonneg (OrderedAdd.sub_nonneg_iff.mpr small)
  unfold gamma
  apply (Field.IsOrdered.mul_le_mul_iff_of_pos_right pos).mp
  rw [Field.div_mul_cancel (Preorder.ne_of_gt pos)]
  grind

/-- Three roundings along each branch cover the four operations in Radius. -/
private theorem radius_lower {M E Z t r g : α} (hM : 0 ≤ M) (hE : 0 ≤ E) (hZ : 0 ≤ Z)
    (ht : 0 ≤ t) (hg : g ≤ 3 / 2 * t) (hr : Radius M E Z t r) :
    let k := 1 + 1 / (2 : α) ^ 40
    k * M * (k * E + g * (k * Z)) ≤ r := by
  obtain ⟨a, b, s, ha, hb, hs, outer⟩ := hr
  have pack := OrderedRing.mul_le_mul_of_nonneg_left ha.lower hM
  have dot := OrderedRing.mul_le_mul_of_nonneg_left hb.lower hM
  have add := OrderedRing.mul_le_mul_of_nonneg_left hs.lower hM
  have weight := outer.lower
  have me := OrderedRing.mul_nonneg hM hE
  have mz := OrderedRing.mul_nonneg hM hZ
  have mtz := OrderedRing.mul_nonneg mz ht
  have replace := OrderedRing.mul_le_mul_of_nonneg_left hg mz
  grind

/-- One candidate, one row, and either precision under the implemented cap.
Every error hypothesis is local to an operation or an input measurement. -/
theorem measured_logit {e : Errors α} {u M E Z r : α} {w x z : Nat → α}
    (full : 16 ∣ d) (cap : d ≤ 1024) (hu : 0 ≤ u) (prec : u ≤ 1 / 2 ^ 24)
    (h : e.Valid d u) (weight : Measured d w M)
    (packing : Measured d (fun j => x j - z j) E) (used : Measured d z Z)
    (ops : Radius M E Z (((d / 16 + 17 : Nat) : α) * u) r) :
    mag ((tile d e).rounded (fun j => w j * z j) - sumTo d (fun j => w j * x j)) ≤ r := by
  have depth : ((d / 16 + 17 : Nat) : α) ≤ ((81 : Nat) : α) :=
    OrderedRing.natCast_le_natCast_of_le _ _ (by omega)
  have small : 3 * ((d / 16 + 17 : Nat) : α) * u ≤ 1 := by
    have := OrderedRing.mul_le_mul_of_nonneg_right depth hu
    grind
  have half : 2 * ((d / 16 + 17 : Nat) : α) * u ≤ 1 := by grind
  have hw := measured_norm weight
  have he := measured_norm packing
  have hz := measured_norm used
  unfold NormBound at he
  rw [show (fun j => (x j - z j) ^ 2) = (fun j => (z j - x j) ^ 2) by
    funext j; grind] at he
  apply le_trans (logit full hu h half hw he hz)
  have := hw.1
  have := he.1
  have := hz.1
  exact radius_lower (by grind) (by grind) (by grind)
    (OrderedRing.mul_nonneg OrderedRing.natCast_nonneg hu)
    (by have := gamma_tight hu small; grind) ops

/-- One nonzero feature 1+2⁻¹⁰ is packed to 1. All subsequent dot operations
are exact, yet the arithmetic allowance alone misses the original logit. -/
theorem packing_example :
    let e : Errors Rat := ⟨fun _ => 0, fun _ => 0, fun _ => 0⟩
    let w : Nat → Rat := fun j => if j = 0 then 1 else 0
    let x : Nat → Rat := fun j => if j = 0 then 1025/1024 else 0
    let u : Rat := 1 / 2 ^ 24
    let r : Rat := 4304404481/4398046511104
    e.Valid 16 u ∧ Measured 16 w 1 ∧ Measured 16 (fun j => x j - w j) (1/1024) ∧
      Radius 1 (1/1024) 1 (18*u) r ∧ (tile 16 e).rounded (fun j => w j * w j) = 1 ∧
      sumTo 16 (fun j => w j * x j) = 1025/1024 ∧ 2 * 18 * u < 1/1024 ∧ 1/1024 < r := by
  let e : Errors Rat := ⟨fun _ => 0, fun _ => 0, fun _ => 0⟩
  have valid (u : Rat) (hu : 0 ≤ u) : e.Valid 16 u := by
    constructor <;> intro _ _ <;> exact hu
  have h : Reduction (tile 16 e) 16 :=
    ⟨tile_valid (valid _ (by decide +kernel)), le_trans (tile_depth _ _) (by decide +kernel),
      tile_sum (by decide +kernel) e⟩
  dsimp only
  refine ⟨valid _ (by decide +kernel), Or.inr ⟨_, 1, 1, h, ?_⟩,
    Or.inr ⟨_, 1/1024, 1/1024, h, ?_⟩,
    ⟨4294967297/4398046511104, 9/4194304, 4304404481/4398046511104, ?_⟩, by decide +kernel⟩
  · simp only [Rounded64, e]; decide +kernel
  · simp only [Rounded64, e]; decide +kernel
  · unfold Rounded64; decide +kernel

end DecisionCertificates.StrictCutoff.Dot
