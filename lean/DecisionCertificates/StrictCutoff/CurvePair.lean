module

public import DecisionCertificates.StrictCutoff.CurveLinear

/-! Ordinary rational embedding and a complete mixed pair at the exact budget.
The two free second entries here are the only measured variables. -/

@[expose] public section

namespace DecisionCertificates.StrictCutoff.Curve.Pair

open Std Lean.Grind OrderedRing Field.IsOrdered Prefix.Coefficients

attribute [local instance] Semiring.natCast Ring.intCast

variable {α : Type} [Field α] [LE α] [LT α] [IsLinearOrder α] [LawfulOrderLT α] [OrderedRing α]

def embed (x : Rat) : α := (x.num : α) / (x.den : α)

theorem positiveDen (x : Rat) : 0 < (x.den : α) := by
  obtain ⟨m, h⟩ := Nat.exists_eq_succ_of_ne_zero x.den_nz
  have : 0 ≤ (m : α) := natCast_nonneg
  rw [h, Semiring.natCast_succ]
  grind

theorem clearEmbed (x : Rat) : embed x * (x.den : α) = (x.num : α) :=
  Field.div_mul_cancel (Preorder.ne_of_gt (positiveDen x))

theorem clearNormalize (r : Rat) (n : Int) (d : Nat) (hd : d ≠ 0)
    (eq : r = Rat.normalize n d hd) : (embed r : α) * d = n := by
  obtain ⟨m, _, hn, hm⟩ := Rat.normalize_num_den' n d hd
  rw [← eq] at hn hm
  rw [hm, hn, Semiring.natCast_mul, Ring.intCast_mul, Ring.intCast_natCast,
    ← Semiring.mul_assoc, clearEmbed]

private theorem unique (x y : Rat) {u v : α}
    (h : u * (x.den * (y.den : α)) = v * (x.den * (y.den : α))) : u = v := by
  have pos : (0:α) < x.den * (y.den : α) := mul_pos (positiveDen x) (positiveDen y)
  exact le_antisymm ((mul_le_mul_iff_of_pos_right pos).mp (le_of_eq h))
    ((mul_le_mul_iff_of_pos_right pos).mp (le_of_eq h.symm))

theorem embedMul (x y : Rat) : (embed (x*y) : α) = embed x * embed y := by
  apply unique x y
  rw [← Semiring.natCast_mul, clearNormalize _ _ _ _ (Rat.mul_def x y), Ring.intCast_mul,
    Semiring.natCast_mul, ← clearEmbed x, ← clearEmbed y]
  grind

theorem embedAdd (x y : Rat) : (embed (x+y) : α) = embed x + embed y := by
  apply unique x y
  rw [← Semiring.natCast_mul, clearNormalize _ _ _ _ (Rat.add_def x y), Ring.intCast_add,
    Ring.intCast_mul, Ring.intCast_mul, Ring.intCast_natCast, Ring.intCast_natCast,
    Semiring.natCast_mul, ← clearEmbed x, ← clearEmbed y]
  grind

theorem embedUnit (x : Rat) (small : x.abs ≤ 1) : (embed x : α) ≤ 1 := by
  have h : x ≤ 1 := by
    rcases Rat.le_total (a:=0) (b:=x) with h|h
    · rwa [Rat.abs_of_nonneg h] at small
    · exact Rat.le_trans h (by decide)
  rw [Rat.le_iff] at h
  simp only [Rat.den_ofNat, Rat.num_ofNat, Int.cast_ofNat_Int, Int.mul_one, Int.one_mul] at h
  obtain ⟨m, hm⟩ := Int.le.dest h
  have hm' := congrArg (fun n : Int => (n : α)) hm
  simp only [Ring.intCast_add, Ring.intCast_natCast] at hm'
  rw [← mul_le_mul_iff_of_pos_right (positiveDen x), clearEmbed, Semiring.one_mul]
  have : 0 ≤ (m:α) := natCast_nonneg
  grind

def canon : Lift α where
  val := embed
  zero := by simp only [embed, Rat.den_ofNat, Rat.num_ofNat, Ring.intCast_zero, Semiring.natCast_one]; grind
  one := by simp only [embed, Rat.den_ofNat, Rat.num_ofNat, Ring.intCast_one, Semiring.natCast_one]; grind
  neg := by
    have hn : ((-1:Rat).num) = (-1:Int) := by decide +kernel
    have hd : ((-1:Rat).den) = 1 := by decide +kernel
    simp only [embed, hn, hd, Ring.intCast_neg, Ring.intCast_one, Semiring.natCast_one]
    grind
  mul := embedMul
  unit := embedUnit

theorem at3 : (canon (α:=α)).val 3 = 3 := by
  change embed 3 = (3:α)
  simp only [embed, Rat.den_ofNat, Rat.num_ofNat, Semiring.natCast_one]
  grind

theorem at32 : (canon (α:=α)).val (3/2) = 3/2 := by
  change embed (3/2) = (3:α)/2
  have hn : ((3/2:Rat).num) = (3:Int) := by decide +kernel
  have hd : ((3/2:Rat).den) = 2 := by decide +kernel
  rw [embed, hn, hd, Ring.intCast_ofNat, ← Semiring.ofNat_eq_natCast]

theorem atNat (d : Nat) : (canon (α:=α)).val (d:Rat) = d := by
  change embed (d:Rat) = (d:α)
  simp only [embed, Rat.den_natCast, Rat.num_natCast, Ring.intCast_natCast, Semiring.natCast_one]
  grind

theorem step (d : Nat) :
    let r := (↑(d+1) : Rat)
    0 < 3 / r ∧ ((d : α) + 1) * (canon (α:=α)).val (3 / r) = 3 := by
  intro r
  have pos : 0 < r := Rat.natCast_pos.mpr (Nat.zero_lt_succ d)
  constructor
  · rw [Rat.div_def]
    exact Rat.mul_pos (by decide) (Rat.inv_pos.mpr pos)
  · have h := congrArg (canon (α:=α)).val (Rat.div_mul_cancel (a:=3) (Rat.ne_of_gt pos))
    rw [canon.mul, at3] at h
    have hh : (canon (α:=α)).val r = (d:α)+1 := by
      rw [show r = (↑(d+1) : Rat) by rfl, atNat, Semiring.natCast_succ]
    rw [hh] at h
    exact (CommSemiring.mul_comm _ _).trans h

/-- Use high class 0 and validation label 3. -/
def W : Nat → Row α
  | 0 => ⟨2, 0, 0⟩
  | 1 => ⟨-15/4, 13, -8⟩
  | 2 => ⟨-28, 32, -8⟩
  | _ => ⟨0, 0, 0⟩

def pos (i : Nat) : α := if i = 1 then 1 else 2
def bits (i : Nat) := decide (i = 1)
def selected (i : Fin 2) := if i = 0 then 1 else 2
def key : Nat → Option (Fin 2)
  | 1 => some 0
  | 2 => some 1
  | _ => none
def rest (i : Fin 2) := if i = 0 then [2] else [1]
def dv (i : Nat) := i - 1
def dc (_ : Fin 2) (_ : Nat) := 0
def z (i : Fin 2) : α := if i = 0 then -1/40 else 1/40
def scale (i : Fin 2) : Rat := if i = 0 then 3 else 3/2

theorem layout (i : Fin 2) : Layout [0, 3, 1, 2] (rest i) [] (rest i) (W (α := α)) pos 0 3
    (selected i) dv (dc i) (z i) := by
  have hi : i = 0 ∨ i = 1 := by omega
  rcases hi with rfl|rfl
  · refine ⟨by decide, .refl _, .refl _, rfl, rfl, ?_, by decide, ?_, by decide, by decide, ?_⟩
    · simp [z]; grind
    · simp [rest, selected, pos, dv]; grind
    · simp [rest, selected, pos, dc]; grind
  · refine ⟨by decide, .cons _ (.cons _ (.swap _ _ _)), .refl _, rfl, rfl, ?_, by decide, ?_, by decide, by decide, ?_⟩
    · simp [z]; grind
    · simp [rest, selected, pos, dv]; grind
    · simp [rest, selected, pos, dc]; grind

theorem edge (i : Fin 2) : budget (selected i :: rest i) (W (α := α)) pos bits = 1/16 := by
  have hi : i = 0 ∨ i = 1 := by omega
  rcases hi with rfl|rfl <;> simp [budget, Signs.total, selected, rest, W, pos, bits, error, a, b, eval, base] <;> grind

def panel (c : Lift α) (h3 : c.val 3 = 3) (h32 : c.val (3/2) = 3/2) : Panel Nat α 2 where
  rows := [0,3,1,2]
  high := 0
  target := 3
  W := W
  pos := pos
  bits := bits
  selected := selected
  key := key
  index := by intro i; have hi : i = 0 ∨ i = 1 := by omega
              rcases hi with rfl|rfl <;> rfl
  skipHigh := rfl
  skipTarget := rfl
  rest := rest
  left := fun _ => []
  right := rest
  dv := dv
  dc := dc
  z := z
  layout := layout
  pass := fun i => le_of_eq (edge i)
  scale := scale
  cast := c
  positive := by intro i; unfold scale; split <;> decide +kernel
  step := by
    intro i
    have hi : i = 0 ∨ i = 1 := by omega
    rcases hi with rfl|rfl <;> simp [pos, selected, scale, h3, h32] <;> grind

variable [DecidableLT α] (c : Lift α) (h3 : c.val 3 = 3) (h32 : c.val (3/2) = 3/2) (E : Mass.Exp α)

theorem exact_two :
    let p := panel c h3 h32
    let t := fun (x : Vec 2) i => some (p.decisions E x i)
    t (fun _ => 0) 0 = some true ∧ t (fun _ => 0) 1 = some false ∧
    Linear.Reads (fun _ => 0) 2 t ∧ ¬ Linear.Reads (fun _ => 0) 1 t := by
  intro p t
  refine ⟨?_, ?_, Linear.sharp _ _, ?_⟩
  · exact congrArg some (p.original E 0)
  · exact congrArg some (p.original E 1)
  · intro one
    have bad := p.necessary E one (fun i => ⟨_, rfl⟩) (by intro x i b eq; exact (Option.some.inj eq).symm)
    omega

theorem exact_two_of_exp :
    let p := panel (canon (α:=α)) at3 at32
    let t := fun (x : Vec 2) i => some (p.decisions E x i)
    budget [1,2] (W (α:=α)) pos bits = 1/16 ∧
    t (fun _ => 0) 0 = some true ∧ t (fun _ => 0) 1 = some false ∧
    Linear.Reads (fun _ => 0) 2 t ∧ ¬ Linear.Reads (fun _ => 0) 1 t :=
  ⟨edge 0, exact_two canon at3 at32 E⟩

end DecisionCertificates.StrictCutoff.Curve.Pair
