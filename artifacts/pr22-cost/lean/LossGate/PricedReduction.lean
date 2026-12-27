module

public import LossGate.PricedStaircase

/-! Factor every binary row into a constant and, when its objectives
conflict, a positive extra cost and key gain. The unsigned mask is
already in the packed key, including on rows with equal first losses. -/

@[expose] public section

namespace LossGate.Priced

open Global (State stateOf offset sortLE stateStep)

def zero : State := ⟨0, 0⟩

@[simp] theorem addZero (x : State) : x.add zero = x := by cases x; rfl

theorem swapOffsets (x a b : State) : (x.add a).add b = (x.add b).add a := by
  simp [Global.State.add, Nat.add_left_comm, Nat.add_comm]

private theorem interchange (a b c d : State) : (a.add b).add (c.add d) = (a.add c).add (b.add d) := by
  simp [Global.State.add, Nat.add_left_comm, Nat.add_comm]

/-- All attainable sums of the binary moves in a list, before adding the constants. -/
def Reach : List Move → State → Prop
  | [], x => x = zero
  | m :: ms, x => ∃ b y, Reach ms y ∧ x = y.add (m.choice b)

theorem reachPerm {ms ns : List Move} (perm : ms.Perm ns) (x : State) : Reach ms x ↔ Reach ns x := by
  induction perm generalizing x with
  | nil => rfl
  | cons m p ih => simp [Reach, ih]
  | swap m j rest =>
    constructor <;> rintro ⟨a, _, ⟨b, y, hy, rfl⟩, rfl⟩ <;>
      exact ⟨b, _, ⟨a, y, hy, rfl⟩, swapOffsets ..⟩
  | trans p q ih₁ ih₂ => exact (ih₁ x).trans (ih₂ x)

structure Factor where
  base : State
  move : Option Move

def Factor.part (f : Factor) (b : Bool) : State := f.move.elim zero (·.choice b)

/-- ref has the minimum (cost, packed key) in the row. If the other key
is cheaper, keep both choices. Otherwise the reference dominates the row. -/
def byRef (ref other : State) : Factor :=
  if other.key < ref.key then
    ⟨⟨ref.cost, other.key⟩, some ⟨other.cost - ref.cost, ref.key - other.key⟩⟩
  else ⟨ref, none⟩

def factor (x y : State) : Factor := if sortLE x y then byRef x y else byRef y x

structure FactorSpec (x y : State) (f : Factor) : Prop where
  real : ∀ b, f.base.add (f.part b) = x ∨ f.base.add (f.part b) = y
  cover : ∀ z, z = x ∨ z = y → ∃ b, Dominates (f.base.add (f.part b)) z
  positive : ∀ m, f.move = some m → 0 < m.cost ∧ 0 < m.gain

private theorem byRefSpec (x y : State) (order : sortLE x y) : FactorSpec x y (byRef x y) := by
  have le := of_decide_eq_true order
  by_cases improves : y.key < x.key
  · have cost : x.cost < y.cost := by omega
    have stay : (byRef x y).base.add ((byRef x y).part false) = x := by
      cases x; dsimp only at improves; simp [byRef, improves, Factor.part, Global.State.add, Move.choice]; omega
    have flip : (byRef x y).base.add ((byRef x y).part true) = y := by
      cases y; dsimp only at improves cost; simp [byRef, improves, Factor.part, Global.State.add, Move.choice]; omega
    refine ⟨?_, ?_, ?_⟩
    · intro b
      cases b
      · exact Or.inl stay
      · exact Or.inr flip
    · rintro z (rfl | rfl)
      · exact ⟨false, by rw [stay]; exact ⟨Nat.le_refl _, Nat.le_refl _⟩⟩
      · exact ⟨true, by rw [flip]; exact ⟨Nat.le_refl _, Nat.le_refl _⟩⟩
    · intro m h
      simp [byRef, improves] at h
      subst m
      exact ⟨by dsimp; omega, by dsimp; omega⟩
  · have same (b : Bool) : (byRef x y).base.add ((byRef x y).part b) = x := by
      simp [byRef, improves, Factor.part]
    refine ⟨fun b => Or.inl (same b), ?_, by simp [byRef, improves]⟩
    rintro z (rfl | rfl) <;> refine ⟨false, ?_⟩ <;> rw [same] <;> exact ⟨by omega, by omega⟩

theorem factorSpec (x y : State) : FactorSpec x y (factor x y) := by
  by_cases first : sortLE x y
  · simpa [factor, first] using byRefSpec x y first
  · have last : sortLE y x := by simp [sortLE] at first ⊢; omega
    have h := byRefSpec y x last
    rw [factor, ite_eq_right first]
    exact ⟨fun b => (h.real b).symm, fun z hz => h.cover z hz.symm, h.positive⟩

private theorem reachFactor (f : Factor) (ms : List Move) (s : State) :
    Reach (f.move.toList ++ ms) s ↔ ∃ b y, Reach ms y ∧ s = y.add (f.part b) := by
  cases f with
  | mk base m =>
    cases m <;> simp [Factor.part, Reach]

structure Reduction where
  base : State
  moves : List Move

def prepare (c : Truth) (width : Nat) : Nat → Reduction
  | 0 => ⟨zero, []⟩
  | i+1 =>
    let prev := prepare c width i
    let f := factor (offset c width i false) (offset c width i true)
    ⟨prev.base.add f.base, f.move.toList ++ prev.moves⟩

structure ReductionSpec (c : Truth) (width i : Nat) (r : Reduction) : Prop where
  real : ∀ x, Reach r.moves x → ∃ m < 2^i, r.base.add x = stateOf c width i m
  cover : ∀ m < 2^i, ∃ x, Reach r.moves x ∧ Dominates (r.base.add x) (stateOf c width i m)
  positive : ∀ m ∈ r.moves, 0 < m.cost ∧ 0 < m.gain

/-- Every attainable reduced sum is an original mask. Every original mask
has a reduced sum at no larger cost and no larger packed key. -/
theorem prepareSpec (c : Truth) (n i : Nat) : ReductionSpec c n i (prepare c n i) := by
  induction i with
  | zero =>
    refine ⟨?_, ?_, by simp [prepare]⟩
    · intro s hs
      change s = zero at hs
      subst s
      exact ⟨0, by decide, by simp [prepare, stateOf, total, Global.pack, zero, Global.State.add]⟩
    · intro m hm
      have eq : m = 0 := by simpa using hm
      subst m
      exact ⟨zero, rfl, by simp [prepare, stateOf, total, Global.pack, zero, Global.State.add, Dominates]⟩
  | succ i ih =>
    let prev := prepare c n i
    let f := factor (offset c n i false) (offset c n i true)
    have row : FactorSpec _ _ f := factorSpec _ _
    change ReductionSpec c n (i+1) ⟨prev.base.add f.base, f.move.toList ++ prev.moves⟩
    constructor
    · intro s hs
      obtain ⟨flipped, y, hy, rfl⟩ := (reachFactor f prev.moves s).mp hs
      obtain ⟨k, small, tail⟩ := ih.real y hy
      have spec : ∃ b, f.base.add (f.part flipped) = offset c n i b := by
        rcases row.real flipped with eq | eq
        · exact ⟨false, eq⟩
        · exact ⟨true, eq⟩
      obtain ⟨b, localEq⟩ := spec
      refine ⟨_, joinMask b small, ?_⟩
      rw [stateStep c n b small]
      change (prev.base.add f.base).add (y.add (f.part flipped)) = _
      rw [interchange, localEq]
      exact congrArg (·.add (offset c n i b)) tail
    · intro m hm
      obtain ⟨b, k, small, rfl⟩ := splitMask hm
      obtain ⟨y, hy, tail⟩ := ih.cover k small
      obtain ⟨flipped, localDom⟩ := row.cover (offset c n i b) (by cases b <;> simp)
      refine ⟨y.add (f.part flipped),
        (reachFactor f prev.moves _).mpr ⟨flipped, y, hy, rfl⟩, ?_⟩
      rw [stateStep c n b small]
      change Dominates ((prev.base.add f.base).add _) _
      rw [interchange]
      exact domAdd tail localDom
    · intro m hm
      rcases List.mem_append.mp hm with here | old
      · exact row.positive m (Option.mem_toList.mp here)
      · exact ih.positive m old

end LossGate.Priced
