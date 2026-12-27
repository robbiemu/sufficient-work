import LossRectangles.Pruning

namespace LossRectangles

def allMasks : (n : Nat) → List (Mask n)
  | 0 => [()]
  | n + 1 => extend (allMasks n)

theorem mem_allMasks {n : Nat} (m : Mask n) : m ∈ allMasks n := by
  induction n with
  | zero => exact List.mem_cons_self
  | succ n ih => exact (mem_extend _ _).mpr (ih m.1)

def affordable {n : Nat} (v : World n) (budget : Nat) : List (Mask n) :=
  (allMasks n).filter fun m => decide (total v.cost m ≤ budget)

theorem mem_affordable {n budget : Nat} {v : World n} {m : Mask n} :
    m ∈ affordable v budget ↔ total v.cost m ≤ budget := by
  simp [affordable, mem_allMasks]

/-- Directly minimize the packed key among all affordable masks. -/
def reply {n : Nat} (stride : Nat) (v : World n) (budget : Nat) : Option (Mask n) :=
  (affordable v budget).minOn? (key stride v)

def Correct {n : Nat} (stride : Nat) (v : World n) (budget : Nat) : Option (Mask n) → Prop
  | none => Infeasible v budget
  | some m => Wins stride v budget m

theorem reply_correct {n : Nat} (stride : Nat) (v : World n) (budget : Nat) :
    Correct stride v budget (reply stride v budget) := by
  rw [reply, List.minOn?_eq_ite]
  split
  · exact ⟨mem_affordable.mp List.minOn_mem,
      fun _ fits => List.apply_minOn_le_of_mem (mem_affordable.mpr fits)⟩
  · rename_i empty
    intro m
    exact Nat.lt_of_not_ge (fun hm => empty (List.ne_nil_of_mem (mem_affordable.mpr hm)))

theorem reply_none_iff {n stride budget : Nat} {v : World n} :
    reply stride v budget = none ↔ Infeasible v budget := by
  have ok := reply_correct stride v budget
  cases eqn : reply stride v budget with
  | none =>
    rw [eqn] at ok
    exact iff_of_true rfl ok
  | some x =>
    rw [eqn] at ok
    exact iff_of_false (by simp) (fun h => Nat.not_lt_of_ge ok.1 (h x))

theorem reply_some_iff {n stride budget : Nat} (wide : 2 ^ n ≤ stride) {v : World n} {m : Mask n} :
    reply stride v budget = some m ↔ Wins stride v budget m := by
  have ok := reply_correct stride v budget
  cases eqn : reply stride v budget with
  | none =>
    rw [eqn] at ok
    exact iff_of_false (by simp) (fun win => Nat.not_lt_of_ge win.1 (ok m))
  | some x =>
    rw [eqn] at ok
    constructor
    · intro same
      exact Option.some.inj same ▸ ok
    · exact fun hm => congrArg some (wins_unique wide ok hm)

end LossRectangles
