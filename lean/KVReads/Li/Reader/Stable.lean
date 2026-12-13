module

public import KVReads.Li.Reader.Call

/-! # Stability of a finite observation

Fuel is a device for observing an unbounded loop. A caller that sees
a result always sees the eventual one. Enlarging the observation does
not run an additional attempt or incur a second charge. -/

@[expose] public section

namespace KVReads.Li

open Halfspace (lookup lookup_ofFn lookup_ofFn_eq)

variable {B m H : ℕ}

private theorem stable_pass (c : ℚ) (w d : ℕ) (box : Marks.Boxes m H)
    (x : Marks.Bits m) (start fuel more : ℕ)
    (ok : (Marks.observe c w d box x start fuel).1.isSome) :
    Marks.observe c w d box x start (fuel + more) = Marks.observe c w d box x start fuel := by
  induction fuel generalizing start with
  | zero => simp [Marks.observe] at ok
  | succ k ih =>
    rw [Nat.succ_add, Marks.observe, Marks.observe]
    cases ha : Marks.attempt c box x start with
    | some _ => rfl
    | none =>
      simp only [Marks.observe, ha] at ok
      rw [ih _ ok]

private theorem stable_block {c : ℚ} {w d : ℕ} {box : Marks.Boxes m H}
    {x : Marks.Bits m} {fuel : ℕ} {r : Marks.Receipt m H}
    (hr : Marks.run c w d box x fuel = some r) (more : ℕ) :
    Marks.run c w d box x (fuel + more) = some r := by
  have ok := congrArg Option.isSome hr
  simp only [Marks.run, Option.isSome_map, Option.isSome_some] at ok
  rwa [Marks.run, stable_pass _ _ _ _ _ _ _ _ ok]

theorem collected {α : Type} {f : Fin B → Option α} {r : Vector α B}
    (hr : collect f = some r) (j : Fin B) : f j = some (lookup r j) := by
  rw [collect] at hr
  split at hr
  · rename_i h
    rw [← Option.some.inj hr, lookup_ofFn, Option.some_get, lookup_ofFn]
  · contradiction

variable {s : Scores B m H} {v : Summary B H} {g : Grid H}
  {w fuel : ℕ} {x : Streams B m} {r : Reports B m H}

theorem observe_block (hr : observe s v g w x fuel = some r) (j : Fin B) :
    Marks.run (caps v g m j) w degree (Grid.boxes s v g j) (x j) fuel = some (lookup r j) := by
  rw [observe_eq] at hr
  exact collected hr j

theorem stable_reports (hr : observe s v g w x fuel = some r) (more : ℕ) :
    observe s v g w x (fuel + more) = some r := by
  rw [observe_eq, collect_of_some (fun j => stable_block (observe_block hr j) more)]
  have he : Vector.ofFn (lookup r) = r := by ext j hj; simp [Halfspace.lookup]
  rw [he]

theorem unique_reports {r' : Reports B m H} {k : ℕ}
    (hr : observe s v g w x fuel = some r) (hr' : observe s v g w x k = some r') :
    r = r' := by
  have eq := stable_reports hr k
  rw [Nat.add_comm, stable_reports hr' fuel] at eq
  exact (Option.some.inj eq).symm

end KVReads.Li
