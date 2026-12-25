module

public import CyclicCover.Proof
meta import CyclicCover.Proof

public section

open CyclicCover

/-- Restate the challenge using finite index types and literal forward steps. -/
theorem CyclicReview.finite_iff (d m a b : Nat) (hd : 0 < d) :
    (∃ layout : Fin m → Fin d × Fin d, ∀ x y : Fin d, ∃ i : Fin m,
      (∃ r : Fin a, ((layout i).1.val + r.val) % d = x.val) ∧
      (∃ r : Fin b, ((layout i).2.val + r.val) % d = y.val)) ↔
    d ≤ a * (m * b / d) ∧ d ≤ b * (m * a / d) := by
  constructor
  · rintro ⟨layout, h⟩
    let extend : Layout := fun i =>
      if hi : i < m then ((layout ⟨i, hi⟩).1.val, (layout ⟨i, hi⟩).2.val) else (0, 0)
    apply (solve d m a b hd).1.mp
    refine ⟨extend, ?_⟩
    intro x hx y hy
    obtain ⟨i, ⟨r, hr⟩, ⟨s, hs⟩⟩ := h ⟨x, hx⟩ ⟨y, hy⟩
    refine ⟨i.val, i.isLt, ?_⟩
    simp only [Hits, extend, dite_eq_left i.isLt, inside_iff hd,
      Nat.mod_eq_of_lt hx, Nat.mod_eq_of_lt hy]
    exact ⟨⟨r.val, r.isLt, hr⟩, ⟨s.val, s.isLt, hs⟩⟩
  · intro bounds
    let layout : Fin m → Fin d × Fin d := fun i =>
      (⟨(design d m b i.val).1 % d, Nat.mod_lt _ hd⟩,
       ⟨(design d m b i.val).2 % d, Nat.mod_lt _ hd⟩)
    refine ⟨layout, ?_⟩
    intro x y
    obtain ⟨hi, hx, hy⟩ := (solve d m a b hd).2 bounds x.val x.isLt y.val y.isLt
    obtain ⟨r, hr, er⟩ := (inside_iff hd).mp hx
    obtain ⟨s, hs, es⟩ := (inside_iff hd).mp hy
    refine ⟨⟨_, hi⟩, ⟨⟨r, hr⟩, ?_⟩, ⟨⟨s, hs⟩, ?_⟩⟩
    · simpa only [layout, Nat.mod_add_mod, Nat.mod_eq_of_lt x.isLt] using er
    · simpa only [layout, Nat.mod_add_mod, Nat.mod_eq_of_lt y.isLt] using es

#print axioms CyclicReview.finite_iff

def main : IO Unit := do
  let input ← IO.getStdin
  repeat
    let line ← input.getLine
    if line.isEmpty then break
    let [d, m, a, b] := (line.trimAscii.toString.splitOn " ").filterMap String.toNat?
      | throw (IO.userError "Expected d m a b")
    if feasible d m a b then
      let cells := if d ≤ 8 then List.range d else [0, 1, d / 2, d - 2, d - 1]
      let answers := cells.flatMap fun x => cells.map fun y =>
        let i := locate d m b x y
        let (u, v) := design d m b i
        [i, u, v]
      IO.println s!"{answers}"
    else
      IO.println "[]"
