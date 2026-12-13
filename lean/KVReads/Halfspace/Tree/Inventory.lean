module

public import KVReads.Halfspace.Tree.ForestCost

/-!
# Traversal counters fit the stored inventory

The reader visits each page at most once per range call and inspects
each child record at most once. These finite bounds justify counter
widths even where the asymptotic visit bound is much larger.
-/

@[expose] public section

namespace KVReads.Halfspace

variable {n d m e : ℕ} {H L : Type}
  {K V : Fin n → Fin d → ℤ} {rows : Finset (Fin n)}

theorem Plan.Checked.read_inventory {choose : Choose d H L} {p : Plan n H L}
    (checked : p.Checked K (routingCheck K choose) rows)
    (V : Fin n → Fin d → ℤ) (Q : Fin d → ℤ) (T : ℤ) :
    let written := p.write K V rows
    let reply := written.root.read choose Q T
    reply.visits ≤ written.pages ∧ reply.inspections ≤ written.entries := by
  induction checked with
  | leaf =>
    simp only [Plan.write, Tree.read, Tree.readLeaf]
    split <;> exact ⟨le_rfl, le_rfl⟩
  | branch _ _ _ ih =>
    simp only [Plan.write, Tree.read, Reply.collect, lookup_ofFn_eq,
      Tree.inspect_visits, Tree.inspect_inspections]
    constructor
    · refine Nat.add_le_add le_rfl (Finset.sum_le_sum fun c _ => ?_)
      split
      · exact (ih c).1
      · exact Nat.zero_le _
    · refine Nat.add_le_add le_rfl (Finset.sum_le_sum fun c _ => ?_)
      split
      · exact (ih c).2
      · exact Nat.zero_le _

theorem Block.read_inventory (b : Block K V rows) (Q : Fin d → ℤ) (T : ℤ) :
    (b.run Q T).visits ≤ b.inventory.pages ∧
    (b.run Q T).inspections ≤ b.inventory.entries := by
  obtain ⟨_, checked, written⟩ := b.written
  unfold Block.run
  rw [written]
  exact checked.read_inventory V Q T

namespace Forest

theorem visits_le (f : Forest K V e m) (Q : Fin d → ℤ) (T : ℤ) :
    (f.read Q T).visits ≤ f.pages + f.slots := by
  induction f with
  | empty => exact Nat.zero_le _
  | skip _ _ ih =>
    simp only [read, combine, Reply.empty, pages, slots]
    omega
  | slot _ _ b ih =>
    simp only [read, combine, pages, slots]
    have := (b.read_inventory Q T).1
    omega

theorem inspections_le (f : Forest K V e m) (Q : Fin d → ℤ) (T : ℤ) :
    (f.read Q T).inspections ≤ f.pages := by
  induction f with
  | empty => exact Nat.zero_le _
  | skip _ _ ih =>
    simpa only [read, combine, Reply.empty, pages, Nat.zero_add] using ih
  | slot _ _ b ih =>
    simp only [read, combine, pages]
    exact Nat.add_le_add ((b.read_inventory Q T).2.trans
      ((Nat.le_succ _).trans b.construction.1.le)) ih

end Forest

end KVReads.Halfspace
