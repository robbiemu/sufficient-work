module

public import KVReads.Halfspace.Tree.Construction
public import KVReads.Halfspace.Tree.Contraction

/-!
# The bound on actual traversals

Unfolding the executable reader yields one visit at this node plus the
visits on exactly the recursively selected children. The separate child
counter also charges the decisions for all pure children.
-/

@[expose] public section

namespace KVReads.Halfspace

variable {n d : ℕ} {H L : Type}
  {K V : Fin n → Fin d → ℤ} {rows : Finset (Fin n)}

namespace Tree

theorem inspect_visits (decision : Decision) (a : Aggregate d) (descend : Unit → Reply d) :
    (inspect decision a descend).visits =
      if decision = .recurse then (descend ()).visits else 0 := by
  cases decision <;> rfl

theorem inspect_inspections (decision : Decision) (a : Aggregate d)
    (descend : Unit → Reply d) :
    (inspect decision a descend).inspections =
      if decision = .recurse then (descend ()).inspections else 0 := by
  cases decision <;> rfl

end Tree

namespace Plan.Checked

variable {choose : Choose d H L} {p : Plan n H L}

theorem read_visits (checked : p.Checked K (routingCheck K choose) rows)
    (V : Fin n → Fin d → ℤ) (Q : Fin d → ℤ) (T : ℤ) :
    (((p.write K V rows).root.read choose Q T).visits : ℝ) ≤
      treeConstant * (rows.card : ℝ) ^ alpha := by
  induction checked with
  | leaf mem _ =>
    simp only [Plan.write, Tree.read, Tree.readLeaf, Nat.cast_one]
    exact one_le_mul_of_one_le_of_one_le one_le_treeConstant
      (one_le_potential (Finset.card_pos.mpr ⟨_, mem⟩))
  | @branch rows h k tags groups child split ok _ ih =>
    have routed : Routing K rows groups (fun Q T c => (choose h Q T).act (tags c)) := ok
    simp only [Plan.write, Tree.read, Reply.collect, lookup_ofFn_eq, Tree.inspect_visits]
    rw [← Finset.sum_filter]
    refine Tree.pay_children (lt_of_lt_of_le (by decide) split.size)
      _ (fun c => (groups c).card) _ (routed.mixed Q T) ?_ ih
    exact (Finset.card_filter_le ..).trans ((Finset.card_fin k).le.trans split.bounded)

theorem read_inspections (checked : p.Checked K (routingCheck K choose) rows)
    (V : Fin n → Fin d → ℤ) (Q : Fin d → ℤ) (T : ℤ) :
    ((p.write K V rows).root.read choose Q T).inspections ≤
      fanout * ((p.write K V rows).root.read choose Q T).visits := by
  induction checked with
  | leaf =>
    simp only [Plan.write, Tree.read, Tree.readLeaf]
    split <;> exact Nat.zero_le _
  | branch split _ _ ih =>
    simp only [Plan.write, Tree.read, Reply.collect, lookup_ofFn_eq, Tree.inspect_inspections,
      Tree.inspect_visits]
    rw [Nat.mul_add, Nat.mul_one, Finset.mul_sum]
    refine Nat.add_le_add split.bounded (Finset.sum_le_sum fun c _ => ?_)
    split
    · exact ih c
    · exact Nat.zero_le _

end Plan.Checked

theorem Block.visits (b : Block K V rows) (Q : Fin d → ℤ) (T : ℤ) :
    ((b.run Q T).visits : ℝ) ≤ treeConstant * (rows.card : ℝ) ^ alpha := by
  obtain ⟨_, checked, written⟩ := b.written
  unfold Block.run
  rw [written]
  exact checked.read_visits V Q T

theorem Block.inspections (b : Block K V rows) (Q : Fin d → ℤ) (T : ℤ) :
    (b.run Q T).inspections ≤ fanout * (b.run Q T).visits := by
  obtain ⟨_, checked, written⟩ := b.written
  unfold Block.run
  rw [written]
  exact checked.read_inspections V Q T

theorem run_visits (idx : Index K V) (Q : Fin d → ℤ) (T : ℤ) :
    ((run idx Q T).visits : ℝ) ≤ treeConstant * (n : ℝ) ^ alpha := by
  simpa only [run, Finset.card_fin] using idx.visits Q T

theorem run_inspections (idx : Index K V) (Q : Fin d → ℤ) (T : ℤ) :
    (run idx Q T).inspections ≤ fanout * (run idx Q T).visits :=
  idx.inspections Q T

end KVReads.Halfspace
