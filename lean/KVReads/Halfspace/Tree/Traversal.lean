module

public import KVReads.Halfspace.Tree.Records

/-!
# Charging the actual branches

At a branch the parent and all child records are paid. The recursive
part of a child fee is selected by the same decision as the child
traversal. Storage instead includes every child subtree. Both inductions
are over the verified plan that generated the packed pages.
-/

@[expose] public section

namespace KVReads.Halfspace

variable {n d B w : ℕ} {K V : Fin n → Fin d → ℤ} {rows : Finset (Fin n)}

namespace Wire

theorem one_more {cost below a b rate : ℕ} (first : cost ≤ rate)
    (next : below ≤ (a + b) * rate) :
    cost + below ≤ (1 + a + b) * rate := by
  rw [Nat.add_assoc, Nat.add_mul, Nat.one_mul]
  exact Nat.add_le_add first next

/-- The parent counts once. Every directory child adds an inspection,
in addition to any recursive charge. -/
theorem sum_records {k : ℕ} (head rate : ℕ) (cost a b : Fin k → ℕ)
    (first : head ≤ rate) (next : ∀ c, cost c ≤ (1 + a c + b c) * rate) :
    head + ∑ c, cost c ≤ (1 + ∑ c, a c + (k + ∑ c, b c)) * rate := by
  calc
    _ ≤ rate + ∑ c, (1 + a c + b c) * rate :=
      Nat.add_le_add first (Finset.sum_le_sum fun c _ => next c)
    _ = (1 + ∑ c, (1 + a c + b c)) * rate := by
      rw [← Finset.sum_mul, Nat.add_mul, Nat.one_mul]
    _ = _ := by
      simp only [Finset.sum_add_distrib, Finset.sum_const, Finset.card_fin,
        smul_eq_mul, Nat.mul_one]
      congr 1
      omega

end Wire

namespace Plan.Checked

variable {p : GeometryPlan n d}

theorem query_charge (ok : p.Checked K (geometryCheck K) rows)
    (V : Fin n → Fin d → ℤ) (Q : Fin d → ℤ) (T : ℤ) (hd : d ≤ 128)
    (hk : ∀ i j, (K i j).natAbs ≤ 2^B)
    (hq : ∀ j, (Q j).natAbs ≤ 2^B) (ht : T.natAbs ≤ 2^B) (hw : w ≤ B) :
    let tree := (p.write K V rows).root
    let reply := tree.read navigate Q T
    tree.charge navigate (geometryFees d) w Q T ≤
      (reply.visits + reply.inspections) * rangeUnit B := by
  induction ok with
  | leaf =>
    simp only [Plan.write, Tree.charge, Tree.read, Tree.readLeaf]
    split <;> simpa only [Nat.add_zero, Nat.one_mul, Aggregate.take, Reply.empty] using
      Wire.fixed_range hw
  | branch split page _ ih =>
    have prices := Wire.records split page Q T hd hk hq ht
    simp only [Plan.write, lookup_ofFn_eq, Tree.charge, Tree.read, Reply.collect,
      Tree.inspect_visits, Tree.inspect_inspections]
    refine Wire.sum_records _ _ _ _ _ (prices.1.range hw) ?_
    intro c
    have paid := (prices.2 c).range hw
    split
    · exact Wire.one_more paid (ih c)
    · simpa only [Nat.add_zero, Nat.one_mul] using paid

theorem storage_charge (ok : p.Checked K (geometryCheck K) rows)
    (V : Fin n → Fin d → ℤ) (hd : d ≤ 128)
    (hk : ∀ i j, (K i j).natAbs ≤ 2^B) (hw : w ≤ B) :
    let inventory := p.write K V rows
    inventory.root.stored (geometryFees d) w ≤
      (inventory.pages + inventory.entries) * spaceUnit B := by
  induction ok with
  | leaf =>
    simp only [Plan.write, Tree.stored, Nat.add_zero, Nat.one_mul]
    exact Wire.fixed_space hw
  | branch split page _ ih =>
    have prices := Wire.records split page (fun _ => 0) 0 hd hk
      (by intro; exact Nat.zero_le _) (Nat.zero_le _)
    simp only [Plan.write, lookup_ofFn_eq, Tree.stored]
    refine Wire.sum_records _ _ _ _ _ (prices.1.space hw) ?_
    exact fun c => Wire.one_more ((prices.2 c).space hw) (ih c)

end Plan.Checked

namespace Block.Published

variable {b : Block K V rows}

theorem chargeAt_le (ok : b.Published) (Q : Fin d → ℤ) (T : ℤ) (hd : d ≤ 128)
    (hk : ∀ i j, (K i j).natAbs ≤ 2^B)
    (hq : ∀ j, (Q j).natAbs ≤ 2^B) (ht : T.natAbs ≤ 2^B) (hw : w ≤ B) :
    b.chargeAt w Q T ≤
      ((b.run Q T).visits + (b.run Q T).inspections) * rangeUnit B := by
  have width := max_le hw (b.key_bits_le hk)
  obtain ⟨p, rfl⟩ := ok
  exact p.checked.query_charge V Q T hd hk hq ht width

theorem storedAt_le (ok : b.Published) (hd : d ≤ 128)
    (hk : ∀ i j, (K i j).natAbs ≤ 2^B) (hw : w ≤ B) :
    b.storedAt w ≤ (b.inventory.pages + b.inventory.entries) * spaceUnit B := by
  have width := max_le hw (b.key_bits_le hk)
  obtain ⟨p, rfl⟩ := ok
  exact p.checked.storage_charge V hd hk width

end Block.Published

end KVReads.Halfspace
