module

public import KVReads.Halfspace.Transfers

/-!
# Cross-checking transfers against visits and storage

The lower bound follows the reader's counters, independently of the
work allowance. The upper bound follows the published layout for one
cutoff. Applying it to a whole trace would ignore repeated purchases.
-/

@[expose] public section

namespace KVReads.Halfspace

variable {n d e m : ℕ} {K V : Fin n → Fin d → ℤ}

namespace Transfer

variable {H L : Type}

-- One parent visit and one inspection per child, including pure children.
private theorem records_le_sum {k : ℕ} (rate parent : ℕ) (cost visits checks : Fin k → ℕ)
    (root : rate ≤ parent) (step : ∀ c, rate + (visits c + checks c) * rate ≤ cost c) :
    (1 + ∑ c, visits c + (k + ∑ c, checks c)) * rate ≤ parent + ∑ c, cost c := by
  have count : 1 + ∑ c, visits c + (k + ∑ c, checks c) =
      1 + ∑ c, (1 + (visits c + checks c)) := by
    simp only [Finset.sum_add_distrib, Finset.sum_const, Finset.card_fin,
      smul_eq_mul, Nat.mul_one]
    omega
  rw [count, Nat.add_mul, Nat.one_mul, Finset.sum_mul]
  refine Nat.add_le_add root (Finset.sum_le_sum fun c _ => ?_)
  rw [Nat.add_mul, Nat.one_mul]
  exact step c

private theorem tree_floor (choose : Choose d H L) (fees : Fees d H L)
    (w : ℕ) (Q : Fin d → ℤ) (T : ℤ) (t : Tree d H L) :
    let a := t.read choose Q T
    (a.visits + a.inspections) * Wire.fixedBits w ≤ sent choose fees w Q T t := by
  induction t with
  | leaf =>
    simp only [Tree.read, Tree.readLeaf, sent]
    split <;> simp [Aggregate.take, Reply.empty]
  | branch _ _ _ _ ih =>
    simp only [Tree.read, Reply.collect, lookup_ofFn_eq, Tree.inspect_visits,
      Tree.inspect_inspections, sent]
    refine records_le_sum _ _ _ _ _ (Nat.le_add_right ..) fun c => ?_
    refine Nat.add_le_add (Nat.le_add_right ..) ?_
    split
    · exact ih c
    · simp

-- The common width is a lower bound on every block's stored record width.
private theorem forest_floor (w : ℕ) (Q : Fin d → ℤ) (T : ℤ) (f : Forest K V e m) :
    let a := f.read Q T
    (a.visits + a.inspections) * Wire.fixedBits w ≤ traversed w Q T f := by
  induction f with
  | empty => simp [Forest.read, traversed, Reply.empty]
  | skip _ _ ih =>
    simp only [Forest.read, Forest.combine, Reply.empty, traversed, Nat.add_mul,
      Nat.one_mul, Nat.zero_mul] at ih ⊢
    omega
  | slot _ _ b ih =>
    have width : Wire.fixedBits w ≤ Wire.fixedBits (max w b.inventory.keyBits) :=
      Nat.mul_le_mul_left _ (Nat.add_le_add_right (le_max_left ..) _)
    have block := (Nat.mul_le_mul_left _ width).trans
      (tree_floor b.choose b.fees (max w b.inventory.keyBits) Q T b.inventory.root)
    simp only [Forest.read, Forest.combine, Block.run, traversed, Nat.add_mul, Nat.one_mul] at block ih ⊢
    omega

/-- Each recorded visit or inspection pays for at least one fixed record.
The header is charged once per head. Geometry packets can add more. -/
theorem head_ge {db : Directory K V} {Q : Fin d → ℤ} {b : ℕ} {r : Receipt d}
    (paid : Billed db.forest Q b r) :
    r.tally.units * Wire.fixedBits db.forest.backingWidth + Wire.fixedBits (max n.size db.bits)
      ≤ headBits db Q r := by
  unfold headBits
  refine Nat.add_le_add ?_ le_rfl
  rw [← paid.trace.accounted]
  unfold Tally.cost
  induction r.tally.cuts with
  | nil => simp
  | cons t ts ih =>
    simp only [List.map_cons, List.sum_cons]
    rw [Nat.add_mul]
    exact Nat.add_le_add (forest_floor db.forest.backingWidth Q t db.forest) ih

private theorem sent_le_stored (choose : Choose d H L) (fees : Fees d H L)
    (w : ℕ) (Q : Fin d → ℤ) (T : ℤ) (t : Tree d H L) :
    sent choose fees w Q T t ≤ t.stored fees w := by
  induction t with
  | leaf => exact le_rfl
  | branch _ _ _ _ ih =>
    simp only [sent, Tree.stored]
    refine Nat.add_le_add le_rfl (Finset.sum_le_sum fun c _ => Nat.add_le_add le_rfl ?_)
    split
    · exact ih c
    · exact Nat.zero_le _

private theorem traversed_le_stored (w : ℕ) (Q : Fin d → ℤ) (T : ℤ) (f : Forest K V e m) :
    traversed w Q T f ≤ f.storedAt w := by
  induction f with
  | empty => exact le_rfl
  | skip _ _ ih => exact Nat.add_le_add le_rfl ih
  | slot _ _ b ih =>
    exact Nat.add_le_add (Nat.add_le_add le_rfl (sent_le_stored b.choose b.fees
      (max w b.inventory.keyBits) Q T b.inventory.root)) ih

/-- One traversal plus its width header fits in the published directory.
Only mixed children incur a recursive transfer, while storage includes them all. -/
theorem single_cut_le_storage (db : Directory K V) (Q : Fin d → ℤ) (T : ℤ) :
    traversed db.forest.backingWidth Q T db.forest +
      Wire.fixedBits (max n.size db.bits) ≤ db.storage :=
  Nat.add_le_add (traversed_le_stored db.forest.backingWidth Q T db.forest) le_rfl

end Transfer

/-- The unstaged line count covers the reported counters and a header for
every head of the same certified batch, even when cutoffs repeat. -/
theorem Certified.transfer_floor {k B : ℕ} {db : Directory K V} {Q : Fin k → Fin d → ℤ}
    {b : Fin k → ℕ} {weights : Fin k → Fin n → ℝ} {v : Fin n → EuclideanSpace ℝ (Fin d)}
    {r : Vector (Receipt d) k} (c : Certified db.forest Q b weights v B r) :
    (∑ h, ((lookup r h).tally.units * Wire.fixedBits db.forest.backingWidth +
      Wire.fixedBits (max n.size db.bits))) ≤ 1024 * Transfer.lines db Q r := by
  rw [c.transfers.2.1, Transfer.bits]
  exact Finset.sum_le_sum fun h _ => Transfer.head_ge (db := db) (c.head h).billed

end KVReads.Halfspace
