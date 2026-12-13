module

public import KVReads.Halfspace.Call
public import KVReads.Halfspace.Layout

/-!
# Aligned backing lines on the issued call

Project out only the stored packets visited by a traversal. Charge the
width header per head, every slot per cutoff and every inspected child
entry, before any in-call staging. Repeated visits count again. The
arithmetic allowance may grow with the query even when stored pages do
not. The final theorem compares both charges on the same receipts.
-/

@[expose] public section

namespace KVReads.Halfspace

variable {d n w q e m : ℕ} {K V : Fin n → Fin d → ℤ}

namespace Transfer

variable {H L : Type}

private theorem fixed (w : ℕ) : 1024 ∣ Wire.fixedBits w := dvd_mul_right ..

private theorem pad (bits : ℕ) : 1024 ∣ Wire.aligned bits := (Wire.aligned_spec _).2.2

private theorem move (h : w ≤ q) : Wire.fixedBits w ≤ Wire.fixedCost q := by
  unfold Wire.fixedCost Wire.fixedBits
  exact (Nat.mul_le_mul_left _ (Nat.add_le_add_right h Wire.margin)).trans (Nat.le_add_right ..)

/-- Fixed page, optional geometry data and the entries inspected by this query. -/
def sent (choose : Choose d H L) (fees : Fees d H L)
    (w : ℕ) (Q : Fin d → ℤ) (T : ℤ) : Tree d H L → ℕ
  | .leaf _ _ => Wire.fixedBits w
  | .branch h tags _ child =>
    let route := choose h Q T
    Wire.fixedBits w + Wire.aligned (fees.headerBits h) +
      ∑ c, (Wire.fixedBits w + Wire.aligned (fees.labelBits (lookup tags c)) +
        if route.act (lookup tags c) = .recurse then sent choose fees w Q T (child c) else 0)

theorem tree (choose : Choose d H L) (fees : Fees d H L)
    (hw : w ≤ q) (Q : Fin d → ℤ) (T : ℤ) (t : Tree d H L) :
    1024 ∣ t.stored fees w ∧
    1024 ∣ sent choose fees w Q T t ∧
    sent choose fees w Q T t ≤ t.charge choose fees q Q T := by
  induction t with
  | leaf => exact ⟨fixed _, fixed _, move hw⟩
  | branch h tags a child ih =>
    simp only [Tree.stored, Tree.charge, sent]
    refine ⟨Nat.dvd_add (Nat.dvd_add (fixed _) (pad _)) (Finset.dvd_sum fun c _ => ?_),
      Nat.dvd_add (Nat.dvd_add (fixed _) (pad _)) (Finset.dvd_sum fun c _ => ?_),
      Nat.add_le_add ((Nat.add_le_add (move hw) le_rfl).trans (Nat.le_add_right ..))
        (Finset.sum_le_sum fun c _ => ?_)⟩
    · exact Nat.dvd_add (Nat.dvd_add (fixed _) (pad _)) (ih c).1
    · apply Nat.dvd_add (Nat.dvd_add (fixed _) (pad _))
      split
      · exact (ih c).2.1
      · exact dvd_zero _
    · apply Nat.add_le_add ((Nat.add_le_add (move hw) le_rfl).trans (Nat.le_add_right ..))
      split
      · exact (ih c).2.2
      · exact le_rfl

/-- Include vacant slots, then apply the same child decisions as `Forest.read`. -/
def traversed (w : ℕ) (Q : Fin d → ℤ) (T : ℤ) :
    {e m : ℕ} → Forest K V e m → ℕ
  | _, _, .empty => 0
  | _, _, .skip _ older => Wire.fixedBits w + traversed w Q T older
  | _, _, .slot _ older b =>
    Wire.fixedBits w + sent b.choose b.fees (max w b.inventory.keyBits) Q T b.inventory.root +
    traversed w Q T older

theorem forest (hw : w ≤ q) (Q : Fin d → ℤ) (T : ℤ) (f : Forest K V e m) :
    1024 ∣ f.storedAt w ∧
    1024 ∣ traversed w Q T f ∧
    traversed w Q T f ≤ f.chargeAt q Q T := by
  induction f with
  | empty => simp only [Forest.storedAt, traversed, Forest.chargeAt, dvd_zero, le_refl, and_self]
  | skip _ _ ih =>
    simp only [Forest.storedAt, traversed, Forest.chargeAt]
    exact ⟨Nat.dvd_add (fixed _) ih.1, Nat.dvd_add (fixed _) ih.2.1,
      Nat.add_le_add (move hw) ih.2.2⟩
  | slot _ _ b ih =>
    simp only [Forest.storedAt, traversed, Forest.chargeAt, Block.storedAt, Block.chargeAt]
    have hb := tree b.choose b.fees (max_le_max hw (le_refl b.inventory.keyBits))
      Q T b.inventory.root
    exact ⟨Nat.dvd_add (Nat.dvd_add (fixed _) hb.1) ih.1,
      Nat.dvd_add (Nat.dvd_add (fixed _) hb.2.1) ih.2.1,
      Nat.add_le_add (Nat.add_le_add (move hw) hb.2.2) ih.2.2⟩

theorem directory (db : Directory K V) (Q : Fin d → ℤ) (T : ℤ) :
    1024 ∣ db.storage ∧
    1024 ∣ traversed db.forest.backingWidth Q T db.forest ∧
    traversed db.forest.backingWidth Q T db.forest ≤ db.forest.charge Q T := by
  have h := forest (le_max_left db.forest.backingWidth (Wire.queryWidth n Q T)) Q T db.forest
  simp only [Directory.storage, Forest.space, Forest.charge]
  exact ⟨Nat.dvd_add h.1 (fixed (max n.size db.bits)), h.2⟩

theorem all_cuts (db : Directory K V) (Q : Fin d → ℤ) (x : Tally) :
    1024 ∣ x.cost (fun t => traversed db.forest.backingWidth Q t db.forest) ∧
    x.cost (fun t => traversed db.forest.backingWidth Q t db.forest) ≤
      x.cost (db.forest.charge Q) := by
  unfold Tally.cost
  induction x.cuts with
  | nil => simp
  | cons t ts ih =>
    simp only [List.map_cons, List.sum_cons]
    exact ⟨Nat.dvd_add (directory db Q t).2.1 ih.1,
      Nat.add_le_add (directory db Q t).2.2 ih.2⟩

theorem header (db : Directory K V) {b : ℕ} (hb : db.bits ≤ b) :
    Wire.fixedBits (max n.size db.bits) ≤ control n b := by
  have hw : max n.size db.bits ≤ 4 * queryBits n b := by
    unfold queryBits
    omega
  unfold control
  exact (move hw).trans (Nat.le_mul_of_pos_left _ (by positivity))

variable {k : ℕ}

/-- One stored directory header and the trace of reached cutoffs. -/
def headBits (db : Directory K V) (Q : Fin d → ℤ) (r : Receipt d) : ℕ :=
  r.tally.cost (fun t => traversed db.forest.backingWidth Q t db.forest) +
    Wire.fixedBits (max n.size db.bits)

theorem head_le {db : Directory K V} {Q : Fin d → ℤ} {b : ℕ} {r : Receipt d}
    (paid : Billed db.forest Q b r) :
    1024 ∣ headBits db Q r ∧ headBits db Q r ≤ r.work n b (db.forest.charge Q) := by
  obtain ⟨aligned, le⟩ := all_cuts db Q r.tally
  have hb := header db (db.published.trans_le paid.keyBits)
  exact ⟨Nat.dvd_add aligned (fixed _), Nat.add_le_add le (hb.trans (Nat.le_add_right ..))⟩

def bits (db : Directory K V) (Q : Fin k → Fin d → ℤ) (r : Vector (Receipt d) k) : ℕ :=
  ∑ h, headBits db (Q h) (lookup r h)

def lines (db : Directory K V) (Q : Fin k → Fin d → ℤ) (r : Vector (Receipt d) k) : ℕ :=
  bits db Q r / 1024

end Transfer

/-- Each certified batch pays for entire 128-byte backing lines. Division
by 1024 loses no partial line. The paid access count is an upper bound
even if the implementation stages every duplicate line within the call. -/
theorem Certified.transfers {k B : ℕ} {db : Directory K V} {Q : Fin k → Fin d → ℤ}
    {b : Fin k → ℕ} {weights : Fin k → Fin n → ℝ} {v : Fin n → EuclideanSpace ℝ (Fin d)}
    {r : Vector (Receipt d) k} (c : Certified db.forest Q b weights v B r) :
    1024 ∣ db.storage ∧
    1024 * Transfer.lines db Q r = Transfer.bits db Q r ∧
    Transfer.bits db Q r ≤ callWork db.forest Q b r ∧
    1024 * (Transfer.lines db Q r : ℝ) ≤ callLimit k n B := by
  have head (h : Fin k) := Transfer.head_le (db := db) (c.head h).billed
  have aligned : 1024 ∣ Transfer.bits db Q r := Finset.dvd_sum fun h _ => (head h).1
  have exactLines : 1024 * Transfer.lines db Q r = Transfer.bits db Q r :=
    Nat.mul_div_cancel' aligned
  have paid : Transfer.bits db Q r ≤ callWork db.forest Q b r :=
    Finset.sum_le_sum fun h _ => (head h).2
  refine ⟨(Transfer.directory db (fun _ => 0) 0).1, exactLines, paid, le_trans ?_ c.bill⟩
  exact_mod_cast exactLines.trans_le paid

end KVReads.Halfspace
