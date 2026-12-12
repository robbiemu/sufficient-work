module

public import KVReads.Halfspace.Tree.Append
public import KVReads.Halfspace.Tree.Construction

/-!
# Amortized construction through a prefix

An occupied slot at level `e` accounts for `e` past merges of each row
in that block. Summed over the live directory, this gives an exact
identity for the total sizes of all static builds. We then charge their
actual page, entry and source-read counters. The argument places no
worst-case polylogarithmic restriction on a single append.
-/

@[expose] public section

namespace KVReads.Halfspace.Forest

variable {n d m e : ℕ} {K V : Fin n → Fin d → ℤ}

/-- Past merges charged to the current rows. -/
def merges : {e m : ℕ} → Forest K V e m → ℕ
  | _, _, .empty => 0
  | _, _, .skip _ older => older.merges
  | e, _, .slot _ older _ => e * 2 ^ e + older.merges

theorem merges_reindex {a b : ℕ} (h : a = b) (f : Forest K V e a) :
    (reindex h f).merges = f.merges := by subst b; rfl

theorem merges_le (f : Forest K V e m) (l : ℕ) (top : m ≤ 2 ^ l) :
    f.merges ≤ l * m := by
  induction f with
  | empty => exact Nat.zero_le _
  | skip _ _ ih => exact ih top
  | @slot e a _ older _ ih =>
    have level : e ≤ l := (Nat.pow_le_pow_iff_right (by decide : 1 < 2)).mp
      ((Nat.le_add_left ..).trans top)
    rw [merges, Nat.mul_add, Nat.add_comm (l * a)]
    exact Nat.add_le_add (Nat.mul_le_mul_right _ level)
      (ih ((Nat.le_add_right ..).trans top))

private theorem merge_step {c before after : ℕ}
    (high : c + before + (e + 1) * 2 ^ (e + 1) = 2 ^ (e + 1) + after) :
    (2 ^ e + c) + (e * 2 ^ e + before) + e * 2 ^ e = 2 ^ e + after := by
  rw [pow_succ, Nat.add_mul, Nat.one_mul, ← Nat.mul_assoc] at high
  omega

/-- A carry pays for the incoming block and for exactly the newly
completed merges. -/
theorem carry_rows (build : Builder K V) (f : Forest K V e m) (room : m + 2 ^ e ≤ n) :
    (carry build f room).paid.rows + f.merges + e * 2 ^ e =
      2 ^ e + (carry build f room).state.merges := by
  induction f with
  | empty => simp [carry, Charges.one, merges]
  | skip => simp only [carry, Charges.one, merges]; omega
  | slot _ _ _ ih =>
    simp only [carry, Charges.one, Charges.plus, merges, merges_reindex]
    exact merge_step (ih (by rw [double]; exact room))

theorem grow_rows (build : Builder K V) (m : ℕ) (room : m ≤ n) :
    (grow build m room).paid.rows = m + (grow build m room).state.merges := by
  induction m with
  | zero => rfl
  | succ m ih =>
    have h : m ≤ n := by omega
    have next := carry_rows build (grow build m h).state room
    simp only [pow_zero, Nat.zero_mul] at next
    simp only [grow, append, Charges.plus]
    have := ih h
    omega

/-- The individual bills grow at most linearly in the rebuilt rows, up to
the logarithmic factor for source rereads at different levels. -/
structure Charges.Within (limit : ℕ) (paid : Charges) : Prop where
  directory : paid.builds ≤ paid.rows
  pages : paid.pages ≤ 2 * paid.rows
  entries : paid.entries ≤ paid.pages
  reads : paid.sourceReads ≤ (Nat.clog 2 limit + 2) * paid.rows

namespace Charges.Within

variable {limit : ℕ}

theorem zero : Charges.zero.Within limit := by
  constructor <;> simp [Charges.zero]

theorem plus {a b : Charges} (ha : a.Within limit) (hb : b.Within limit) :
    (a.plus b).Within limit := by
  constructor
  · exact Nat.add_le_add ha.directory hb.directory
  · simp only [Charges.plus, Nat.mul_add]
    exact Nat.add_le_add ha.pages hb.pages
  · exact Nat.add_le_add ha.entries hb.entries
  · simp only [Charges.plus, Nat.mul_add]
    exact Nat.add_le_add ha.reads hb.reads

theorem one {a p : ℕ} (b : Installation K V (intervalRows n a p)) (room : a + p ≤ n)
    (positive : 0 < p) (small : p ≤ limit) :
    (Charges.one b).Within limit := by
  obtain ⟨entry, storage, cost⟩ := b.block.construction
  rw [card_intervalRows room] at storage cost
  constructor
  · exact positive
  · exact le_trans (Nat.le_succ _) storage
  · exact le_trans (Nat.le_succ _) entry.le
  · exact cost.trans (Nat.mul_le_mul_right _ (Nat.add_le_add_right
      (Nat.clog_mono_right _ small) _))

end Charges.Within

theorem carry_within (build : Builder K V) (f : Forest K V e m)
    (room : m + 2 ^ e ≤ n) {limit : ℕ} (bounds : m + 2 ^ e ≤ limit) :
    (carry build f room).paid.Within limit := by
  induction f with
  | empty =>
    simp only [carry]
    exact Charges.Within.one _ room (Nat.pow_pos (by decide)) ((Nat.le_add_left ..).trans bounds)
  | skip =>
    simp only [carry]
    exact Charges.Within.one _ room (Nat.pow_pos (by decide)) ((Nat.le_add_left ..).trans bounds)
  | slot _ _ _ ih =>
    simp only [carry]
    exact (Charges.Within.one _ room (Nat.pow_pos (by decide))
      ((Nat.le_add_left ..).trans bounds)).plus
      (ih (by rw [double]; exact room) (by rw [double]; exact bounds))

theorem grow_within (build : Builder K V) (m : ℕ) (room : m ≤ n)
    {limit : ℕ} (bounds : m ≤ limit) : (grow build m room).paid.Within limit := by
  induction m with
  | zero => exact Charges.Within.zero
  | succ m ih =>
    simp only [grow, append]
    exact (ih (by omega) (by omega)).plus (carry_within build _ room bounds)

/-- Combined bound for every append and carry through the specified
prefix. The source is charged again on every rebuild. -/
theorem construction (build : Builder K V) (m : ℕ) (room : m ≤ n) :
    let bill := (grow build m room).paid
    bill.rows ≤ (Nat.clog 2 m + 1) * m ∧ bill.Within m := by
  refine ⟨?_, grow_within build m room le_rfl⟩
  rw [grow_rows, Nat.add_mul, Nat.one_mul, Nat.add_comm]
  exact Nat.add_le_add_right ((grow build m room).state.merges_le _
    (Nat.le_pow_clog (by decide) _)) _

end KVReads.Halfspace.Forest
