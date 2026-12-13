module

public import KVReads.Halfspace.Tree.StructuralWork

/-!
# Instrumentation preserves the chronological writer's output

A more detailed meter for static plans changes just the preparation
counter. This property is stable under the actual carry and append
operations. In particular the whole chronological state, the structural
counters and their bit bill are unchanged.
-/

@[expose] public section

namespace KVReads.Halfspace.Forest

variable {n d e m a p : ℕ} {K V : Fin n → Fin d → ℤ}

namespace Charges

structure Covered (actual bill : Charges) : Prop where
  builds : actual.builds = bill.builds
  rows : actual.rows = bill.rows
  pages : actual.pages = bill.pages
  entries : actual.entries = bill.entries
  reads : actual.sourceReads = bill.sourceReads
  price : actual.preparation ≤ bill.preparation

namespace Covered

theorem zero : Covered Charges.zero Charges.zero :=
  ⟨rfl, rfl, rfl, rfl, rfl, le_rfl⟩

theorem one {x y : Installation K V (intervalRows n a p)}
    (same : x.block = y.block) (price : x.preparation ≤ y.preparation) :
    Covered (Charges.one x) (Charges.one y) :=
  ⟨rfl, rfl, congrArg (fun b => b.inventory.pages) same,
    congrArg (fun b => b.inventory.entries) same,
    congrArg (fun b => b.inventory.sourceReads) same, price⟩

theorem plus {a b x y : Charges} (ha : Covered a x) (hb : Covered b y) :
    Covered (a.plus b) (x.plus y) :=
  ⟨congrArg₂ (· + ·) ha.builds hb.builds, congrArg₂ (· + ·) ha.rows hb.rows,
    congrArg₂ (· + ·) ha.pages hb.pages, congrArg₂ (· + ·) ha.entries hb.entries,
    congrArg₂ (· + ·) ha.reads hb.reads, Nat.add_le_add ha.price hb.price⟩

theorem units {x y : Charges} (h : Covered x y) (m : ℕ) :
    x.units m = y.units m := by
  rw [Charges.units, h.reads, h.pages, h.entries, h.builds]
  rfl

end Covered

end Charges

def Built.Covered (actual bill : Built K V e m) : Prop :=
  actual.state = bill.state ∧ actual.paid.Covered bill.paid

theorem Built.Covered.writerWork {x y : Built K V e m} (h : x.Covered y) :
    x.writerWork ≤ y.writerWork := by
  have same : x.structural = y.structural := by
    simp only [structural, width, h.1, h.2.units]
  rw [Built.writerWork, Built.writerWork, same]
  exact Nat.add_le_add h.2.price le_rfl

/-- A different meter on the same packed static installation. -/
def Covers (bill actual : Builder K V) : Prop :=
  ∀ a p hp room, (actual a p hp room).block = (bill a p hp room).block ∧
    (actual a p hp room).preparation ≤ (bill a p hp room).preparation

namespace Covers

variable {bill actual : Builder K V}

theorem step (h : Covers bill actual) (hp : 0 < p) (room : a+p ≤ n) :
    Charges.Covered (Charges.one (actual a p hp room)) (Charges.one (bill a p hp room)) :=
  .one (h a p hp room).1 (h a p hp room).2

theorem after_carry (h : Covers bill actual) (f : Forest K V e m) (room : m + 2^e ≤ n) :
    (carry actual f room).Covered (carry bill f room) := by
  induction f with
  | empty =>
    simp only [Built.Covered, carry]
    exact ⟨by rw [(h _ _ _ room).1], h.step _ room⟩
  | skip =>
    simp only [Built.Covered, carry]
    exact ⟨by rw [(h _ _ _ room).1], h.step _ room⟩
  | @slot e a _ older b ih =>
    have high := ih (by rw [double]; exact room)
    simp only [Built.Covered, carry]
    exact ⟨by rw [high.1], (h.step _ room).plus high.2⟩

theorem after_appends (h : Covers bill actual) (m : ℕ) (room : m ≤ n) :
    (grow actual m room).Covered (grow bill m room) := by
  induction m with
  | zero => exact ⟨rfl, .zero⟩
  | succ m ih =>
    have prev := ih (by omega)
    have next := h.after_carry (grow bill m (by omega)).state room
    simp only [grow, append, Built.Covered, prev.1]
    exact ⟨next.1, prev.2.plus next.2⟩

end Covers

end KVReads.Halfspace.Forest
