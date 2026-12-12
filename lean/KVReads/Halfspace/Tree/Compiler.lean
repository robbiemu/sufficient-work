module

public import KVReads.Halfspace.Tree.Install
public import KVReads.Halfspace.Tree.Wire
public import KVReads.Halfspace.Geometry.Cost

/-!
# The executable index

At every nonconstant node, remove the common coordinates, certify a
sample, partition by its actual signs, split large classes and build all
child pages. The chronological entry point applies this static compiler
on every binary carry. The resulting query object contains exactly the
directory, the packed trees, their counters and fixed routing and tariff
functions. Original source arrays and construction plans are absent from
the reader representation.
-/

@[expose] public section

namespace KVReads.Halfspace

variable {n d e m : ℕ} {K V : Fin n → Fin d → ℤ} {rows : Finset (Fin n)}

/-- Bit work of the geometric operations and sizes of their packets.
The accounting functions never enter a range decision. -/
def geometryFees (d : ℕ) : Fees d (Page d) Tag where
  header h Q T := Geometry.nodePrice h.data (h.mask.project Q) (h.mask.adjust Q T)
  label h := withTag 0 (Geometry.labelPrice h.data)
  headerBits h := Geometry.headerBits h.data
  labelBits l := Geometry.labelBits l.2

namespace Tree

/-- Per-row allowance for source setup, short probes, partitioning
and the final materialization. The extra width factor allows a full
merge sort of original row IDs. -/
def baseConstant : ℕ :=
  64 * (fanout + 1) * (Wire.fixedConstant + Geometry.costConstant + 1)

def rates : Rates where
  base b := baseConstant * (b+1)^4
  geometric b := Geometry.costConstant * (b+1)^Geometry.costExponent

/-- All appends, their source reads, their geometric preparation cost,
and the exact directory on which subsequent queries will run. -/
def build (K V : Fin n → Fin d → ℤ) (hd : d ≤ 128) (s : Tapes n) :
    Forest.Built K V 0 n :=
  Forest.grow (builder K V hd rates (geometryFees d) s) n le_rfl

/-- A single static index, useful for independent range and geometry tests. -/
def index (K V : Fin n → Fin d → ℤ) (hn : 0 < n) (hd : d ≤ 128) : Index K V :=
  (staticPlan K hn hd rates (zeroTapes n)).commit V (geometryFees d)

end Tree

/-- The actual masked geometric writer produced this block. -/
def Block.Published (b : Block K V rows) : Prop :=
  ∃ p : Tree.Prepared K rows, b = p.commit V (geometryFees d)

namespace Forest

/-- All occupied slots passed through the masked geometric writer. -/
inductive Published : {e m : ℕ} → Forest K V e m → Prop where
  | empty {e : ℕ} : Published (empty (e := e))
  | skip {e m : ℕ} {used : 0 < m} {older : Forest K V (e + 1) m}
      (ok : Published older) : Published (.skip used older)
  | slot {e m : ℕ} {room : m + 2 ^ e ≤ n} {older : Forest K V (e + 1) m}
      {b : Block K V (intervalRows n m (2 ^ e))}
      (ok : Published older) (source : b.Published) : Published (.slot room older b)

namespace Published

theorem change_length {a b : ℕ} {f : Forest K V e a} (ok : Published f) (h : a = b) :
    Published (reindex h f) := by subst b; exact ok

theorem after_carry {f : Forest K V e m} (ok : f.Published)
    (hd : d ≤ 128) (s : Tree.Tapes n) (room : m + 2 ^ e ≤ n) :
    (carry (Tree.builder K V hd Tree.rates (geometryFees d) s) f room).state.Published := by
  induction ok with
  | empty =>
    simp only [carry, Tree.builder_eq]
    exact .slot .empty ⟨_, rfl⟩
  | skip old =>
    simp only [carry, Tree.builder_eq]
    exact .slot old ⟨_, rfl⟩
  | @slot e a _ _ _ _ _ ih =>
    simp only [carry]
    exact .skip ((ih (by rw [double]; exact room)).change_length (double a e))

theorem after_appends (K V : Fin n → Fin d → ℤ) (hd : d ≤ 128)
    (s : Tree.Tapes n) (m : ℕ) (room : m ≤ n) :
    (grow (Tree.builder K V hd Tree.rates (geometryFees d) s) m room).state.Published := by
  induction m with
  | zero => exact .empty
  | succ m ih => exact (ih (by omega)).after_carry hd s room

end Published

end Forest

theorem Tree.build_published (K V : Fin n → Fin d → ℤ) (hd : d ≤ 128) (s : Tree.Tapes n) :
    (Tree.build K V hd s).state.Published :=
  Forest.Published.after_appends K V hd s n le_rfl

theorem Tree.index_published (K V : Fin n → Fin d → ℤ) (hn : 0 < n) (hd : d ≤ 128) :
    (Tree.index K V hn hd).Published :=
  ⟨_, rfl⟩

end KVReads.Halfspace
