module

public import KVReads.Halfspace.Tree.Forest

/-!
# Executable binary carries

One append first writes a singleton. Every occupied slot then triggers
a fresh static build on the two adjacent intervals, including fresh source
reads. Even an intermediate tree discarded immediately by a carry is
charged. A builder gets the exact interval and no query.
-/

@[expose] public section

namespace KVReads.Halfspace.Forest

variable {n d m e : ℕ} {K V : Fin n → Fin d → ℤ}

/-- The price belongs to the writer receipt, not the live directory. -/
structure Installation (K V : Fin n → Fin d → ℤ) (rows : Finset (Fin n)) where
  block : Block K V rows
  preparation : ℕ

/-- Construct a static tree from the original source on a bounded interval. -/
abbrev Builder (K V : Fin n → Fin d → ℤ) :=
  ∀ a p : ℕ, 0 < p → a + p ≤ n → Installation K V (intervalRows n a p)

/-- A rebuild starts with an interval of `rows` original rows. The three
structural counters are taken from the actual packed writer. The final
field carries the separate geometric plan bill. One directory slot is visited and
written per build. -/
structure Charges where
  builds : ℕ
  rows : ℕ
  pages : ℕ
  entries : ℕ
  sourceReads : ℕ
  preparation : ℕ
  deriving Repr

def Charges.zero : Charges := ⟨0, 0, 0, 0, 0, 0⟩

def Charges.one {a p : ℕ} (b : Installation K V (intervalRows n a p)) : Charges :=
  ⟨1, p, b.block.inventory.pages, b.block.inventory.entries, b.block.inventory.sourceReads, b.preparation⟩

def Charges.plus (a b : Charges) : Charges :=
  ⟨a.builds + b.builds, a.rows + b.rows, a.pages + b.pages, a.entries + b.entries,
    a.sourceReads + b.sourceReads, a.preparation + b.preparation⟩

structure Built (K V : Fin n → Fin d → ℤ) (e m : ℕ) where
  state : Forest K V e m
  paid : Charges

theorem double (m e : ℕ) : m + 2 ^ (e + 1) = m + 2 ^ e + 2 ^ e := by
  rw [pow_succ, Nat.mul_two, Nat.add_assoc]

def reindex {a b : ℕ} (h : a = b) (f : Forest K V e a) : Forest K V e b := h ▸ f

/-- Rebuild and carry, stopping at the first vacant level. -/
def carry (build : Builder K V) :
    {e m : ℕ} → Forest K V e m → m + 2 ^ e ≤ n → Built K V e (m + 2 ^ e)
  | e, _, .empty, room =>
    let b := build 0 (2 ^ e) (Nat.pow_pos (by decide)) room
    ⟨.slot room .empty b.block, .one b⟩
  | e, m, .skip _ older, room =>
    let b := build m (2 ^ e) (Nat.pow_pos (by decide)) room
    ⟨.slot room older b.block, .one b⟩
  | e, _, .slot (m := a) _ older _, room =>
    let b := build (a + 2 ^ e) (2 ^ e) (Nat.pow_pos (by decide)) room
    let high := carry build older (by rw [double]; exact room)
    ⟨.skip (by have : 0 < 2 ^ e := Nat.pow_pos (by decide); omega) (reindex (double a e) high.state),
      (Charges.one b).plus high.paid⟩

/-- Extend an existing published state and retain every historical charge. -/
def append (build : Builder K V) (history : Built K V 0 m) (room : m + 1 ≤ n) :
    Built K V 0 (m + 1) :=
  let latest := carry build history.state room
  ⟨latest.state, history.paid.plus latest.paid⟩

/-- Run all appends up to any given prefix. -/
def grow (build : Builder K V) : (m : ℕ) → m ≤ n → Built K V 0 m
  | 0, _ => ⟨.empty, .zero⟩
  | m + 1, room => append build (grow build m (by omega)) room

end KVReads.Halfspace.Forest
