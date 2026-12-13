module

public import KVReads.Halfspace.Tree.Node
public import KVReads.Halfspace.Tree.Values
public import KVReads.Halfspace.Geometry.Records

/-!
# Constructing and publishing a static tree

A plan is writer input. It carries a representative row at a constant-key
leaf, and labels and row partitions at an internal node. The writer builds
child arrays eagerly, rereading the source to materialize every aggregate.
It returns exact counters for pages, child records and source row reads.
They exclude preparation of the plan (sampling, pair tests and grouping).

The local check is a parameter so the same writer can consume geometric
certificates. The public index requires sound routing and the half-mass
test, never a hypothesis about a whole query's answer or visits.
-/

@[expose] public section

namespace KVReads.Halfspace

variable {n d k : ℕ} {H L : Type}

/-- The paper's uniform fanout cap, with room for the split of a large class. -/
def fanout : ℕ := 2 ^ 463000

/-- A local partition, with the ceiling in the half-size check. -/
structure Split (rows : Finset (Fin n)) (groups : Fin k → Finset (Fin n)) : Prop where
  cover : Finset.univ.biUnion groups = rows
  disjoint : (↑(Finset.univ : Finset (Fin k)) : Set (Fin k)).PairwiseDisjoint groups
  occupied : ∀ c, (groups c).Nonempty
  branching : 2 ≤ k
  bounded : k ≤ fanout
  halved : ∀ c, 2 * (groups c).card ≤ rows.card + 1

/-- Local consequences of the sample, vertex, pair and signature checks. -/
structure Routing (K : Fin n → Fin d → ℤ) (rows : Finset (Fin n))
    (groups : Fin k → Finset (Fin n))
    (route : (Fin d → ℤ) → ℤ → Fin k → Decision) : Prop where
  accept : ∀ Q T c, route Q T c = .accept → ∀ i ∈ groups c, T ≤ dot Q (K i)
  reject : ∀ Q T c, route Q T c = .reject → ∀ i ∈ groups c, dot Q (K i) < T
  mixed : ∀ Q T, 2 * (∑ c with route Q T c = .recurse, (groups c).card) ≤ rows.card

abbrev LocalCheck (n : ℕ) (H L : Type) :=
  ∀ k : ℕ, Finset (Fin n) → (Fin k → Finset (Fin n)) → H → (Fin k → L) → Prop

def routingCheck (K : Fin n → Fin d → ℤ) (choose : Choose d H L) : LocalCheck n H L :=
  fun _ rows groups h tags =>
    Routing K rows groups fun Q T c => (choose h Q T).act (tags c)

/-- The row IDs and partition are used in construction only. -/
inductive Plan (n : ℕ) (H L : Type) where
  | leaf (i : Fin n)
  | branch (h : H) {k : ℕ} (tags : Fin k → L) (groups : Fin k → Finset (Fin n))
      (child : Fin k → Plan n H L)

/-- A packed tree and the writer's structural charges. -/
structure Inventory (d : ℕ) (H L : Type) where
  root : Tree d H L
  pages : ℕ
  entries : ℕ
  sourceReads : ℕ
  /-- Maximum integer log of any absolute coordinate of a stored key. -/
  keyBits : ℕ

/-- A count and the full vector of original signed sums, stored now. -/
def aggregate (V : Fin n → Fin d → ℤ) (rows : Finset (Fin n)) : Aggregate d :=
  ⟨rows.card, packedSum V rows⟩

namespace Plan

/-- Local writer obligations. Internal nodes are checked before publication.
At a leaf the stored key must represent every member, including the representative. -/
inductive Checked (K : Fin n → Fin d → ℤ) (check : LocalCheck n H L) :
    Finset (Fin n) → Plan n H L → Prop where
  | leaf {rows : Finset (Fin n)} {r : Fin n} (mem : r ∈ rows)
      (constant : ∀ i ∈ rows, K i = K r) : Checked K check rows (.leaf r)
  | branch {rows : Finset (Fin n)} {h : H} {k : ℕ} {tags : Fin k → L}
      {groups : Fin k → Finset (Fin n)} {child : Fin k → Plan n H L}
      (split : Split rows groups) (ok : check k rows groups h tags)
      (children : ∀ c, Checked K check (groups c) (child c)) :
      Checked K check rows (.branch h tags groups child)

/-- Each source read is a row-vector read. The extra leaf read stores
the representative key. A parent pays anew for each child aggregate. -/
def write (K V : Fin n → Fin d → ℤ) (rows : Finset (Fin n)) :
    Plan n H L → Inventory d H L
  | .leaf i =>
    let key := Vector.ofFn (K i)
    ⟨.leaf key (aggregate V rows), 1, 0, rows.card + 1, Geometry.keyHeight (lookup key)⟩
  | .branch h (k := k) tags groups child =>
    let parts := Vector.ofFn fun c => write K V (groups c) (child c)
    let pointers := Vector.ofFn fun c => (lookup parts c).root
    let totals := Vector.ofFn fun c => aggregate V (groups c)
    ⟨.branch h (Vector.ofFn tags) totals (lookup pointers),
      1 + ∑ c, (lookup parts c).pages,
      k + ∑ c, (lookup parts c).entries,
      (∑ c, (groups c).card) + ∑ c, (lookup parts c).sourceReads,
      Finset.univ.sup fun c => (lookup parts c).keyBits⟩

end Plan

/-- The accounting traversal prices the exact same headers and labels.
Arithmetic and transfer costs of the fixed-layout fields are separate. -/
structure Fees (d : ℕ) (H L : Type) where
  header : H → (Fin d → ℤ) → ℤ → ℕ
  label : H → L → ℕ
  headerBits : H → ℕ
  labelBits : L → ℕ

/-- A published static index on one block. The plan and source arrays do
not occur in the query data, only in the erased publication evidence. -/
structure Block (K V : Fin n → Fin d → ℤ) (rows : Finset (Fin n)) where
  Header : Type
  Label : Type
  choose : Choose d Header Label
  fees : Fees d Header Label
  inventory : Inventory d Header Label
  written : ∃ p : Plan n Header Label,
    p.Checked K (routingCheck K choose) rows ∧ inventory = p.write K V rows

variable {K V : Fin n → Fin d → ℤ} {rows : Finset (Fin n)}

/-- Publish once, before any query. -/
def publish (K V : Fin n → Fin d → ℤ) (rows : Finset (Fin n))
    (choose : Choose d H L) (fees : Fees d H L) (p : Plan n H L)
    (checked : p.Checked K (routingCheck K choose) rows) :
    Block K V rows :=
  ⟨H, L, choose, fees, p.write K V rows, p, checked, rfl⟩

def Block.run (b : Block K V rows) (Q : Fin d → ℤ) (T : ℤ) : Reply d :=
  b.inventory.root.read b.choose Q T

abbrev Index (K V : Fin n → Fin d → ℤ) := Block K V Finset.univ

/-- The public single-tree query. -/
def run (idx : Index K V) (Q : Fin d → ℤ) (T : ℤ) : Reply d := idx.run Q T

end KVReads.Halfspace
