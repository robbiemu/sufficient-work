module

public import KVReads.Halfspace.Tree.Grouping
public import KVReads.Halfspace.Tree.Construction
public import KVReads.Halfspace.Tree.Masked

/-!
# Connecting geometric certificates to the writer

Each accepted sample generates an actual header. The local check keeps
the sample size and source provenance as well as the geometric evidence.
This permits later bounds on encoded operands. The published traversal
uses the same executable `Geometry.choose` as the geometric proof.
-/

@[expose] public section

namespace KVReads.Halfspace

variable {n d k : ℕ} {K V : Fin n → Fin d → ℤ} {rows : Finset (Fin n)}

namespace Tree

/-- One accepted sample. `price` records the sampling bill on this node. -/
structure Advice (K : Fin n → Fin d → ℤ) (rows : Finset (Fin n)) where
  mask : Geometry.Mask d
  valid : mask.Valid K rows
  header : Geometry.Header mask.width
  built : header = Geometry.publish header.sample
  passed : Geometry.PairCheck (fun i => mask.project (K i)) rows header
  cap : header.sample.length ≤ 2 ^ 27
  source : ∀ u ∈ header.sample, ∃ i ∈ rows, mask.project (K i) = u
  bounded : 2 * (rows.image fun i =>
    Geometry.signature header (mask.project (K i))).card ≤ fanout
  price : ℕ
  /-- Cache the partition, since its rows are needed both for recursion
  and later for packing the parent. -/
  entries : List (Grouping.Entry n (Geometry.Label mask.width))
  grouped : entries =
    Grouping.partition rows fun i => Geometry.signature header (mask.project (K i))

namespace Advice

def labels (a : Advice K rows) (c : Fin a.entries.length) : Tag :=
  tag (Grouping.tags a.entries c)

theorem split (a : Advice K rows) (large : 2 ≤ rows.card) :
    Split rows (Grouping.groups a.entries) := by
  rw [a.grouped]
  exact Grouping.split large a.bounded

theorem page (a : Advice K rows) :
    geometryCheck K _ rows (Grouping.groups a.entries) ⟨a.mask, a.header⟩ a.labels := by
  refine ⟨a.valid, Grouping.tags a.entries, rfl, ?_⟩
  rw [a.grouped]
  exact {
    passed := a.passed
    uniform := fun c i mem => (Grouping.uniform_rows c i mem).2
    subset := fun c _ mem => (Grouping.uniform_rows c _ mem).1
    separate := Grouping.separate_groups ..
    built := a.built
    cap := a.cap
    source := a.source
  }

end Advice

/-- The writer retains only the plan price and its materialized tree.
The structural checks are erased in the executable. -/
structure Prepared (K : Fin n → Fin d → ℤ) (rows : Finset (Fin n)) where
  plan : GeometryPlan n d
  checked : plan.Checked K (geometryCheck K) rows
  price : ℕ

def Prepared.commit (prepared : Prepared K rows) (V : Fin n → Fin d → ℤ)
    (fees : Fees d (Page d) Tag) : Block K V rows :=
  publish K V rows navigate fees prepared.plan prepared.checked.routes

/-- Pack all child plans once, including their bills. The parent prepays
its own row work and the selected sample. -/
def assemble (base : ℕ) (a : Advice K rows) (large : 2 ≤ rows.card)
    (children : ∀ c, Prepared K (Grouping.groups a.entries c)) : Prepared K rows :=
  let pairs := Vector.ofFn fun c =>
    let child := children c
    (child.plan, child.price)
  let plans := lookup (Vector.ofFn fun c => (lookup pairs c).1)
  let p := Plan.branch (Page.mk a.mask a.header) a.labels (Grouping.groups a.entries) plans
  ⟨p, .branch (a.split large) a.page (fun c => by
      simp only [plans, pairs, lookup_ofFn_eq]
      exact (children c).checked),
    base * rows.card + a.price + ∑ c, (lookup pairs c).2⟩

theorem assemble_price (base : ℕ) (a : Advice K rows) (large : 2 ≤ rows.card)
    (children : ∀ c, Prepared K (Grouping.groups a.entries c)) :
    (assemble base a large children).price =
      base * rows.card + a.price + ∑ c, (children c).price := by
  simp only [assemble, lookup_ofFn_eq]

end Tree

end KVReads.Halfspace
