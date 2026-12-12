module

public import KVReads.Halfspace.Tree.Sample
public import KVReads.Halfspace.Tree.Append
public import KVReads.Halfspace.Sampling.Price

/-!
# Installing an index from original rows

Each static build computes its own width from its live interval and the
current prefix length. No tariff depends on a future key or query. A
writer's random tape is a product-space model of fresh bits. It is
indexed first by interval offset and length, then by level, representative
and node size. The reader retains none of these tapes.
-/

@[expose] public section

namespace KVReads.Halfspace.Tree

open Finset

variable {n d a p B : ℕ}

/-- The two per-row allowances before and during the capped sampler. -/
structure Rates where
  base : ℕ → ℕ
  geometric : ℕ → ℕ

/-- Lengths address only actual builds. A live node consumes samples
only from its own tape. -/
abbrev Tapes (n : ℕ) :=
  Fin (n + 1) → (p : Fin (n + 1)) → Fin (Nat.clog 2 p.val) → LevelTape n

/-- One deterministic family for executable examples. The accuracy and
worst-case query theorems apply to every family, including this one. -/
def zeroTapes (n : ℕ) : Tapes n := fun _ _ _ _ _ _ _ _ => 0

def intervalTapes (s : Tapes n) (a p : ℕ) (room : a + p ≤ n) :
    Fin (Nat.clog 2 p) → LevelTape n :=
  s ⟨a, by omega⟩ ⟨p, by omega⟩

/-- Each width scan reads the current interval, never the eventual
capacity as a length or a maximum over later rows. -/
def liveWidth (K : Fin n → Fin d → ℤ) (rows : Finset (Fin n)) (stop : ℕ) : ℕ :=
  Nat.clog 2 (max stop (rows.sup fun i => univ.sup fun j => (K i j).natAbs))

theorem liveWidth_spec (K : Fin n → Fin d → ℤ) (rows : Finset (Fin n)) (stop : ℕ) :
    stop ≤ 2 ^ liveWidth K rows stop ∧
      ∀ i ∈ rows, ∀ j, (K i j).natAbs ≤ 2 ^ liveWidth K rows stop := by
  have upper := Nat.le_pow_clog (by decide : 1 < 2)
    (max stop (rows.sup fun i => univ.sup fun j => (K i j).natAbs))
  exact ⟨(le_max_left ..).trans upper, fun i hi j =>
    (le_sup_of_le hi (le_sup (f := fun j => (K i j).natAbs) (mem_univ j))).trans ((le_max_right ..).trans upper)⟩

theorem liveWidth_le {K : Fin n → Fin d → ℤ} {rows : Finset (Fin n)} {stop : ℕ}
    (end_le : stop ≤ 2 ^ B) (hk : ∀ i ∈ rows, ∀ j, (K i j).natAbs ≤ 2 ^ B) :
    liveWidth K rows stop ≤ B :=
  Nat.clog_le_of_le_pow (max_le end_le
    (Finset.sup_le fun i hi => Finset.sup_le fun j _ => hk i hi j))

def localPlan (K : Fin n → Fin d → ℤ) (hd : d ≤ 128) (rates : Rates)
    (stop p : ℕ) (positive : 0 < p) (rows : Finset (Fin n)) (size : rows.card = p)
    (tapes : Fin (Nat.clog 2 p) → LevelTape n) : Prepared K rows :=
  let width := liveWidth K rows stop
  let rate := Sampling.samplerRate stop + rates.geometric width
  prepare (rates.base width) (pageSupply K hd rate) _ tapes rows
    (by rw [size]; exact positive)
    (by rw [size]; exact Nat.le_pow_clog (by decide) _)

/-- Construct just this occupied interval. The depth is computed from
its current size and the sampler uses the current prefix address bound. -/
def intervalPlan (K : Fin n → Fin d → ℤ) (hd : d ≤ 128) (rates : Rates)
    (a p : ℕ) (positive : 0 < p) (room : a + p ≤ n)
    (tapes : Fin (Nat.clog 2 p) → LevelTape n) : Prepared K (intervalRows n a p) :=
  localPlan K hd rates (a+p) p positive _ (card_intervalRows room) tapes

/-- With room already proved, the executable need only form this many
consecutive IDs. It need not compare with the ambient capacity. -/
def liveRows (a p : ℕ) (room : a+p ≤ n) : Finset (Fin n) :=
  (Finset.Ico a (a+p)).attachFin fun _ h => lt_of_lt_of_le (Finset.mem_Ico.mp h).2 room

theorem liveRows_eq (a p : ℕ) (room : a+p ≤ n) : liveRows a p room = intervalRows n a p := by
  ext i
  simp [liveRows]

def install (K V : Fin n → Fin d → ℤ) (hd : d ≤ 128) (rates : Rates)
    (fees : Fees d (Page d) Tag) (s : Tapes n) (a p : ℕ) (positive : 0 < p) (room : a+p ≤ n)
    (rows : Finset (Fin n)) (eq : rows = intervalRows n a p) :
    Forest.Installation K V (intervalRows n a p) :=
  let plan := localPlan K hd rates (a+p) p positive rows
    (by rw [eq]; exact card_intervalRows room) (intervalTapes s a p room)
  ⟨eq ▸ plan.commit V fees, plan.price⟩

def builder (K V : Fin n → Fin d → ℤ) (hd : d ≤ 128) (rates : Rates)
    (fees : Fees d (Page d) Tag) (s : Tapes n) : Forest.Builder K V :=
  fun a p positive room =>
    install K V hd rates fees s a p positive room (liveRows a p room) (liveRows_eq a p room)

theorem builder_eq (K V : Fin n → Fin d → ℤ) (hd : d ≤ 128) (rates : Rates)
    (fees : Fees d (Page d) Tag) (s : Tapes n) (a p : ℕ) (positive : 0 < p) (room : a+p ≤ n) :
    builder K V hd rates fees s a p positive room =
      let plan := intervalPlan K hd rates a p positive room (intervalTapes s a p room)
      Forest.Installation.mk (plan.commit V fees) plan.price := by
  simp only [builder, liveRows_eq]
  rfl

/-- A single static tree on the entire nonempty source. -/
def staticPlan (K : Fin n → Fin d → ℤ) (hn : 0 < n) (hd : d ≤ 128) (rates : Rates)
    (s : Tapes n) : Prepared K univ :=
  localPlan K hd rates n n hn univ (card_fin n) (s 0 (Fin.last n))

end KVReads.Halfspace.Tree
