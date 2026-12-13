module

public import KVReads.Halfspace.Tree.Compiler
public import KVReads.Halfspace.Sampling

/-!
# Address and coordinate bounds on all writer nodes

A local cardinality bound by itself says nothing about the largest row ID.
Carry the actual live interval endpoint through every split. This covers
every slot of every possible draw, including rejected tuples and those
visited during the exhaustive fallback.
-/

@[expose] public section

namespace KVReads.Halfspace

variable {n d k a p N B : ℕ} {K : Fin n → Fin d → ℤ} {rows : Finset (Fin n)}
  {groups : Fin k → Finset (Fin n)}

theorem Split.subset (ok : Split rows groups) (c : Fin k) : groups c ⊆ rows := by
  intro i hi
  rw [← ok.cover]
  exact Finset.mem_biUnion.mpr ⟨c, Finset.mem_univ c, hi⟩

namespace Plan

variable {H L : Type} {check : LocalCheck n H L} {plan : Plan n H L}

/-- A property of the root and every recursive invocation of the writer. -/
def Throughout (P : Finset (Fin n) → Prop) (rows : Finset (Fin n)) : Plan n H L → Prop
  | .leaf _ => P rows
  | .branch _ _ group child => P rows ∧ ∀ c, Throughout P (group c) (child c)

theorem Checked.throughout (ok : plan.Checked K check rows)
    {P : Finset (Fin n) → Prop} (all : ∀ node ⊆ rows, P node) :
    plan.Throughout P rows := by
  induction ok with
  | leaf => exact all _ (Finset.Subset.refl _)
  | branch split _ _ ih =>
    exact ⟨all _ (Finset.Subset.refl _), fun c =>
      ih c fun node sub => all node (sub.trans (split.subset c))⟩

end Plan

namespace Tree

/-- Local width and the endpoint supplied to the address tariff. -/
structure Live (K : Fin n → Fin d → ℤ) (N B : ℕ) (rows : Finset (Fin n)) : Prop where
  inside : ∀ i ∈ rows, i.val < N
  size : rows.card ≤ N
  endpoint : N ≤ 2^B
  keys : ∀ i ∈ rows, ∀ j, (K i j).natAbs ≤ 2^B

namespace Live

theorem restrict (h : Live K N B rows) {node : Finset (Fin n)} (sub : node ⊆ rows) :
    Live K N B node :=
  ⟨fun i hi => h.inside i (sub hi), (Finset.card_le_card sub).trans h.size, h.endpoint,
    fun i hi => h.keys i (sub hi)⟩

theorem project (h : Live K N B rows) (mask : Geometry.Mask d) :
    Live (fun i => mask.project (K i)) N B rows :=
  ⟨h.inside, h.size, h.endpoint, fun i hi => mask.project_le _ (h.keys i hi)⟩

theorem interval (K : Fin n → Fin d → ℤ) (room : a + p ≤ n) :
    Live K (a+p) (liveWidth K (intervalRows n a p) (a+p)) (intervalRows n a p) := by
  have bound := liveWidth_spec K (intervalRows n a p) (a+p)
  exact ⟨fun _ hi => (mem_intervalRows.mp hi).2,
    (card_intervalRows room).le.trans (Nat.le_add_left ..), bound.1, bound.2⟩

end Live

def DrawsFit (N : ℕ) (rows : Finset (Fin n)) : Prop :=
  ∀ s (ω : Sampling.Draw rows.card s) (j : Fin s),
    ((Sampling.orderedRows rows)[ω j]).val ≤ 2^Sampling.counterWidth N

theorem Live.draws_fit (h : Live K N B rows) : DrawsFit N rows := by
  intro s ω j
  rw [Sampling.orderedRows_get]
  exact Sampling.sample_ids_fit rows h.inside ω j

theorem interval_live (K : Fin n → Fin d → ℤ) (hd : d ≤ 128)
    (positive : 0 < p) (room : a + p ≤ n) (tapes : Fin (Nat.clog 2 p) → LevelTape n) :
    (intervalPlan K hd rates a p positive room tapes).plan.Throughout
      (Live K (a+p) (liveWidth K (intervalRows n a p) (a+p))) (intervalRows n a p) :=
  (intervalPlan K hd rates a p positive room tapes).checked.throughout
    fun _ sub => (Live.interval K room).restrict sub

/-- The compiled writer's real sample addresses fit the live word at
every depth. The bound uses the interval endpoint, never ambient capacity. -/
theorem live_sample_ids (K : Fin n → Fin d → ℤ) (hd : d ≤ 128)
    (positive : 0 < p) (room : a + p ≤ n) (tapes : Fin (Nat.clog 2 p) → LevelTape n) :
    (intervalPlan K hd rates a p positive room tapes).plan.Throughout
      (DrawsFit (a+p)) (intervalRows n a p) :=
  (intervalPlan K hd rates a p positive room tapes).checked.throughout
    fun _ sub => ((Live.interval K room).restrict sub).draws_fit

end Tree

end KVReads.Halfspace
