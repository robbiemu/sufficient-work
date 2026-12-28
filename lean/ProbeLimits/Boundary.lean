module

public import ProbeLimits.Limits

/-! Boundary checks for the probe game. Approval measurability alone does
not justify conditioning on the number of insiders read. The lower bound
first passes to the finite approval signatures in Neighbors.PrivateCoins. -/

@[expose] public section

namespace ProbeLimits.Boundary

open FullPanels Neighbors

theorem tied_priority (priority : Ranking 16 48) (score : ℝ) (i j : Id) :
    orderBy priority (fun _ ↦ score) i < orderBy priority (fun _ ↦ score) j ↔
      priority i < priority j := by simp [orderBy_lt]

theorem full_readout {ι : Type} [Fintype ι] (p : Panel ι) :
    (p.observations (Function.Embedding.refl ι)).readoutRank (Function.Embedding.refl ι) =
      p.fullRank := by
  have h (v : EuclideanSpace ℝ ι) : project (Function.Embedding.refl ι) v = v := by
    ext i
    rfl
  simp [Observations.readoutRank, Panel.observations, Panel.fullRank, h]

theorem zero_update {ι κ : Type} [Fintype ι] [Fintype κ] (p : Panel ι) (readout : κ ↪ ι)
    (zeroUpdate : center (p.selected readout) p.rows = 0) :
    ¬Target.direction.Domain readout p := fun dom ↦ (dom.2 rfl).1 zeroUpdate

theorem kendall_boundary (rank : Equiv.Perm Rank.Row) (h : (Rank.inversions rank).card = 504) :
    Rank.kendall rank = 1 / 2 := by norm_num [Rank.kendall, h]

theorem kendall_below (rank : Equiv.Perm Rank.Row) (h : (Rank.inversions rank).card = 505) :
    Rank.kendall rank < 1 / 2 := (Rank.kendall_lt_half _).mpr h.ge

theorem repeat_probe {Reply : Type} (g : Oracle Reply) (i : Id) :
    (queried (.ask i (fun _ ↦ .ask i (fun _ ↦ .stop true))) g).card = 1 := by
  simp [queried_ask]

def commonOutsiders : List Id := List.ofFn fun j : Fin 29 ↦ Sum.inr ⟨j.val, by omega⟩

def ids (seed : Bool) : List Id :=
  (if seed then Sum.inl 0 else Sum.inr 29) :: commonOutsiders

def rule (seed : Bool) : Policy Unit := readInto (ids seed) (fun _ ↦ ()) (fun _ ↦ true)

theorem count (seed : Bool) : (ids seed).toFinset.card = 30 ∧
    (ids seed).toFinset.toLeft.card = (if seed then 1 else 0) := by
  cases seed <;> decide +kernel

/-- The two seeds probe 29 common outsiders and one different ID.
Both approve. On the trivial sigma algebra a split event is not measurable. -/
theorem approvals_and_splits (p : Oracle Unit) :
    @MeasurableSet Bool ⊥ {seed : Bool | (view (rule seed) p).approve = true} ∧
    ¬@MeasurableSet Bool ⊥ {seed : Bool | (queried (rule seed) p).toLeft.card = 1} := by
  have a (seed : Bool) : (view (rule seed) p).approve = true :=
    (readInto_spec (ids seed) (fun _ ↦ ()) p (fun _ ↦ true)).2
  have e : {seed : Bool | (queried (rule seed) p).toLeft.card = 1} = {true} := by
    ext seed
    change (queried (readInto (ids seed) (fun _ ↦ ()) (fun _ ↦ true)) p).toLeft.card = 1 ↔ seed = true
    rw [(readInto_spec (ids seed) (fun _ ↦ ()) p (fun _ ↦ true)).1, (count seed).2]
    cases seed <;> decide
  have all : {seed : Bool | (view (rule seed) p).approve = true} = Set.univ :=
    Set.eq_univ_iff_forall.mpr (fun b ↦ a b)
  constructor
  · rw [all]
    exact MeasurableSet.univ
  · rw [e, MeasurableSpace.measurableSet_bot_iff]
    rintro (empty | whole)
    · have h : true ∈ ({true} : Set Bool) := rfl
      rw [empty] at h
      exact h
    · have h : false ∈ ({true} : Set Bool) := whole ▸ Set.mem_univ _
      cases h

end ProbeLimits.Boundary
