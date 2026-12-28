module

public import ProbeLimits.FullPanels.Rule

/-! A fixed adaptive decision sees the same path after flipping a canonical unread
sign. The choice depends only on the path, so the flip is its own inverse. -/

@[expose] public section

noncomputable section

namespace ProbeLimits.Coverage

open Finset Neighbors FullPanels

abbrev Signs := Finset Id

/-- A signing is represented by its positive IDs. -/
def layer (n : ℕ) : Finset Signs := univ.powersetCard n

@[simp] theorem mem_layer {s : Signs} {n : ℕ} : s ∈ layer n ↔ s.card = n := by
  simp [layer]

def adjacent : Finset Signs := layer 31 ∪ layer 33

@[simp] theorem mem_adjacent {s : Signs} : s ∈ adjacent ↔ s.card = 31 ∨ s.card = 33 := by
  simp [adjacent]

def flip (i : Id) (s : Signs) : Signs := if i ∈ s then s.erase i else insert i s

theorem flip_twice (i : Id) (s : Signs) : flip i (flip i s) = s := by
  by_cases h : i ∈ s <;> simp [flip, h]

theorem flip_other {i j : Id} (hne : j ≠ i) (s : Signs) : j ∈ flip i s ↔ j ∈ s := by
  by_cases h : i ∈ s <;> simp [flip, h, hne]

theorem flip_mem {s : Signs} (hs : s ∈ layer 32) (i : Id) : flip i s ∈ adjacent := by
  rw [mem_layer] at hs
  by_cases h : i ∈ s
  · simp [flip, h, card_erase_of_mem h, hs]
  · simp [flip, h, card_insert_of_notMem h, hs]

/-- The fallback ID is irrelevant. The construction only uses paths omitting an ID. -/
def unread (path : Finset Id) : Id :=
  if h : pathᶜ.Nonempty then h.choose else .inl 0

theorem unread_not_mem (path : Finset Id) (cap : path.card < 64) : unread path ∉ path := by
  have h : pathᶜ.Nonempty := by
    rw [← Finset.card_pos, card_compl]
    simpa using cap
  rw [unread, dite_eq_left h]
  exact mem_compl.mp h.choose_spec

variable {Reply : Type*} (g : Signs → Oracle Reply) (tree : Policy Reply)

/-- Flip one sign without padding the original tree. -/
def neighbor (s : Signs) := flip (unread (queried tree (g s))) s

abbrev accepts (s : Signs) := (tree.run (g s)).2 = true

variable (locality : ∀ s i j, j ≠ i → g s j = g (flip i s) j)
variable (cap : ∀ s ∈ layer 32, (queried tree (g s)).card < 64)

include locality cap in
theorem same_path {s : Signs} (hs : s ∈ layer 32) :
    tree.run (g s) = tree.run (g (neighbor g tree s)) := by
  apply tree.run_congr_on_path
  intro pair hp
  apply locality
  intro he
  apply unread_not_mem _ (cap s hs)
  rw [← he]
  exact List.mem_toFinset.mpr (List.mem_map.mpr ⟨pair, hp, rfl⟩)

include locality cap in
theorem recover {s : Signs} (hs : s ∈ layer 32) :
    neighbor g tree (neighbor g tree s) = s := by
  have same : queried tree (g (neighbor g tree s)) = queried tree (g s) := by
    unfold queried
    rw [same_path g tree locality cap hs]
  rw [neighbor, same, neighbor, flip_twice]

include locality cap in
theorem accepted_injection :
    #{s ∈ layer 32 | accepts g tree s} ≤ #{s ∈ adjacent | accepts g tree s} := by
  classical
  apply card_le_card_of_injOn (neighbor g tree)
  · intro s hs
    obtain ⟨bal, ok⟩ := mem_filter.mp hs
    exact mem_filter.mpr ⟨flip_mem bal _, by
      unfold accepts at *
      rwa [← same_path g tree locality cap bal]⟩
  · intro s hs t ht eq
    exact (recover g tree locality cap (mem_filter.mp hs).1).symm.trans
      ((congrArg (neighbor g tree) eq).trans (recover g tree locality cap (mem_filter.mp ht).1))

end ProbeLimits.Coverage
