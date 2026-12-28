module

public import ProbeLimits.Sampling
public import Mathlib.Algebra.BigOperators.Ring.Finset

/-! Identical adaptive transcripts off the changed IDs. Independent mark insertion
is counted after fixing the ordinary path, so its final split may depend on replies. -/

@[expose] public section

namespace ProbeLimits

variable {Id Reply Decision : Type*}

/-- Fix the private coins first. A branch may inspect the entire reply to the queried ID. -/
inductive ProbeTree (Id Reply Decision : Type*)
  | stop (decision : Decision)
  | ask (id : Id) (next : Reply → ProbeTree Id Reply Decision)

namespace ProbeTree

def run (oracle : Id → Reply) : ProbeTree Id Reply Decision → List (Id × Reply) × Decision
  | .stop decision => ([], decision)
  | .ask id next =>
    let (tail, decision) := (next (oracle id)).run oracle
    ((id, oracle id) :: tail, decision)

/-- Agreement on just the IDs reached by the first adaptive run suffices for its whole
transcript, including the decisions of early-stopping trees. -/
theorem run_congr_on_path (tree : ProbeTree Id Reply Decision) (left right : Id → Reply)
    (hagrees : ∀ p ∈ (tree.run left).1, left p.1 = right p.1) :
    tree.run left = tree.run right := by
  induction tree with
  | stop => rfl
  | ask id next ih =>
    have h : left id = right id := hagrees (id, left id) (by simp [run])
    have tail := ih (left id) (fun p hp ↦ hagrees p (by simp [run, hp]))
    simp only [run]
    rw [← h, tail]

/-- If only marked rows changed, avoiding the marks in either neighbor preserves the
entire padded path and the decision, for a numerical or a gradient-valued oracle. -/
theorem run_eq_of_miss (tree : ProbeTree Id Reply Decision) (left right : Id → Reply)
    (marked : Id → Prop) (locality : ∀ i, ¬marked i → left i = right i)
    (avoids : ∀ p ∈ (tree.run left).1, ¬marked p.1) : tree.run left = tree.run right :=
  tree.run_congr_on_path left right fun p hp ↦ locality p.1 (avoids p hp)

end ProbeTree

open Finset

/-- Uniform insertion positions in both shuffled strata miss the probes of a fixed path. -/
def insertionMiss {k n : ℕ} (I : Finset (Fin k)) (O : Finset (Fin n)) (r : ℕ) : ℚ :=
  (((samples k r ×ˢ samples n r).filter
    (fun p ↦ Disjoint I p.1 ∧ Disjoint O p.2)).card : ℚ) /
    (samples k r ×ˢ samples n r).card

theorem insertionMiss_eq {k n : ℕ} (I : Finset (Fin k)) (O : Finset (Fin n)) (r : ℕ) :
    insertionMiss I O r = miss k I.card r * miss n O.card r := by
  rw [insertionMiss, filter_product, card_product, card_product, avoiding_card,
    avoiding_card, samples_card, samples_card, Nat.cast_mul, Nat.cast_mul, miss, miss,
    div_mul_div_comm]

/-- Group complete assuring ordinary paths by their actual split, then independently
insert marks. Each path carries its own weight and can choose which stratum to visit next. -/
theorem ordinary_paths_miss {Path K : Type*} [Field K] [CharZero K] {k n : ℕ}
    (completed : Finset Path) (weight : Path → K) (posI : Path → Finset (Fin k))
    (posO : Path → Finset (Fin n)) (s t r : ℕ) :
    let split := completed.filter (fun p ↦ (posI p).card = s ∧ (posO p).card = t)
    ∑ p ∈ split, (insertionMiss (posI p) (posO p) r : K) * weight p =
      ((miss k s r * miss n t r : ℚ) : K) * ∑ p ∈ split, weight p := by
  dsimp only
  rw [mul_sum]
  apply sum_congr rfl
  intro p hp
  obtain ⟨hI, hO⟩ := (mem_filter.mp hp).2
  rw [insertionMiss_eq, hI, hO]

end ProbeLimits
