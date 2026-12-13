module

public import KVReads.Li.Basic

/-! # What the live query buys before sampling

The only score inputs to this pass are the purchased block maxima. Materialize
the global maximum once per test and the outward upper numerator once per
block and test. The full cache appears only in the proof of the bounds. -/

@[expose] public section

namespace KVReads.Li

open Finset
open Halfspace (lookup lookup_ofFn precision)

variable {B m H : ℕ}

/-- The shift and block bounds are stored arrays, with one common binary scale. -/
structure Summary (B H : ℕ) where
  shifts : Vector ℚ H
  numerators : Vector (Vector ℕ H) B

def Summary.shift (s : Summary B H) := lookup s.shifts

def Summary.upper (s : Summary B H) (j : Fin B) := lookup (lookup s.numerators j)

def Summary.total (s : Summary B H) (h : Fin H) := ∑ j, s.upper j h

/-- The precision of these numerators is fixed at publication of the call. -/
def summarize [NeZero B] (m : ℕ) (peak : Fin B → Fin H → ℚ) : Summary B H :=
  let t := Vector.ofFn fun h => univ.sup' univ_nonempty (fun j => peak j h)
  let u := Vector.ofFn fun j => Vector.ofFn fun h =>
    Weight.lower (lookup t h - peak j h) (precision (B*m)) + 2
  ⟨t,u⟩

/-- A consumer of the paid summary need not know the search algorithm. -/
structure Sound [NeZero B] [NeZero m] (s : Scores B m H) (v : Summary B H) : Prop where
  exact : ∀ h, v.shift h = maximum s h
  covers : ∀ j h i, weights s h (j,i) ≤ (v.upper j h:ℝ) / 2^precision (B*m)
  tight : ∀ j h, ∃ i, (v.upper j h:ℝ) / 2^precision (B*m) ≤
    weights s h (j,i) + 2 / 2^precision (B*m)
  positive : ∀ j h, 0 < v.upper j h
  bounded : ∀ j h, v.upper j h ≤ 2^precision (B*m) + 2

variable [NeZero B] [NeZero m]
variable {s : Scores B m H} {peak : Fin B → Fin H → ℚ}

theorem Maxima.shift_eq (hp : Maxima s peak) (h : Fin H) :
    (summarize m peak).shift h = maximum s h := by
  simp only [summarize, Summary.shift, lookup_ofFn]
  apply le_antisymm
  · refine (sup'_le_iff _ _).mpr fun j _ => ?_
    obtain ⟨i, hi⟩ := hp.attained j h
    exact hi.ge.trans (score_le s h (j,i))
  · obtain ⟨⟨j,i⟩, e⟩ := max_witness s h
    exact e.le.trans ((hp.upper j h i).trans
      (le_sup' (fun k => peak k h) (mem_univ j)))

theorem Maxima.peak_le (hp : Maxima s peak) (j : Fin B) (h : Fin H) :
    peak j h ≤ maximum s h := by
  obtain ⟨i, hi⟩ := hp.attained j h
  exact hi.ge.trans (score_le s h (j,i))

theorem Maxima.upper_eq (hp : Maxima s peak) (j : Fin B) (h : Fin H) :
    (summarize m peak).upper j h =
      Weight.lower (maximum s h - peak j h) (precision (B*m)) + 2 := by
  rw [← hp.shift_eq h]
  simp only [summarize, Summary.upper, Summary.shift, lookup_ofFn]

/-- At most one upward error is paid per block, regardless of its row count. -/
theorem Maxima.sound (hp : Maxima s peak) : Sound s (summarize m peak) := by
  have hδ (j : Fin B) (h : Fin H) := sub_nonneg.mpr (hp.peak_le j h)
  refine ⟨hp.shift_eq, ?_, ?_, ?_, ?_⟩
  · intro j h i
    rw [hp.upper_eq, Nat.cast_add, Nat.cast_ofNat]
    apply le_trans _ (Weight.upper_bounds (hδ j h) _).1
    exact Weight.antitone (sub_le_sub_left (hp.upper j h i) _)
  · intro j h
    obtain ⟨i,hi⟩ := hp.attained j h
    refine ⟨i, ?_⟩
    rw [hp.upper_eq, Nat.cast_add, Nat.cast_ofNat, weights, deficit, hi]
    exact (Weight.upper_bounds (hδ j h) _).2
  · intro j h
    rw [hp.upper_eq]
    omega
  · intro j h
    rw [hp.upper_eq]
    exact Nat.add_le_add_right (Weight.lower_le (hδ j h) _) _

end KVReads.Li
