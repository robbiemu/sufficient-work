module

public import CalibrationInformation.Necessary.Physical
public import Mathlib.Order.Filter.Finite

/-! The fixed-width code gives a prefix-free code at the same cap. For random
tapes, the finite separating queries and finite family allow the pointwise
correctness events to be intersected. The nontrivial filter may be the
almost-everywhere filter of any probability law on tapes. -/

@[expose] public section

namespace CalibrationInformation.Necessary

open Filter

set_option exponentiation.threshold 1200

variable {g k : ℕ}

def PrefixService (b : NativeBank g k) (bits : ℕ) : Prop :=
  ∃ (put : Batches k → List Bool) (read : List Bool → Reader (Fin g)),
    (∀ x, Serves (b.table x) (read (put (b.input x)))) ∧
    (∀ x, (put (b.input x)).length ≤ bits) ∧
    InformationTheory.IsPrefixFree (Set.range (put ∘ b.input))

private theorem prefix_of_fixed (b : NativeBank g k) {bits : ℕ} (h : FixedService b bits) :
    PrefixService b bits := by
  classical
  obtain ⟨put, read, correct⟩ := h
  let e : Fin (2^bits) ≃ List.Vector Bool bits := Fintype.equivOfCardEq (by simp)
  let word (p : Fin (2^bits)) := (e p).toList
  have len (p) : (word p).length = bits := (e p).property
  have hi : Function.Injective word := fun _ _ heq ↦ e.injective (Subtype.ext heq)
  refine ⟨word ∘ put, read ∘ Function.invFun word, ?_, fun x ↦ (len (put (b.input x))).le, ?_⟩
  · intro x
    simpa only [Function.comp_apply, Function.leftInverse_invFun hi (put (b.input x))] using correct x
  · rintro _ ⟨x,rfl⟩ _ ⟨y,rfl⟩ hp
    exact hp.eq_of_length ((len _).trans (len _).symm)

theorem ExactFamily.prefix_iff {b : NativeBank g k} (h : ExactFamily b) (bits : ℕ) :
    PrefixService b bits ↔ necessaryBits g ≤ bits := by
  refine ⟨?_, fun hb ↦ prefix_of_fixed b ((h.fixed bits).mpr hb)⟩
  rintro ⟨put,read,correct,cap,free⟩
  exact h.prefixFree bits put read correct cap free

theorem ExactFamily.zero_error_bound {b : NativeBank g k} (h : ExactFamily b)
    {Tape : Type*} (good : Filter Tape) [good.NeBot] (bits : ℕ)
    (put : Tape → Batches k → List Bool) (read : Tape → List Bool → Reader (Fin g))
    (correct : ∀ x B, ∀ᶠ ω in good, Admissible (b.table x) B (read ω (put ω (b.input x)) B))
    (cap : ∀ x, ∀ᶠ ω in good, (put ω (b.input x)).length ≤ bits)
    (free : ∀ᶠ ω in good, InformationTheory.IsPrefixFree (Set.range (put ω ∘ b.input))) :
    necessaryBits g ≤ bits := by
  obtain ⟨queries, separate⟩ := h.separating
  have hc : ∀ᶠ ω in good, ∀ x, ∀ B ∈ queries,
      Admissible (b.table x) B (read ω (put ω (b.input x)) B) :=
    eventually_all.mpr fun x ↦ (eventually_all_finset queries).mpr fun B _ ↦ correct x B
  obtain ⟨ω, hw, hcap, hfree⟩ := (hc.and ((eventually_all.mpr cap).and free)).exists
  have hi : Function.Injective (put ω ∘ b.input) := by
    intro x y heq
    by_contra hn
    obtain ⟨B, hB, fail⟩ := separate x y hn
    have hy := hw y B hB
    change put ω (b.input x) = put ω (b.input y) at heq
    rw [← heq] at hy
    exact fail _ ⟨hw x B hB, hy⟩
  exact (card_fits_iff g bits).mp (card_le_of_prefixFree_cap bits _ hi hcap hfree)

end CalibrationInformation.Necessary
