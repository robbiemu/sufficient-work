module

public import CalibrationInformation.Normal.Readers.Tables
public import Mathlib.Order.Filter.Finite

/-! Each service has its own query and answer type. A reply may be any optimal
witness at the inclusive ceiling. The value service never observes the mask. -/

@[expose] public section

noncomputable section

namespace CalibrationInformation.Normal

open Finset

inductive Service
  | losses
  | priced
  | value

namespace Service

def bits : Service → ℕ
  | .losses | .priced => 15928
  | .value => 15559

abbrev Query : Service → Type
  | .losses => Finset Tile
  | .priced | .value => ℚ

abbrev Answer : Service → Type
  | .losses => LossPair
  | .priced => Option (Finset Tile × ℚ)
  | .value => Option ℚ

def Allows : (s : Service) → Table Tile → s.Query → s.Answer → Prop
  | .losses, d, mask, answer => d.losses mask = answer
  | .priced, d, budget, answer => Admissible d budget answer
  | .value, d, budget, none => ∀ t, budget < d.second t
  | .value, d, budget, some quote => ∃ t, Optimal d budget t quote

abbrev Read (s : Service) := s.Query → s.Answer

def Correct (s : Service) (d : Table Tile) (read : s.Read) : Prop :=
  ∀ q, s.Allows d q (read q)

def Fixed (s : Service) (k : ℕ) : Prop :=
  ∃ (put : Input → Fin (2^k)) (read : Fin (2^k) → s.Read),
    ∀ x, s.Correct (record x) (read (put x))

def Prefix (s : Service) (k : ℕ) : Prop :=
  ∃ (put : Input → List Bool) (read : List Bool → s.Read),
    (∀ x, s.Correct (record x) (read (put x))) ∧
    (∀ x, (put x).length ≤ k) ∧ InformationTheory.IsPrefixFree (Set.range put)

open Filter

/-- A pointwise guarantee over tapes, for example the almost-everywhere filter.
We never assume that a single tape works simultaneously on the whole bank. -/
def ZeroError (s : Service) (k : ℕ) {Ω : Type*} (good : Filter Ω) : Prop :=
  ∃ (put : Ω → Input → List Bool) (read : Ω → List Bool → s.Read),
    (∀ x q, ∀ᶠ ω in good, s.Allows (record x) q (read ω (put ω x) q)) ∧
    (∀ x, ∀ᶠ ω in good, (put ω x).length ≤ k) ∧
    ∀ᶠ ω in good, InformationTheory.IsPrefixFree (Set.range (put ω))

theorem fixed_prefix {s : Service} {k : ℕ} (h : s.Fixed k) : s.Prefix k := by
  classical
  obtain ⟨put,read,ok⟩ := h
  let e : Fin (2^k) ≃ List.Vector Bool k := Fintype.equivOfCardEq (by simp)
  let word (p : Fin (2^k)) := (e p).toList
  have len (p) : (word p).length = k := (e p).property
  have hi : Function.Injective word := fun _ _ eq ↦ e.injective (Subtype.ext eq)
  refine ⟨word ∘ put, read ∘ Function.invFun word, ?_, fun x ↦ (len (put x)).le, ?_⟩
  · intro x
    simpa only [Function.comp_apply, Function.leftInverse_invFun hi (put x)] using ok x
  · rintro _ ⟨x,rfl⟩ _ ⟨y,rfl⟩ hp
    exact hp.eq_of_length ((len _).trans (len _).symm)

theorem prefix_zeroError {s : Service} {k : ℕ} (h : s.Prefix k) {Ω : Type*} (good : Filter Ω) :
    s.ZeroError k good := by
  obtain ⟨put,read,ok,cap,free⟩ := h
  exact ⟨fun _ ↦ put,fun _ ↦ read,fun x q ↦ Eventually.of_forall fun _ ↦ ok x q,
    fun x ↦ Eventually.of_forall fun _ ↦ cap x,Eventually.of_forall fun _ ↦ free⟩

theorem value_correct {d : Table Tile} {read : Value.Reader} :
    value.Correct d read ↔ Value.Serves d read := by
  constructor
  · intro h q
    specialize h q
    change Allows value d q (read q) at h
    cases eq : read q <;> rw [eq] at h <;> exact h
  · intro h q
    specialize h q
    cases eq : read q <;> rw [eq] at h <;> exact h

theorem reader_exists (s : Service) (d : Table Tile) : ∃ read, s.Correct d read := by
  cases s with
  | losses => exact ⟨d.losses,fun _ ↦ rfl⟩
  | priced => exact exists_priced_reader d
  | value =>
    obtain ⟨read,h⟩ := Value.exists_value_reader d
    exact ⟨read,value_correct.mpr h⟩

end Service

end CalibrationInformation.Normal
