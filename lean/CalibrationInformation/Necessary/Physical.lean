module

public import CalibrationInformation.Necessary.Products
import Mathlib.Tactic.Ring

/-! Reindex the construction to the exact native dimensions and connect its
actual loss table to the packet count. A setup encoder accepts only the two
original activation matrices, as all weights and encoded banks are public. -/

@[expose] public section

namespace CalibrationInformation.Necessary

open Finset

set_option exponentiation.threshold 1200

namespace Sparse

variable {g n k : ℕ}

def coreBase (t : Bool) (c : Core g) : ℚ :=
  ∑ i, tileActiveLoss false t (c.1 i).val (chooseWord c t i)

theorem physical_channel (o : OffsetRow) (hg : 0 < g) :
    (bank o g n).table = channelTable remainder (coreBase false) (coreBase true) := by
  funext x
  let first : Fin g := ⟨0,hg⟩
  have hfirst (i : Fin g) : i.val = 0 ↔ i = first := by
    constructor
    · intro h
      apply Fin.ext
      exact h
    · rintro rfl
      rfl
  have hb (t : Bool) : ∑ i, (bank o g n).tileCost x false t i =
      coreBase t x.1 + offsetLoss (chooseOffset x t) := by
    simp only [tile_cost, sum_add_distrib, coreBase, hfirst]
    simp
  have hf (i : Fin g) : (bank o g n).tileCost x false false i -
      (bank o g n).tileCost x true false i = gain remainder x.1 i := by
    rw [tile_cost, tile_cost, add_sub_add_right_eq_sub, tile_gain]
    rfl
  have hp (i : Fin g) : (bank o g n).tileCost x true true i -
      (bank o g n).tileCost x false true i = price remainder x.1 i := by
    rw [tile_cost, tile_cost, add_sub_add_right_eq_sub, ← neg_sub, tile_gain]
    simp only [chooseWord, ↓reduceIte, price]
    ring
  simp only [Bank.table, channelTable, hb, hf, hp, chooseOffset, Bool.false_eq_true, ↓reduceIte]

def rowIndex : Fin 64 ≃ Row :=
  ((Equiv.sumCongr (finSumFinEquiv : ActiveRow ≃ Fin 53) (Equiv.refl (Fin 11))).trans
    finSumFinEquiv).symm

def columnIndex : Fin 32 ≃ Column := (finSumFinEquiv : Column ≃ Fin 32).symm

noncomputable def siteIndex (hk : 6*g+88 ≤ k) : Fin k ≃ Site g (k-(6*g+88)) :=
  Fintype.equivOfCardEq (by rw [Fintype.card_fin, site_count]; omega)

noncomputable def full (o : OffsetRow) (hk : 6*g+88 ≤ k) : Bank g (Fin 64) (Fin 32) (Fin k) :=
  (bank o g (k-(6*g+88))).reindex rowIndex columnIndex (siteIndex hk)

theorem full_channel (o : OffsetRow) (hg : 0 < g) (hk : 6*g+88 ≤ k) :
    (full o hk).table = channelTable remainder (coreBase false) (coreBase true) := by
  let : Nonempty (Fin k) := ⟨⟨0, by omega⟩⟩
  rw [full, Bank.reindex_table, physical_channel o hg]

end Sparse

variable {g k : ℕ}

abbrev NativeBank (g k : ℕ) := Bank g (Fin 64) (Fin 32) (Fin k)
abbrev Batches (k : ℕ) := Bool → Fin 32 → Fin k → ℚ

/-- Setup sees the original batches. The reader sees the bounded packet and
public data, and must return an admissible answer for every rational budget. -/
def FixedService (b : NativeBank g k) (bits : ℕ) : Prop :=
  ∃ (put : Batches k → Fin (2 ^ bits)) (read : Fin (2 ^ bits) → Reader (Fin g)),
    ∀ x, Serves (b.table x) (read (put (b.input x)))

theorem service_iff (b : NativeBank g k) (hi : Function.Injective b.input) (bits : ℕ) :
    FixedService b bits ↔ FixedReader b.table bits := by
  constructor
  · rintro ⟨put, read, correct⟩
    exact ⟨put ∘ b.input, read, correct⟩
  · rintro ⟨put, read, correct⟩
    refine ⟨put ∘ Function.invFun b.input, read, fun x ↦ ?_⟩
    simpa only [Function.comp_apply, Function.leftInverse_invFun hi x] using correct x

/-- All conclusions of the family construction, including the charged service
operating directly on raw batches, the prefix-free converse, and finite
separating rational budgets. -/
structure ExactFamily (b : NativeBank g k) : Prop where
  finite : b.finiteOperands
  publicFields : b.fixedActivations
  distinct : Function.Injective b.input
  fixed : ∀ bits, FixedService b bits ↔ necessaryBits g ≤ bits
  prefixFree : ∀ (bits : ℕ) (put : Batches k → List Bool) (read : List Bool → Reader (Fin g)),
    (∀ x, Serves (b.table x) (read (put (b.input x)))) →
    (∀ x, (put (b.input x)).length ≤ bits) →
    InformationTheory.IsPrefixFree (Set.range (put ∘ b.input)) → necessaryBits g ≤ bits
  separating : ∃ queries : Finset ℚ, ∀ x y : Source g, x ≠ y → ∃ B ∈ queries, ∀ answer,
    ¬(Admissible (b.table x) B answer ∧ Admissible (b.table y) B answer)

theorem family_of_offset (o : OffsetRow) (hg₀ : 0 < g) (hg : g ≤ 128) (hk : 6*g+88 ≤ k) :
    ExactFamily (Sparse.full o hk) := by
  let : Nonempty (Fin k) := ⟨⟨0, by omega⟩⟩
  have htab := Sparse.full_channel o hg₀ hk
  have hi : Function.Injective (Sparse.full o hk).input :=
    Bank.input_injective_of_table _ (htab ▸ channel_injective _ _ _)
  refine ⟨Bank.reindex_finite _ _ _ _ (Sparse.finite_inputs o hg),
      Bank.reindex_fixed _ _ _ _ (Sparse.fixed_inputs o), hi, ?_, ?_, ?_⟩
  · intro bits
    rw [service_iff _ hi, htab]
    exact channel_fixed_iff hg remainder_bound _ _ _
  · intro bits put read correct cap free
    rw [htab] at correct
    exact channel_prefix_bound hg remainder_bound _ _ bits (put ∘ (Sparse.full o hk).input)
      read correct cap free
  · rw [htab]
    exact channel_finite_queries hg remainder_bound _ _

end CalibrationInformation.Necessary
