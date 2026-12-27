module

public import CalibrationInformation.Value.SortedPairs
public import CalibrationInformation.NormalBankCount
public import Mathlib.Data.Fintype.Perm
public import Mathlib.Data.Set.Finite.Range

/-! Appending the sorting permutation to a value packet recovers the labels.
There are at most n! choices, even if some tile pairs are repeated. -/

@[expose] public section

namespace CalibrationInformation.Value

variable {n : ℕ} {Source Packet : Type*}

theorem packet_card_le [Fintype Source] [Fintype Packet] (table : Source → Table (Fin n))
    (distinct : Function.Injective table) (recover : ∀ x, CountRecovery (table x))
    (encode : Source → Packet) (reader : Packet → Reader)
    (correct : ∀ x, Serves (table x) (reader (encode x))) :
    Fintype.card Source ≤ Fintype.card Packet * Nat.factorial n := by
  let tagged (x : Source) := (encode x, Tuple.sort (table x).change)
  have inj : Function.Injective tagged := by
    intro x y h
    have hcode : encode x = encode y := congrArg Prod.fst h
    have hsort : Tuple.sort (table x).change = Tuple.sort (table y).change := congrArg Prod.snd h
    obtain ⟨base, changes⟩ :=
      identifies_sorted_pairs (recover x) (recover y) (correct x) (hcode ▸ correct y)
    apply distinct
    apply Table.ext base
    funext i
    obtain ⟨k, rfl⟩ := (Tuple.sort (table x).change).surjective i
    simpa only [← hsort] using changes k
  simpa only [Fintype.card_prod, Fintype.card_perm, Fintype.card_fin] using
    Fintype.card_le_of_injective tagged inj

theorem prefixFree_packet_bound [Fintype Source] (bits : ℕ) (table : Source → Table (Fin n))
    (distinct : Function.Injective table) (recover : ∀ x, CountRecovery (table x))
    (encode : Source → List Bool) (reader : List Bool → Reader)
    (correct : ∀ x, Serves (table x) (reader (encode x)))
    (cap : ∀ x, (encode x).length ≤ bits)
    (prefixFree : InformationTheory.IsPrefixFree (Set.range encode)) :
    Fintype.card Source ≤ 2 ^ bits * Nat.factorial n := by
  classical
  let used (x : Source) : Set.range encode := ⟨encode x, x, rfl⟩
  have count := packet_card_le table distinct recover used (fun p ↦ reader p.val) correct
  have lengths (p : Set.range encode) : p.val.length ≤ bits := by
    obtain ⟨x, hx⟩ := p.property
    exact hx ▸ cap x
  have usedPrefixFree : InformationTheory.IsPrefixFree (Set.range (Subtype.val : Set.range encode → List Bool)) := by
    rwa [Subtype.range_val]
  exact count.trans (Nat.mul_le_mul_right _ (card_le_of_prefixFree_cap bits Subtype.val
    Subtype.val_injective lengths usedPrefixFree))

open NormalBankCount

private theorem bits_needed {last bits labels count : ℕ}
    (many : labels * 2 ^ last < count) (cap : count ≤ 2 ^ bits * labels) : last + 1 ≤ bits := by
  by_contra! short
  have hp := Nat.pow_le_pow_right (n := 2) (i := bits) (j := last) (by decide) (Nat.le_of_lt_succ short)
  rw [Nat.mul_comm (2 ^ bits) labels] at cap
  exact many.not_ge (cap.trans (Nat.mul_le_mul_left labels hp))

private theorem capacity_bits (f g : Family) (hf : CoversMean f) (hg : CoversMean g) {bits : ℕ}
    (cap : Fintype.card (f.Input × g.Input) ≤ 2 ^ bits * Nat.factorial 76) : 15559 ≤ bits := by
  have labelled := Nat.mul_le_mul (singleTaskCount_le f hf) (singleTaskCount_le g hg)
  have many : Nat.factorial 76 * 2 ^ 15558 < Fintype.card (f.Input × g.Input) := by
    rw [Fintype.card_prod]
    exact count_comparisons.2.2.1.trans_le (by simpa only [pow_two] using labelled)
  exact bits_needed many cap

private theorem paired_count_recovery (f g : Family)
    (gainBounds : ∀ x, PublicBounds (f.data x).2) (priceBounds : ∀ y, PublicBounds (g.data y).2)
    (x : f.Input × g.Input) : CountRecovery (f.paired g x) :=
  countRecovery_of_publicBounds (by decide) (by decide) _ _ _ _ (gainBounds x.1) (priceBounds x.2)

/-- The aligned sites and the public floor and spread imply the value-only
converse for fixed-length packets. -/
theorem fixed_length_lower (f g : Family) (hf : CoversMean f) (hg : CoversMean g)
    (gainBounds : ∀ x, PublicBounds (f.data x).2) (priceBounds : ∀ y, PublicBounds (g.data y).2)
    (bits : ℕ) (encode : f.Input × g.Input → Fin (2 ^ bits)) (reader : Fin (2 ^ bits) → Reader)
    (correct : ∀ x, Serves (f.paired g x) (reader (encode x))) : 15559 ≤ bits := by
  apply capacity_bits f g hf hg
  simpa only [Fintype.card_fin] using packet_card_le (f.paired g) (f.paired_injective g)
    (paired_count_recovery f g gainBounds priceBounds) encode reader correct

/-- The same converse for the worst-case length of a prefix-free packet. -/
theorem prefix_free_lower (f g : Family) (hf : CoversMean f) (hg : CoversMean g)
    (gainBounds : ∀ x, PublicBounds (f.data x).2) (priceBounds : ∀ y, PublicBounds (g.data y).2)
    (bits : ℕ) (encode : f.Input × g.Input → List Bool) (reader : List Bool → Reader)
    (correct : ∀ x, Serves (f.paired g x) (reader (encode x)))
    (cap : ∀ x, (encode x).length ≤ bits)
    (prefixFree : InformationTheory.IsPrefixFree (Set.range encode)) : 15559 ≤ bits :=
  capacity_bits f g hf hg (prefixFree_packet_bound bits (f.paired g) (f.paired_injective g)
    (paired_count_recovery f g gainBounds priceBounds) encode reader correct cap prefixFree)

end CalibrationInformation.Value
