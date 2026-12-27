module

public import CalibrationInformation.FiniteQueries
public import Mathlib.Data.Fintype.BigOperators
public import Mathlib.InformationTheory.Coding.PrefixFree

/-! A common packet generates common replies. Prefix-free packets of bounded length
can be padded to fixed length while preserving their distinctness. -/

@[expose] public section

namespace CalibrationInformation

variable {Tile Source Packet : Type*} [Fintype Tile] [DecidableEq Tile]

theorem pricedPacket_injective (table : Source → Table Tile) (distinct : Function.Injective table)
    (separated : ∀ x, CountSeparated (table x)) (encode : Source → Packet)
    (reader : Packet → Reader Tile) (correct : ∀ x, Serves (table x) (reader (encode x))) :
    Function.Injective encode := by
  intro x y h
  apply distinct
  exact pricedWitness_identifies (separated x) (separated y) (correct x) (h ▸ correct y)

theorem pricedPacket_card_le [Fintype Source] [Fintype Packet]
    (table : Source → Table Tile) (distinct : Function.Injective table)
    (separated : ∀ x, CountSeparated (table x)) (encode : Source → Packet)
    (reader : Packet → Reader Tile) (correct : ∀ x, Serves (table x) (reader (encode x))) :
    Fintype.card Source ≤ Fintype.card Packet :=
  Fintype.card_le_of_injective encode (pricedPacket_injective table distinct separated encode reader correct)

omit [Fintype Tile] [DecidableEq Tile] in
theorem card_le_of_prefixFree_cap [Fintype Source] (bits : ℕ) (encode : Source → List Bool)
    (inj : Function.Injective encode) (cap : ∀ x, (encode x).length ≤ bits)
    (prefixFree : InformationTheory.IsPrefixFree (Set.range encode)) :
    Fintype.card Source ≤ 2 ^ bits := by
  let pad (x : Source) : List.Vector Bool bits :=
    ⟨encode x ++ List.replicate (bits - (encode x).length) false, by simp [cap x]⟩
  have start (x : Source) : (encode x).IsPrefix (pad x).toList := List.prefix_append _ _
  have hp : Function.Injective pad := by
    intro x y heq
    have hx : (encode x).IsPrefix (pad y).toList := heq ▸ start x
    rcases List.prefix_or_prefix_of_prefix hx (start y) with h | h
    · exact inj (prefixFree _ ⟨x, rfl⟩ _ ⟨y, rfl⟩ h)
    · exact inj (prefixFree _ ⟨y, rfl⟩ _ ⟨x, rfl⟩ h).symm
  simpa using Fintype.card_le_of_injective pad hp

theorem pricedPacket_prefixFree_bound [Fintype Source] (bits : ℕ)
    (table : Source → Table Tile) (distinct : Function.Injective table)
    (separated : ∀ x, CountSeparated (table x)) (encode : Source → List Bool)
    (reader : List Bool → Reader Tile) (correct : ∀ x, Serves (table x) (reader (encode x)))
    (cap : ∀ x, (encode x).length ≤ bits)
    (prefixFree : InformationTheory.IsPrefixFree (Set.range encode)) :
    Fintype.card Source ≤ 2 ^ bits :=
  card_le_of_prefixFree_cap bits encode
    (pricedPacket_injective table distinct separated encode reader correct) cap prefixFree

end CalibrationInformation
