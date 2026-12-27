module

public import CalibrationInformation.Normal.Upper.Library
public import CalibrationInformation.Normal.Upper.Labelled
public import CalibrationInformation.Normal.Upper.Ordered

/-! The labelled and value-only books of the normal-scale bank. Both use
the same physical rectangle laws. The second value book counts the sorted
gain words with repetitions and includes their aligned baselines. -/

@[expose] public section

namespace CalibrationInformation.Normal

open Upper

attribute [local irreducible] Upper.book Upper.wordSet Upper.capacity

theorem books : Nonempty Books := by
  exact ⟨{
    first := book false false
    second := book false true
    ordered := book true true
    coversFirst := book_covers false false
    coversSecond := book_covers false true
    coversSorted := book_covers true true
    labelled := (Nat.mul_le_mul (book_card false false labelled_moments)
      (book_card false true labelled_moments)).trans labelled_capacity
    value := (Nat.mul_le_mul (book_card false false labelled_moments)
      (book_card true true ordered_moments)).trans value_capacity
  }⟩

end CalibrationInformation.Normal
