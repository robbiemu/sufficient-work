module

public import CalibrationInformation.Necessary.Rows

/-! The interface between the spare row and the full bank. Its anchor at the
common zero input is stored separately by the bank. All 84 listed fields must
be realized by the constructor of this specification. -/

@[expose] public section

namespace CalibrationInformation.Necessary

open Finset

structure OffsetRow where
  weight : OffsetSite → ℚ
  input : Offset → Column → OffsetSite → ℚ
  publicCode : Column → OffsetSite → ℤ
  weight_bf : ∀ p, BF16 (weight p)
  input_bf : ∀ v j p, BF16 (input v j p)
  weight_bound : ∀ p, |weight p| ≤ 2 ^ 127
  low_bound : ∀ v (j : Fin 14) p, |input v (.inl j) p| ≤ u
  encoded : ∀ v j p, code 127 (halfValue (inputWord j)) (input v j p) = publicCode j p
  decoded_zero : ∀ v j, (∑ p : OffsetSite, decoded 7 65504 (weight p) * xDecoded j (input v j p)) = 0
  exact_loss : ∀ v, (∑ j : Column, (∑ p : OffsetSite, weight p * input v j p)^2) = offsetLoss v

end CalibrationInformation.Necessary
