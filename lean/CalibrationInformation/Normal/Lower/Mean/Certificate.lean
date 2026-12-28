module

public import CalibrationInformation.Normal.Lower.Mean.Partition
public import CalibrationInformation.Normal.Lower.Mean.Moments

/-! Rational comparisons on the fifteen pieces. Each term is multiplied by
its exact number of integer shifts. All absolute values for the private
term are taken after averaging within the piece. -/

@[expose] public section

namespace CalibrationInformation.Normal.Lower.Mean

open Finset

def configuration (p : Piece) (top : Bool) (u : ℚ) : Vector :=
  mix (atCut p top false) (atCut p top true) u

def commonPiece (p : Piece) (top : Bool) : ℚ :=
  quadraticAverage (count p) (atCut p top false) (atCut p top true)

def privatePiece (p : Piece) : ℚ :=
  endpointPrivate (configuration p false (meanFraction (count p)))
    (configuration p true (meanFraction (count p)))

set_option maxHeartbeats 1000000 in
theorem common_certificate : (NormalBankCount.shifts : ℚ)*(7057383/1000) ≤
    ∑ p : Piece, (count p : ℚ)*(commonPiece p true - commonPiece p false) := by decide +kernel

set_option maxHeartbeats 3000000 in
theorem private_certificate : (NormalBankCount.shifts : ℚ)*(251730/1000) ≤
    ∑ p : Piece, (count p : ℚ)*privatePiece p := by decide +kernel

end CalibrationInformation.Normal.Lower.Mean
