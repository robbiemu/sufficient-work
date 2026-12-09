module

public import KVReads.SharedMarks.ChargedWords

/-! Exact word fixtures, including both midpoint parities and the normal boundary. -/

namespace KVReads.SharedMarks.ChargedWords

example : (roundRat (-1 / 2^150)).bits.toNat = 0 := by decide +kernel
example : (roundRat (3 / 2^150)).bits.toNat = 2 := by decide +kernel
example : (roundRat (1 / 2^126 - 1 / 2^150)).bits.toNat = 0x00800000 := by decide +kernel
example : (roundRat (1 + 1 / 2^24)).bits.toNat = 0x3f800000 := by decide +kernel
example : (roundRat (-bfMax)).bits.toNat = 0xff7f0000 := by decide +kernel

end KVReads.SharedMarks.ChargedWords
