module

public import KVReads.SharedMarks.ChargedExpCost

/-! Exact rational and irrational-score cases, including outward rounding on a
grid point. All concrete checks use the kernel evaluator. -/

namespace KVReads.SharedMarks.ChargedExp

example : enclosure ⟨0,0⟩ 1 1 8 = ⟨2046,2050,11⟩ := by decide +kernel
example : enclosure ⟨1,0⟩ 1 2 8 = ⟨5564,5569,11⟩ := by decide +kernel
example : enclosureRun ⟨-1,0⟩ 2 2 12 = (⟨16154,16159,15⟩, 10853490) := by decide +kernel

end KVReads.SharedMarks.ChargedExp
