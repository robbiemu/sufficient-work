module

public import CalibrationInformation.Normal.Lower.CountPaths
public import CalibrationInformation.Normal.Lower.Paths

/-! Each of the two physical normal-scale banks realizes the corrected
single-task lower count of labelled baselines and all 76 gains. -/

@[expose] public section

namespace CalibrationInformation.Normal

/-- The count uses the unadjusted gain-preserving paths, the early BF16
interval at each path position, and the signed endpoint average over all
labelled words. -/
theorem many (t : Bool) : Many t := by
  obtain ⟨p⟩ := Lower.paths t
  exact Lower.many_of_paths t p

end CalibrationInformation.Normal
