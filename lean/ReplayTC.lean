module

import FixedGridQuantization.ExactReplay
meta import FixedGridQuantization.ExactReplay
import GaugeFloors.ExactReplay
meta import GaugeFloors.ExactReplay
import GradientSelection.ExactReplay
meta import GradientSelection.ExactReplay

public section

def main : IO Unit := do
  IO.println (String.intercalate "\t" ("C" :: FixedGridQuantization.ExactReplay.fields))
  IO.println (String.intercalate "\t" ("T" :: GradientSelection.ExactReplay.fields))
  IO.println (String.intercalate "\t" ("GF" :: GaugeFloors.ExactReplay.fields))
