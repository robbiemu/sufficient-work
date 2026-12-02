module

public import KVReads.RefineKV.ReadBudget.Fractional
meta import KVReads.RefineKV.ReadBudget.Fractional
public import KVReads.RefineKV.ReadBudget.Prefix
meta import KVReads.RefineKV.ReadBudget.Prefix
public import KVReads.RefineKV.State
meta import KVReads.RefineKV.State
import Mathlib.Tactic
import all Init.Data.List.Sort.Basic

/-! Exact rational replays for the weighted budget floor and a change of rank. -/

@[expose] public section

namespace KVReads.Replay.RefineKV

open KVReads.RefineKV

inductive Page where
  | a | b | c
  deriving DecidableEq

def Page.label : Page → String
  | .a => "A"
  | .b => "B"
  | .c => "C"

/-- A centered page has the same number of rows at each of two opposite logits.
The weight of a positive-logit row is `high`. -/
structure SymmetricPage where
  halfRows : ℕ
  high : ℚ
  valueRatio : ℚ

def SymmetricPage.centroidMass (p : SymmetricPage) : ℚ := 2 * p.halfRows

def SymmetricPage.exactMass (p : SymmetricPage) : ℚ :=
  p.halfRows * (p.high + 1 / p.high)

def SymmetricPage.gain (p : SymmetricPage) : ℚ := p.exactMass - p.centroidMass

def SymmetricPage.margin (p : SymmetricPage) : ℚ :=
  p.centroidMass * ((p.high + 1 / p.high) / 2 - 1)

def SymmetricPage.distortion (p : SymmetricPage) : ℚ :=
  p.centroidMass * p.valueRatio * ((p.high - 1) / (p.high + 1))

def initial (data : Page → SymmetricPage) (pages : List Page) : Totals ℚ :=
  ⟨1 + (pages.map fun p => (data p).centroidMass).sum,
    (pages.map fun p => (data p).margin).sum,
    (pages.map fun p => (data p).distortion).sum⟩

def openPage (t : Totals ℚ) (data : SymmetricPage) : Totals ℚ × ℕ :=
  t.countedUpdate data.centroidMass data.exactMass data.margin data.distortion

def floorWith (t : Totals ℚ) (data : Page → SymmetricPage)
    (saved : (Page → ℚ) → ℚ) : ℚ :=
  (⟨t.mass + saved (fun p => (data p).gain),
    t.margin - saved (fun p => (data p).margin),
    t.distortion - saved (fun p => (data p).distortion)⟩ : Totals ℚ).countedBound.1

def budgetSaved (pages : List Page) (price : Page → ℚ) (budget : ℚ) (w : Page → ℚ) : ℚ :=
  greedyProfit w price (descendingOrder pages fun p => w p / price p) budget

def countSaved (pages : List Page) (k : ℕ) (w : Page → ℚ) : ℚ :=
  (((descendingOrder pages w).take k).map w).sum

def unequalData : Page → SymmetricPage
  | .b => ⟨4, 2, 1⟩
  | _ => ⟨1, 1, 1⟩

def unequalPages : List Page := [.a, .b]

def rowPrice (p : Page) : ℚ := (unequalData p).centroidMass

def unequalFloor : ℚ :=
  floorWith (initial unequalData unequalPages) unequalData (budgetSaved unequalPages rowPrice 2)

def unequalCountFloor : ℚ :=
  floorWith (initial unequalData unequalPages) unequalData (countSaved unequalPages 1)

def unequalUnitFloor : ℚ :=
  floorWith (initial unequalData unequalPages) unequalData (budgetSaved unequalPages (fun _ => 1) 1)

/-- Sort once per coefficient and scan every opening count on the same two pages. -/
def unequalCountScan : List ℚ × ℕ :=
  let coefficients (field : SymmetricPage → ℚ) := unequalPages.map fun p => field (unequalData p)
  countFloorsFromCoefficients (initial unequalData unequalPages) (coefficients SymmetricPage.gain)
    (coefficients SymmetricPage.margin) (coefficients SymmetricPage.distortion)

theorem unequalCountScan_exact : unequalCountScan = ([340 / 429, 0, 0], 3) ∧
    unequalCountScan.1 = (List.range 3).map (fun k =>
      floorWith (initial unequalData unequalPages) unequalData (countSaved unequalPages k)) := by
  norm_num [unequalCountScan, unequalPages, unequalData, initial, SymmetricPage.centroidMass,
    SymmetricPage.exactMass, SymmetricPage.gain, SymmetricPage.margin, SymmetricPage.distortion,
    countFloorsFromCoefficients, countedMergeSort, countedMerge, floorScan, floorWith, countSaved,
    descendingOrder, List.mergeSort, List.MergeSort.Internal.splitInTwo, List.splitAt_eq, List.merge,
    List.range_succ, Totals.countedBound_eq, Totals.bound, Totals.boundWith]

def rankData : Page → SymmetricPage
  | .b => ⟨1, 2, 1⟩
  | _ => ⟨1, 3, 0⟩

def rankPages : List Page := [.a, .b, .c]

def multiplier (t : Totals ℚ) : ℚ := t.rankFactorWith (· + ·) (· / ·)

def rankOrder (t : Totals ℚ) (pages : List Page) : List Page × ℕ :=
  let coefficients := pages.map fun p => ((rankData p).margin, (rankData p).distortion)
  let (scores, ops) := t.countedRankPass coefficients
  ((descendingOrder (pages.zip scores) Prod.snd).map Prod.fst, ops)

theorem unequalPriceCertificates :
    unequalFloor = 173 / 299 ∧ unequalCountFloor = 0 ∧ unequalUnitFloor = 0 ∧
    (1 / 20 : ℚ) < unequalFloor := by
  norm_num [unequalFloor, unequalCountFloor, unequalUnitFloor, floorWith, budgetSaved,
    countSaved, unequalData, unequalPages, rowPrice, initial, SymmetricPage.centroidMass,
    SymmetricPage.exactMass, SymmetricPage.gain, SymmetricPage.margin, SymmetricPage.distortion,
    descendingOrder, List.mergeSort, List.MergeSort.Internal.splitInTwo, List.splitAt_eq, List.merge,
    greedyProfit, Totals.countedBound_eq, Totals.bound, Totals.boundWith]

theorem certificateThresholds :
    let before := initial unequalData unequalPages
    let (shortOpen, shortOps) := openPage before (unequalData .a)
    let (allOpen, allOps) := openPage shortOpen (unequalData .b)
    shortOps = 4 ∧ allOps = 4 ∧ shortOpen.countedBound = (340 / 429, 5) ∧
    allOpen.countedBound = (0, 5) := by
  repeat' apply And.intro
  all_goals decide +kernel

theorem rankFlipCertificates :
    let before := initial rankData rankPages
    let after := (openPage before (rankData .a)).1
    multiplier before = 61 / 42 ∧ rankOrder before rankPages = ([.b, .a, .c], 8) ∧
    rankOrder before [.c, .b, .a] = ([.b, .c, .a], 8) ∧
    multiplier after = 61 / 50 ∧ rankOrder after [.b, .c] = ([.c, .b], 6) := by
  norm_num [rankOrder, multiplier, rankData, rankPages, initial, openPage,
    SymmetricPage.centroidMass, SymmetricPage.exactMass, SymmetricPage.margin,
    SymmetricPage.distortion, Totals.countedUpdate_eq, Totals.update, Totals.updateWith,
    Totals.countedRankPass_eq, Totals.rankPass, Totals.rankScoresWith, Totals.rankFactorWith,
    descendingOrder, List.mergeSort, List.MergeSort.Internal.splitInTwo, List.splitAt_eq, List.merge]

/-- Row weights 1/2 and 2 correspond to logits −log 2 and +log 2. -/
def rowRankData : Page → SymmetricPage
  | .b => ⟨1, 2, 5 / 8⟩
  | _ => ⟨2, 2, 0⟩

/-- Evaluate the scores of B and C in this order, before and after opening A. -/
def rowRankScores : List ℚ × List ℚ :=
  let coefficients := [Page.b, .c].map fun p => ((rowRankData p).margin, (rowRankData p).distortion)
  let before := initial rowRankData rankPages
  let after := (openPage before (rowRankData .a)).1
  (before.rankPass coefficients, after.rankPass coefficients)

theorem rowRankScores_exact : rowRankScores = ([89 / 88, 1], [31 / 32, 1]) := by
  decide +kernel

end KVReads.Replay.RefineKV

end

public section

open KVReads.RefineKV KVReads.Replay.RefineKV

private def showState (label : String) (t : Totals ℚ) (updateOps : ℕ) : String :=
  let (bound, boundOps) := t.countedBound
  s!"{label} Z={t.mass} M={t.margin} D={t.distortion} bound={bound}" ++
    s!" update-ops={updateOps} bound-ops={boundOps}"

private def showOrder (pages : List Page) : String :=
  String.intercalate "," (pages.map Page.label)

def main : IO Unit := do
  let before := initial unequalData unequalPages
  let (shortOpen, shortOps) := openPage before (unequalData .a)
  let (allOpen, allOps) := openPage shortOpen (unequalData .b)
  IO.println (showState "unequal/initial" before 0)
  IO.println (showState "unequal/short-open" shortOpen shortOps)
  IO.println (showState "unequal/all-open" allOpen allOps)
  let saved := budgetSaved unequalPages rowPrice 2
  IO.println (s!"unequal/row-budget gain-saved={saved fun p => (unequalData p).gain}" ++
    s!" margin-saved={saved fun p => (unequalData p).margin}" ++
    s!" distortion-saved={saved fun p => (unequalData p).distortion} floor={unequalFloor}")
  IO.println s!"unequal/count-budget count-floor={unequalCountFloor} unit-price-floor={unequalUnitFloor}"
  let (floors, comparisons) := unequalCountScan
  IO.println (s!"unequal/all-counts floors={String.intercalate "," (floors.map toString)}" ++
    s!" sort-comparisons={comparisons}")
  IO.println (s!"unequal/floor-threshold reject-1/20={decide ((1 / 20 : ℚ) < unequalFloor)}" ++
    s!" reject-equality={decide ((173 / 299 : ℚ) < unequalFloor)}")
  let shortBound := shortOpen.countedBound.1
  IO.println (s!"unequal/certificate-threshold pass-at-340/429={decide (shortBound ≤ 340 / 429)}" ++
    s!" pass-at-1/20={decide (shortBound ≤ 1 / 20)}" ++
    s!" all-exact-pass-at-zero={decide (allOpen.countedBound.1 ≤ 0)}")
  let rankBefore := initial rankData rankPages
  let rankAfter := (openPage rankBefore (rankData .a)).1
  let (beforeOrder, beforeOps) := rankOrder rankBefore rankPages
  let (reversedOrder, reversedOps) := rankOrder rankBefore [.c, .b, .a]
  let (afterOrder, afterOps) := rankOrder rankAfter [.b, .c]
  IO.println s!"rank/initial multiplier={multiplier rankBefore} order={showOrder beforeOrder} rank-ops={beforeOps}"
  IO.println s!"rank/tie-reversed-input order={showOrder reversedOrder} rank-ops={reversedOps}"
  IO.println s!"rank/after-A multiplier={multiplier rankAfter} order={showOrder afterOrder} rank-ops={afterOps}"
  let (rowsBefore, rowsAfter) := rowRankScores
  IO.println (s!"rank/row-scores pages=B,C initial={String.intercalate "," (rowsBefore.map toString)}" ++
    s!" after-A={String.intercalate "," (rowsAfter.map toString)}")
