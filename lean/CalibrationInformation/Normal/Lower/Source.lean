module

public import CalibrationInformation.Normal.Lower.Layout
public import CalibrationInformation.Normal.Lower.Parameters

/-! Sources in the lower construction. All stored inputs use the bank's integer
units of 2⁻²². The signed field levels and prefix lengths below are integers. -/

@[expose] public section

namespace CalibrationInformation.Normal.Lower

open Finset

abbrev EarlyCol := Fin 13
abbrev Lane := Fin 11
abbrev LowDigits := Tile → Lane → Fin 128
abbrev HighFields := Tile → HighCol → Field → ℤ

def earlyCol (j : EarlyCol) : Col := j.castAdd 19
def highCol (j : HighCol) : Col := j.natAdd 13

def join {α : Type*} (lo : EarlyCol → α) (hi : HighCol → α) (c : Col) : α :=
  if h : c.val < 13 then lo ⟨c.val,h⟩ else hi ⟨c.val-13,by omega⟩

@[simp] theorem join_early {α : Type*} (lo : EarlyCol → α) (hi : HighCol → α) (j : EarlyCol) :
    join lo hi (earlyCol j) = lo j := by simp [join, earlyCol, j.isLt]

@[simp] theorem join_high {α : Type*} (lo : EarlyCol → α) (hi : HighCol → α) (j : HighCol) :
    join lo hi (highCol j) = hi j := by simp [join, highCol]

theorem sum_cols {α : Type*} [AddCommMonoid α] (f : Col → α) :
    ∑ c, f c = (∑ j, f (earlyCol j)) + ∑ j, f (highCol j) :=
  Fin.sum_univ_add (a := 13) (b := 19) f

def sign (t : Bool) : ℤ := if t then -1 else 1

@[simp] theorem sign_sq (t : Bool) : sign t ^ 2 = 1 := by cases t <;> decide
@[simp] theorem abs_sign (t : Bool) : |sign t| = 1 := by cases t <;> decide

def lane (j : EarlyCol) : Lane :=
  ⟨if j.val < 4 then j.val/2 else j.val-2, by split_ifs <;> omega⟩

def lowMultiplier (j : EarlyCol) : ℤ :=
  (if j.val = 1 ∨ j.val = 3 then -1 else 1) *
    (if j.val ≤ 10 then 2 else if j.val = 11 then 8 else 1024)

def lowInput (t : Bool) (j : EarlyCol) (d : Fin 128) : ℤ :=
  sign t * lowMultiplier j * (128 + d.val)

def earlyDrive (j : EarlyCol) (k : Fin 18) : ℤ :=
  let c := earlyCol j
  let v := aCodeAt false c (10+k.val)
  if scaleClass c = .paired then (if v = 0 then 0 else aPeak c) else v * aScale c

/-- Common zero-code positions left available in each of the first 13 columns. -/
structure EarlyAdjust where
  bias : EarlyCol → Fin 36 → ℤ
  drive : EarlyCol → Fin 512 → ℤ
  extra : EarlyCol → Fin 16 → ℤ

def earlyZero : EarlyAdjust := ⟨fun _ _ ↦ 0, fun _ _ ↦ 0, fun _ _ ↦ 0⟩

def earlyColumn (t : Bool) (d : LowDigits) (e : EarlyAdjust) (j : EarlyCol) : Column where
  origin := 0
  anchor := aPeak (earlyCol j)
  bias := e.bias j
  low := earlyDrive j
  drive := e.drive j
  extra := e.extra j
  localField i f := if f.val < 2 then lowInput t j (d i (lane j)) else 0

/-- A signed prefix, an input at the weight anchor, and 36 low-letter bias inputs. -/
structure Shared where
  length : ℤ
  anchor : ℤ
  extras : Fin 36 → ℤ

def Shared.Valid (u : Shared) (j : HighCol) : Prop :=
  |u.length| ≤ 512 ∧ |u.anchor| ≤ 256 ∧ (∀ k, |u.extras k| ≤ 256) ∧
    (7 ≤ j.val → u.length = 0) ∧ (3 ≤ j.val → ∀ k, u.extras k = 0)

def prefixUnit (j : HighCol) : ℤ := if j.val < 3 then 262144 else 131072

def prefixInput (u : Shared) (j : HighCol) (k : Fin 512) : ℤ :=
  if k.val < u.length.natAbs then u.length.sign * prefixUnit j else 0

def driveBase (j : HighCol) (k : Fin 512) : ℤ :=
  if k.val < highCount (highCol j) then highCode (highCol j) * 524288 else 0

def highColumn (t : Bool) (f : HighFields) (u : HighCol → Shared) (j : HighCol) : Column where
  origin := sign t * (u j).anchor * 1024
  anchor := aPeak (highCol j)
  bias k := sign t * (if j.val < 3 then (u j).extras k * 1024 else 127*524288)
  low _ := 0
  drive k := driveBase j k + sign t * prefixInput (u j) j k
  extra _ := 0
  localField i k := sign t * f i j k * 1024

def source (t : Bool) (d : LowDigits) (f : HighFields) (u : HighCol → Shared)
    (e : EarlyAdjust) : Batch := pack (join (earlyColumn t d e) (highColumn t f u))

/-- Physical displacement of one high regular row, excluding its four private inputs. -/
def displacement (u : Shared) (j : HighCol) : ℚ :=
  u.length * (if j.val < 3 then 15/256 else 15/512) +
    u.anchor * (7/16384) + (∑ k, ((u.extras k : ℤ) : ℚ)) * (13/524288)

/-- The four private weight sums across the 52 repeated rows in each tile. -/
def fieldWeight (k : Field) : ℕ := if k.val < 2 then 90 else if k.val = 2 then 76 else 91

def privateMean (f : HighFields) (i : Tile) (j : HighCol) : ℚ :=
  (∑ k, (fieldWeight k : ℚ) * (f i j k : ℚ)) / (52*4096)

def lowWord (d : LowDigits) (i : Tile) : ℕ :=
  ∑ l, (d i l).val * 128^l.val

end CalibrationInformation.Normal.Lower
