module

public import CalibrationInformation.Necessary.Bank
public import Mathlib.Algebra.BigOperators.Fin
public import Mathlib.Logic.Equiv.Fin.Basic

/-! Sparse data for the normal-scale bank in Section 5. Source and decoded
scalars are integers in units of 2⁻²². Products and squared errors therefore
use units of 2⁻⁴⁴ and 2⁻⁸⁸. The row index enumerates the fourteen distinct
row patterns, including the offset pattern used once in the first tile. -/

@[expose] public section

namespace CalibrationInformation.Normal

open Finset

abbrev Tile := Fin 76
abbrev Row := Fin 14
abbrev Col := Fin 32
abbrev Addr := Fin 896
abbrev Common := Fin 584
abbrev Field := Fin 4
abbrev Batch := Col → Addr → ℤ
abbrev Raw := Bool → Batch

def scalar (z : ℤ) : ℚ := z / 2^22
def productValue (z : ℤ) : ℚ := z / 2^44
def lossValue (z : ℤ) : ℚ := z / 2^88

def commonAddr (j : Common) : Addr := ⟨j.val, by omega⟩
def fieldAddr (i : Tile) (f : Field) : Addr := ⟨584 + 4*i.val + f.val, by omega⟩

/-- Signed BF16 values in the activation envelope. The binade index ranges
from zero for exponent −14 to 17 for exponent 3. -/
def magnitude (e : Fin 18) (f : Fin 128) : ℕ := (128 + f.val) * 2^(e.val + 1)

def Allowed (z : ℤ) : Prop :=
  z = 0 ∨ ∃ (e : Fin 18) (f : Fin 128), z.natAbs = magnitude e f

/-- Integer rounding of a nonnegative numerator over a positive scale. -/
def nearest (n d : ℕ) : ℕ :=
  let a := n / d
  let r := n % d
  if 2*r < d then a else if d < 2*r then a+1 else if a%2 = 0 then a else a+1

def codeUnits (cap : ℕ) (s x : ℤ) : ℤ :=
  (if x < 0 then -1 else 1) * (min cap (nearest x.natAbs s.toNat) : ℕ)

/-- The four activation scales have distinct BF16 source peaks. -/
inductive ScaleClass where
  | paired | small | medium | high
  deriving DecidableEq

instance : Fintype ScaleClass :=
  ⟨{.paired, .small, .medium, .high}, fun s ↦ by cases s <;> decide⟩

def scaleClass (c : Col) : ScaleClass :=
  if c.val = 0 ∨ c.val = 2 then .paired
  else if c.val ≤ 6 then .small else if c.val ≤ 11 then .medium else .high

def ScaleClass.scale : ScaleClass → ℤ
  | .paired => 1919
  | .small => 1024
  | .medium => 131072
  | .high => 524288

def ScaleClass.peak : ScaleClass → ℤ
  | .paired => 243712
  | .small => 130048
  | .medium => 16646144
  | .high => 66584576

def aScale (c : Col) : ℤ := (scaleClass c).scale
def aPeak (c : Col) : ℤ := (scaleClass c).peak

def highCount (c : Col) : ℕ :=
  if c.val < 13 then 0 else if c.val = 13 then 2 else if c.val = 14 then 4 else 512

def highCode (c : Col) : ℤ :=
  if c.val < 13 then 0 else if c.val = 13 then 4 else if c.val ≤ 15 then 64
  else if c.val ≤ 19 then 63 else 127

def isBias (p : ℕ) : Bool := (2 ≤ p && p < 10) || (556 ≤ p && p < 584)

/-- Public A8 letters. Address 1 is a zero-weight activation anchor. All
private coordinates and all eight trailing padding coordinates have code zero. -/
def aCodeAt (t : Bool) (c : Col) (p : ℕ) : ℤ :=
  if p = 1 then 127
  else if isBias p then if 16 ≤ c.val then if t then -127 else 127 else 0
  else if c.val < 4 then
    let start := 10 + 4 * (c.val / 2)
    if start ≤ p ∧ p < start+2 then 127
    else if c.val % 2 = 1 ∧ start+2 ≤ p ∧ p < start+4 then 111 else 0
  else if c.val = 4 then if p = 18 ∨ p = 19 then 1 else 0
  else if c.val < 13 then if p = c.val+15 then if c.val < 8 then 1 else 64 else 0
  else if 28 ≤ p ∧ p < 28 + highCount c then highCode c else 0

def aCode (t : Bool) (c : Col) (p : Addr) : ℤ := aCodeAt t c p.val

/-- Scale 2ᵉ in source units for each row, as used in the fine and coarse
drive formulas. The high and offset rows have peak 7/4. -/
def rowUnit (r : Row) : ℤ := if r.val = 2 then 131072 else if r.val < 7 then 8192 else 1048576

def wPeak (r : Row) : ℤ :=
  if r.val < 3 then 33 * rowUnit r / 32 else 7 * rowUnit r

def wScale (seven : Bool) (r : Row) : ℤ :=
  if r.val < 3 then
    if seven then 1207 * rowUnit r / 8192 else 33 * rowUnit r / 256
  else if seven then rowUnit r else 7 * rowUnit r / 8

def offsetWeight (j : ℕ) : ℤ :=
  match j with
  | 0 => 1032 | 1 => -1024 | 2 => -1032 | 3 => 1024
  | 4 => 1024 | 5 => -1024 | 6 => 131072 | 7 => -131072
  | 8 | 10 | 12 | 13 | 14 | 15 => 4194304
  | 9 | 11 => -4194304
  | _ => 0

/-- Common part of each row, on the exact reference addresses. -/
def wCommonAt (r : Row) (p : ℕ) : ℤ :=
  if p = 0 then wPeak r
  else if r.val < 3 then
    let start := 10 + 4*r.val
    let stop := if r.val = 2 then 20 else start+4
    if start ≤ p ∧ p < stop then
      if p % 2 = 0 then rowUnit r / 2 else 17 * rowUnit r / 32
    else 0
  else if r.val < 11 then
    if p = 17+r.val then (if r.val < 6 then 2 else 4) * 15 * rowUnit r / 16 else 0
  else if r.val < 13 then
    if 28 ≤ p ∧ p < 540 then 3932160 else if isBias p then 425984 else 0
  else if 28 ≤ p ∧ p < 540 then if p % 2 = 0 then 4227072 else -4194304
  else if 540 ≤ p ∧ p < 556 then offsetWeight (p-540) else 0

def wCommon (r : Row) (j : Common) : ℤ := wCommonAt r j.val

/-- Four weights on the current tile's private coordinates. -/
def wPrivate (r : Row) (f : Field) : ℤ :=
  if r.val = 0 ∨ r.val = 2 ∨ r.val = 3 then
    if f.val = 0 then 1032 else if f.val = 1 then -1024 else 0
  else if r.val < 11 then
    if f.val ≠ 0 then 0 else if r.val < 8 then 1024 else if r.val = 8 then 131072
    else if r.val = 9 then 4194304 else 1048576
  else if r.val = 11 then (if f.val = 2 then 6 else 7) * 1048576
  else if r.val = 12 then (if f.val < 2 then 6 else if f.val = 2 then 4 else 7) * 1048576
  else 0

def copies (r : Row) : ℕ := if r.val = 11 then 48 else if r.val = 12 then 4 else 1

def rowCopies (i : Tile) (r : Row) : ℕ := if r.val = 13 ∧ i ≠ 0 then 0 else copies r

/-- Dot of the W4 and A8 integer letters. All decoded products of the offset
row vanish by cancellation in adjacent drive pairs. -/
def codeDot (seven : Bool) (r : Row) (c : Col) : ℤ :=
  if r.val < 2 then
    let pair : ℤ := if seven then 7 else 8
    if c.val = 2*r.val then pair*127 else if c.val = 2*r.val+1 then pair*238 else 0
  else if r.val = 2 then if c.val = 4 then if seven then 7 else 8 else 0
  else if r.val < 11 then
    if c.val = r.val+2 then (if r.val < 6 then 2 else 4) * (if c.val < 8 then 1 else 64) else 0
  else if r.val < 13 then 4 * highCount c * highCode c else 0

def q (seven _t : Bool) (r : Row) (c : Col) : ℤ :=
  wScale seven r * aScale c * codeDot seven r c

def commonProduct (x : Batch) (r : Row) (c : Col) : ℤ :=
  ∑ j, wCommon r j * x c (commonAddr j)

def privateProduct (x : Batch) (i : Tile) (r : Row) (c : Col) : ℤ :=
  ∑ f, wPrivate r f * x c (fieldAddr i f)

def target (x : Batch) (i : Tile) (r : Row) (c : Col) : ℤ :=
  commonProduct x r c + privateProduct x i r c

/-- Integer total of actual squared errors for a tile. The inactive spare
rows have both exact and decoded product zero. -/
def tileLoss (seven t : Bool) (x : Batch) (i : Tile) : ℤ :=
  ∑ r, (rowCopies i r : ℤ) * ∑ c, (target x i r c - q seven t r c)^2

def gain (t : Bool) (x : Batch) (i : Tile) : ℤ :=
  tileLoss false t x i - tileLoss true t x i

/-- The full domain uses the actual column encoder, including its maximum. -/
def aWord (c : Col) : Necessary.HalfWord := Necessary.scaleWord 127 (scalar (aPeak c))

def aFields (t : Bool) (c : Col) : Necessary.Encoded Addr := ⟨aWord c, aCode t c⟩

def Consistent (t : Bool) (x : Batch) : Prop :=
  (∀ c p, Allowed (x c p)) ∧
    ∀ c, Necessary.encode 127 127 (fun p ↦ scalar (x c p)) = aFields t c

def InCell (s : ScaleClass) (letter z : ℤ) : Prop :=
  Allowed z ∧ (z.natAbs : ℤ) ≤ s.peak ∧ codeUnits 127 s.scale z = letter

end CalibrationInformation.Normal
