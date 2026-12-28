module

public import CalibrationInformation.Normal.Upper.Planes
public meta import CalibrationInformation.Normal.Upper.Planes
import Mathlib.Tactic.Eval

/-! Group identical public rectangles before evaluating the affine planes.
The lookup rows and multiplicities are proposed directly from the bank and
checked independently on every row/column index. -/

@[expose] public section

namespace CalibrationInformation.Normal.Upper

open Finset

abbrev BoxData := ℤ × ℤ × ℤ × ℤ × ℤ × ℤ

def pack (b : Rectangle) : BoxData := (b.cl,b.ch,b.pl,b.ph,b.seven,b.eight)

def unpack (u : BoxData) : Rectangle :=
  ⟨u.1,u.2.1,u.2.2.1,u.2.2.2.1,u.2.2.2.2.1,u.2.2.2.2.2⟩

def keys (t : Bool) : List BoxData :=
  ((List.finRange 14).flatMap fun r ↦ (List.finRange 32).map fun c ↦ pack (box t r c)).eraseDups

def indexRows (t : Bool) (ks : List BoxData) : List (List ℕ) :=
  (List.finRange 14).map fun r ↦ (List.finRange 32).map fun c ↦ ks.idxOf (pack (box t r c))

def rows (t : Bool) : List (List ℕ) :=
  if t then (eval% indexRows true (keys true)) else (eval% indexRows false (keys false))

def category (t : Bool) (r : Row) (c : Col) : ℕ := (((rows t)[r.val]?.getD [])[c.val]?).getD 0

def weightAt (t : Bool) (k : ℕ) : ℤ :=
  ∑ r, ∑ c, if category t r c = k then multiplicity r else 0

def histogram (t : Bool) : List (ℤ × BoxData) :=
  ((keys t).zipIdx).map fun (b,k) ↦ (weightAt t k, b)

def entries (t : Bool) : List (ℤ × BoxData) :=
  if t then (eval% histogram true) else (eval% histogram false)

abbrev Class (t : Bool) := Fin (entries t).length

def weight (t : Bool) (k : Class t) : ℤ := ((entries t)[k.val]).1

def field (t : Bool) (k : Class t) : Rectangle := unpack ((entries t)[k.val]).2

set_option maxRecDepth 16000 in
set_option maxHeartbeats 8000000 in
theorem key_facts : ∀ t r c, let k := category t r c
    k < (entries t).length ∧ pack (box t r c) = ((entries t)[k]?.getD default).2 := by
  decide +kernel

def group (t : Bool) (r : Row) (c : Col) : Class t := ⟨_,(key_facts t r c).1⟩

private theorem field_eq (t : Bool) (r : Row) (c : Col) : box t r c = field t (group t r c) := by
  have h := (key_facts t r c).2
  simp only [List.getElem?_eq_getElem (key_facts t r c).1, Option.getD_some] at h
  exact congrArg unpack h

set_option maxRecDepth 16000 in
set_option maxHeartbeats 6000000 in
private theorem weights : ∀ t k, weight t k = weightAt t k.val := by decide +kernel

def groupedPlane (upper t : Bool) (i j : ℤ) : ℤ :=
  ∑ k, weight t k * rowLimit upper (field t k) i j

theorem plane_grouped (upper t : Bool) (i j : ℤ) : plane upper t i j = groupedPlane upper t i j := by
  let f (k : Class t) := rowLimit upper (field t k) i j
  have split (r : Row) (c : Col) :
      (∑ k : Class t, (if category t r c = k.val then multiplicity r else 0) * f k) =
        multiplicity r * rowLimit upper (box t r c) i j := by
    have h (k : Class t) : category t r c = k.val ↔ k = group t r c := by
      change (group t r c).val = k.val ↔ _
      rw [Fin.val_inj]
      exact eq_comm
    simp_rw [h,ite_mul,zero_mul]
    simp [f,field_eq]
  unfold groupedPlane
  simp only [weights,weightAt,sum_mul]
  rw [sum_comm]
  apply sum_congr rfl
  intro r _
  rw [sum_comm,mul_sum]
  exact sum_congr rfl fun c _ ↦ (split r c).symm

end CalibrationInformation.Normal.Upper
