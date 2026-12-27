module

public import Mathlib.Algebra.BigOperators.Group.Finset.Basic
public import Mathlib.Data.Rat.Cast.Order
public import Mathlib.Data.Fintype.Card
public import Mathlib.Order.Fin.Basic
import Mathlib.Data.Fintype.EquivFin

/-! The 64 rows of the five-parameter, one-exchange fixture at scale one.
Integers encode coordinates multiplied by 1,024 after removing the common loss derivative. -/

@[expose] public section

namespace ProbeLimits.Exchange

open Finset

abbrev Id := Fin 64
abbrev Vec := Fin 5 → ℤ

def yNumerator (id : Id) : ℤ :=
  let i := id.val
  if i < 14 then (i : ℤ) + 1
  else if i = 14 then -105
  else if i = 15 then 256
  else if i = 16 then 512
  else if i = 63 then 1553
  else
    let j : ℕ := (i - 17) / 2 + 1
    if i % 2 = 1 then -(768 + j + 23 : ℤ) else 768 + j

def coords (a b c d e : ℤ) (j : Fin 5) : ℤ :=
  match j.val with
  | 0 => a
  | 1 => b
  | 2 => c
  | 3 => d
  | _ => e

def row (plus : Bool) (id : Id) : Vec :=
  let v := if id = 15 then 0 else 64
  let z := if id = 15 then 128 else 0
  coords 1024 (yNumerator id) (if plus then v + z else v - z) z z

def query : Vec := coords 1024 0 512 0 0

def head (v : Vec) : Vec := fun j ↦ if j.val < 2 then v j else 0

def dot (v w : Vec) : ℤ := ∑ j, v j * w j

/-- The square of the query dot divided by the row's square length. All query dots
are positive and the omitted factor in squared cosine is common to the whole order. -/
def score (q v : Vec) : ℚ := (dot q v : ℚ) ^ 2 / dot v v

def headScore (id : Id) : ℚ := score (head query) (head (row true id))
def fullScore (plus : Bool) (id : Id) : ℚ := score query (row plus id)

theorem observations :
    (∀ i : Id, head (row true i) = head (row false i)) ∧
    (∀ i : Id, dot (row true i) (row true i) = dot (row false i) (row false i)) ∧
    (∀ i : Id, row true i = row false i ↔ i ≠ 15) := by
  decide +kernel

theorem positive_dots : ∀ i : Id,
    0 < dot (head query) (head (row true i)) ∧
    0 < dot query (row true i) ∧ 0 < dot query (row false i) := by decide +kernel

/-- The first 17 IDs are in order. The later positive members of each pair precede the
negative ones when ordered by absolute readout coordinate. -/
def headId (r : Fin 64) : Id :=
  if r.val < 17 then r
  else if h : r.val < 40 then ⟨18 + 2 * (r.val - 17), by omega⟩
  else if h : r.val < 63 then ⟨17 + 2 * (r.val - 40), by omega⟩
  else 63

def fullId (plus : Bool) (r : Fin 64) : Id :=
  if plus then headId r else headId (Equiv.swap (15 : Fin 64) 16 r)

theorem head_strict : StrictAnti fun r ↦ headScore (headId r) := by
  apply Fin.strictAnti_iff_succ_lt.mpr
  decide +kernel

theorem full_strict (plus : Bool) : StrictAnti fun r ↦ fullScore plus (fullId plus r) := by
  apply Fin.strictAnti_iff_succ_lt.mpr
  cases plus <;> decide +kernel

theorem head_enumerates : Function.Bijective headId := by
  have inj : Function.Injective headId := fun _ _ h ↦ head_strict.injective (congrArg headScore h)
  exact ⟨inj, Finite.surjective_of_injective inj⟩

theorem full_enumerates (plus : Bool) : Function.Bijective (fullId plus) := by
  have inj : Function.Injective (fullId plus) := fun _ _ h ↦
    (full_strict plus).injective (congrArg (fullScore plus) h)
  exact ⟨inj, Finite.surjective_of_injective inj⟩

def top (order : Fin 64 → Id) : Finset Id :=
  ((univ : Finset (Fin 64)).filter (fun r ↦ r.val < 16)).image order

theorem exchanged_top :
    top (fullId true) = top headId ∧
    top (fullId false) = insert 16 ((top headId).erase 15) ∧
    ((top (fullId false)) ∩ top headId).card = 15 := by decide +kernel

end ProbeLimits.Exchange
