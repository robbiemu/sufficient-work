import RelativeMenu
import Lean.Data.Json

namespace MenuReplay
open Lean LossRectangles RelativeMenu

private def ticks (i : Interval) : List Nat := (List.range (i.hi + 1 - i.lo)).map (i.lo + ·)

private def realizations : {n : Nat} → Ranges n → List (Values n)
  | 0, _ => [()]
  | _ + 1, cells => (realizations cells.1).flatMap fun tail =>
      (ticks (cells.2 false)).flatMap fun a => (ticks (cells.2 true)).map fun b =>
        (tail, fun bit => if bit then b else a)

private def position {n : Nat} (box : Box n) (D j : Nat) (rows : List (Mask n)) (r q : Mask n)
    (worlds : List (World n)) : Json :=
  let pass := cornersPass box rows (D-j) j r q
  let choice := if pass then (cornerChoice box rows (D-j) j r q).map unsigned else none
  let outcomes := worlds.map fun v =>
    let budget := allowance (D-j) j v.cost r q
    ((menuReply (2^n) (D-j) j v r q).map unsigned,
     (lastAffordable rows v.cost budget).map unsigned)
  Json.mkObj [("pass", toJson pass), ("choice", toJson choice), ("outcomes", toJson outcomes)]

def evaluate {n : Nat} (box : Box n) (D : Nat) : Json := Id.run do
  let low := endpoint box false
  let rows := (survivors (2^n) box).mergeSort fun a b =>
    decide (total low.cost a < total low.cost b ∨
      (total low.cost a = total low.cost b ∧ key (2^n) low a ≤ key (2^n) low b))
  if !orderPass (2^n) box rows then return Json.mkObj [("stable", toJson false)]
  let some r := rows.head? | return .null
  let some q := rows.getLast? | return .null
  let worlds := (realizations box.price).flatMap fun p =>
    (realizations box.cost).map fun c => World.mk p c
  return Json.mkObj [("stable", toJson true), ("rows", toJson (rows.map unsigned)),
    ("positions", toJson ((List.range (D+1)).map fun j => position box D j rows r q worlds))]

end MenuReplay
