module

public import ProbeLimits.Rank.Bound.Marks.Profiles
public meta import ProbeLimits.Rank.Bound.Marks.Arithmetic
public meta import Lean.Elab.Command
import Mathlib.Tactic.IntervalCases

/-! Replay of the position scan. The term elaborators emit only natural-number
and list literals. The kernel checks each checkpoint against the preceding block
of transitions. Splitting the replay limits the reduction cache per equation. -/

namespace ProbeLimits.Rank.Bound.Marks

open Lean Elab Command

private meta instance : ToExpr Coeffs where
  toTypeExpr := mkConst ``Coeffs
  toExpr x := mkAppN (mkConst ``Coeffs.mk) #[mkNatLit x.one,mkNatLit x.two,
    mkNatLit x.three,mkNatLit x.four,mkNatLit x.five,mkNatLit x.six,mkNatLit x.seven]

local elab "scanLiteral% " d:num t:num : term =>
  return toExpr (scan d.getNat (cap d.getNat) t.getNat)

private def advance (d start : ℕ) : ℕ → Layer → Layer
  | 0, xs => xs
  | n+1, xs => step d (start+n) 0 [] (advance d start n xs)

private theorem advance_scan (d c start n : ℕ) :
    scan d c (start+n) = advance d start n (scan d c start) := by
  induction n with
  | zero => rfl
  | succ n ih => rw [Nat.add_succ,scan,advance,ih]

private theorem advance_checked {d c start : ℕ} (n : ℕ) {a b : Layer}
    (old : scan d c start = a) (block : advance d start n a = b) :
    scan d c (start+n) = b := by rw [advance_scan,old,block]

set_option Elab.async false
set_option maxRecDepth 16384
set_option maxHeartbeats 10000000

local elab "replay_profile " d:num " as " result:ident : command => do
  let delta := d.getNat
  let stops := if delta == 0 then [0,10,16,19,21,23,25,26,27,28,29,30,31,32]
    else if delta ≤ 6 then [0,12,18,22,25,27,29,31,32] else [0,16,24,28,32]
  let table t := mkIdent (.mkSimple s!"marksLayer{delta}_{t}")
  let cert t := mkIdent (.mkSimple s!"marksLayer{delta}_{t}_ok")
  let mut previous := 0
  for t in stops do
    let stop := Syntax.mkNumLit (toString t)
    let data := table t
    let checked := cert t
    elabCommand (← `(private noncomputable def $data : Layer := scanLiteral% $d $stop))
    if (← get).messages.hasErrors then return
    if t == 0 then
      elabCommand (← `(private theorem $checked : scan $d (cap $d) $stop = $data := by
        decide +kernel))
    else
      let span := Syntax.mkNumLit (toString (t-previous))
      let old := cert previous
      elabCommand (← `(private theorem $checked : scan $d (cap $d) $stop = $data :=
        advance_checked $span $old (by decide +kernel)))
    if (← get).messages.hasErrors then return
    previous := t
  let last := cert 32
  elabCommand (← `(private theorem $result : profile $d = cachedProfile $d := by
    exact (congrArg (List.map (List.map upperHalf)) $last).trans (by decide +kernel)))

replay_profile 0 as profile0
replay_profile 1 as profile1
replay_profile 2 as profile2
replay_profile 3 as profile3
replay_profile 4 as profile4
replay_profile 5 as profile5
replay_profile 6 as profile6
replay_profile 7 as profile7
replay_profile 8 as profile8
replay_profile 9 as profile9
replay_profile 10 as profile10
replay_profile 11 as profile11
replay_profile 12 as profile12
replay_profile 13 as profile13
replay_profile 14 as profile14
replay_profile 15 as profile15
replay_profile 16 as profile16

public theorem profile_certified {d : ℕ} (h : d ≤ 16) : profile d = cachedProfile d := by
  interval_cases d
  exacts [profile0,profile1,profile2,profile3,profile4,profile5,profile6,profile7,profile8,
    profile9,profile10,profile11,profile12,profile13,profile14,profile15,profile16]

end ProbeLimits.Rank.Bound.Marks
