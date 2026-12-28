module

public import ProbeLimits.Rank.Bound.Marks.Rows
public import ProbeLimits.Rank.Bound.Marks.Profiles
public meta import ProbeLimits.Rank.Bound.Marks.Arithmetic
public meta import Lean.Elab.Command
import Mathlib.Tactic.IntervalCases

/-! Replay the max-product convolution in blocks. Its final packed value is
checked against the literal used by the global recursion. -/

namespace ProbeLimits.Rank.Bound.Marks

open Lean Elab Command

private noncomputable def smallSide (i j : ℕ) := entry [] (cachedProfile (j-i)) i
private noncomputable def largeSide (j : ℕ) := entry [] (cachedProfile 0) j

private def blockProduct : List ℕ → List ℕ → List ℕ → List ℕ
  | [], _, tail => tail
  | x::xs, ys, tail => maxEntries (ys.map (x*·)) (0::blockProduct xs ys tail)

private theorem product_cut (xs ys : List ℕ) (n : ℕ) :
    convolution xs ys = blockProduct (xs.take n) ys (convolution (xs.drop n) ys) := by
  induction xs generalizing n with
  | nil => simp [convolution,blockProduct]
  | cons x xs ih => cases n with
    | zero => rfl
    | succ n => simp only [List.take_succ_cons,List.drop_succ_cons,convolution,blockProduct,← ih]

private theorem cut_checked {xs ys tail result : List ℕ} (start n : ℕ)
    (old : convolution (xs.drop (start+n)) ys = tail)
    (check : blockProduct ((xs.drop start).take n) ys tail = result) :
    convolution (xs.drop start) ys = result := by
  rw [product_cut _ _ n,List.drop_drop,old,check]

private def PairOK (i j : ℕ) :=
  packedRow i j = buildRow i j (smallSide i j) (largeSide j)

private theorem pair_checked {i j : ℕ} {scores : List ℕ}
    (h : convolution (smallSide i j) (largeSide j) = scores)
    (e : pack ((List.range 506).map fun m ↦
      entry 0 ((fromAbove scores).map upperJoint) (need i j m)) = packedRow i j) :
    PairOK i j := by
  unfold PairOK buildRow
  rw [h,e]

local elab "suffixLiteral% " i:num j:num k:num : term => do
  let a := entry [] (entry [] profiles (j.getNat-i.getNat)) i.getNat
  let b := entry [] (entry [] profiles 0) j.getNat
  return toExpr (convolution (a.drop k.getNat) b)

set_option Elab.async false
set_option maxRecDepth 16384
set_option maxHeartbeats 10000000

local elab "replay_position_rows" : command => do
  let mut proofs : Array Ident := #[]
  for i in [0:9] do
    for delta in [0:17-2*i] do
      let j := i+delta
      let a := entry [] (entry [] profiles delta) i
      let name (s : String) := mkIdent (.mkSimple s!"marksPair{i}_{j}_{s}")
      let cert (s : Nat) := name s!"suffix{s}_ok"
      let num (v : Nat) := Syntax.mkNumLit (toString v)
      let ni := num i
      let nj := num j
      let mut k := a.length
      let fin := num k
      let last := cert k
      elabCommand (← `(private theorem $last :
        convolution ((smallSide $ni $nj).drop $fin) (largeSide $nj) = [] := by decide +kernel))
      if (← get).messages.hasErrors then return
      while k > 0 do
        let start := k-12
        let ns := num start
        let width := num (k-start)
        let data := name s!"suffix{start}"
        let proof := cert start
        let old := cert k
        elabCommand (← `(private noncomputable def $data : List ℕ := suffixLiteral% $ni $nj $ns))
        if (← get).messages.hasErrors then return
        elabCommand (← `(private theorem $proof :
          convolution ((smallSide $ni $nj).drop $ns) (largeSide $nj) = $data :=
          cut_checked $ns $width $old (by decide +kernel)))
        if (← get).messages.hasErrors then return
        k := start
      let first := cert 0
      let result := name "checked"
      elabCommand (← `(private theorem $result : PairOK $ni $nj :=
        pair_checked $first (by decide +kernel)))
      if (← get).messages.hasErrors then return
      proofs := proofs.push result
  let args ← proofs.mapM fun p ↦ `(Parser.Tactic.SolveByElim.arg| $p:term)
  let final := mkIdent `rows_checked
  elabCommand (← `(private theorem $final {i j : ℕ} (sorted : i ≤ j) (small : i+j ≤ 16) :
      PairOK i j := by
    have hi : i ≤ 8 := by omega
    have hj : j ≤ 16 := by omega
    interval_cases i <;> interval_cases j <;> first | omega | solve_by_elim only [$args,*]))

attribute [local irreducible] PairOK
replay_position_rows

public theorem packedRow_cached {i j : ℕ} (sorted : i ≤ j) (small : i+j ≤ 16) :
    packedRow i j = buildRow i j (entry [] (cachedProfile (j-i)) i) (entry [] (cachedProfile 0) j) := by
  simpa only [PairOK,smallSide,largeSide] using rows_checked sorted small

end ProbeLimits.Rank.Bound.Marks
