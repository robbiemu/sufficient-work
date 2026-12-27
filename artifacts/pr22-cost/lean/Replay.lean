import LossGate

open LossGate

private def exactPair (p c : Nat) : Bounds := ⟨⟨p,c⟩,⟨p,c⟩⟩
private def pair (x y : Bounds) : Rows := fun _ b => if b then y else x

private def check (name : String) (got want : Reply) : IO Unit := do
  unless got = want do
    throw (IO.userError s!"{name}: got {repr got}, expected {repr want}")
  IO.println s!"{name}: {repr got}"

def main : IO Unit := do
  -- The equal-first-price switch in controls.md. Both choices must survive.
  let tick := (127*73)^2 * 2^514
  let tied := pair (exactPair 0 tick) (exactPair 0 0)
  check "zero budget" (run true tied 1 0 2) (.winner 1 (some 0))
  check "one tick below" (run false tied 1 (tick-1) 2) (.winner 1 none)
  check "at the switch" (run true tied 1 tick 2) (.winner 0 (some 0))

  -- The cheaper lower endpoints alone hide a real competitor at budget 4.
  let overlap := pair ⟨⟨2,1⟩,⟨8,3⟩⟩ ⟨⟨3,2⟩,⟨4,4⟩⟩
  check "optimistic dominance" (run false overlap 1 4 2) .abstain
  check "below both minima" (run false overlap 1 0 2) .infeasible
  let a : Bounds := ⟨⟨3,0⟩,⟨5,7⟩⟩
  let b : Bounds := ⟨⟨5,1⟩,⟨9,4⟩⟩
  check "endpoint tie won" (run false (pair a b) 1 7 2) (.winner 0 none)
  check "endpoint tie lost" (run false (pair b a) 1 7 2) .abstain
  check "upper cost too high" (run false (pair a b) 1 6 2) .abstain

  let priced := pair ⟨⟨4,1⟩,⟨4,5⟩⟩ (exactPair 6 0)
  check "priced uncertain" (run true priced 1 1 2) .abstain
  check "priced confirmed" (run true priced 1 5 2) (.winner 0 (some 4))
  let cheap := Reply.winner 0 (some 4)
  check "frontier uncertain" (confirmPriced priced 1 1 cheap) .abstain
  check "frontier confirmed" (confirmPriced priced 1 5 cheap) cheap
  check "frontier unknown" (confirmPriced priced 1 5 .abstain) .abstain
  let fixed : Rows := fun i b =>
    if i = 1 then exactPair 1 1 else exactPair (if b then 2 else 4) 1
  check "three eliminations" (run true fixed 3 3 1) (.winner 5 (some 5))
  check "priced infeasible" (run true fixed 3 2 1) .infeasible
  check "frontier infeasible" (confirmPriced fixed 3 2 .infeasible) .infeasible

  -- Exactly one set bit is cheapest at B=11. Numeric order selects bit zero.
  let free := pair (exactPair 0 1) (exactPair 1 0)
  check "12 free" (run false free 12 11 4096) (.winner 1 none)
  check "13 free" (run false free 13 11 4096) .abstain
  check "empty product" (run true free 0 0 1) (.winner 0 (some 0))
