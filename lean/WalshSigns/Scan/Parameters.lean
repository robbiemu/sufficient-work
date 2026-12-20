module

public import WalshSigns.Scan.Parameters.Compute
public import WalshSigns.Scan.Outer.Work
import Mathlib.Tactic.Ring

/-! # Instantiation of the outer walk

`valid` discharges all parameter hypotheses of the walk. The power of `L`
in its number of steps and the binary width of each search also bound
the work recorded by the same computation.
-/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan.Parameters

variable {m d : ℕ} (hm : 0 < m) (hd : 0 < d)

include hm hd

theorem T_le : (params m d).T ≤ 2 ^ 199 * L m d ^ 39 := by
  calc
    _ ≤ 128 * L m d * (2 ^ 96 * L m d ^ 19) ^ 2 :=
      Nat.mul_le_mul_left _ (Nat.pow_le_pow_left (K_le hm hd) _)
    _ = _ := by ring

theorem searchCost_le :
    Outer.searchCost ((params m d).Q d * (params m d).C) ≤ 32 * (256 * L m d + 1) :=
  Nat.mul_le_mul_left _ (Nat.add_le_add_right (QC_log2_le hm hd) 1)

theorem localCost_le (choose : Outer.Oracle m d) (u : Outer.Bank m d) :
    (Outer.execute (params m d) choose u).localCost ≤
      2 ^ 199 * L m d ^ 39 * (m * d) * (300 + 4 * (32 * (256 * L m d + 1))) :=
  (Outer.execute_work_le (valid hm hd) hm hd choose u).trans
    (Nat.mul_le_mul (Nat.mul_le_mul_right _ (T_le hm hd))
      (Nat.add_le_add_left (Nat.mul_le_mul_left _ (searchCost_le hm hd)) _))

end WalshSigns.Scan.Parameters
