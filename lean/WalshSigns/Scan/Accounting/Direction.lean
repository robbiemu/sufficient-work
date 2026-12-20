module

public import WalshSigns.Scan.Accounting.Setup
import Mathlib.Tactic.GCongr
import Mathlib.Tactic.Ring

/-! # One factor of the input scale suffices for every direction call

The width charge occurs once in the local passes and once in the area
of a packed query. The number of such queries depends only on the tree
height and the small field.
-/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan.Accounting

open Parameters (L)
open Padding (height)

def degree (l : ℕ) := 4 * (160000*l^5)^2 * (10000*l^4)

def hashWork (l : ℕ) :=
  2*l * ((bins l+1) * 3 * (8 + 2*l * (16*(bins l+1)) + 16))

def localPasses (l : ℕ) :=
  192 + hashWork l + 5 * Blocks.Work.factor l (bins l) (2*l)

def count (l : ℕ) := 2*l * Blocks.Work.levelCalls l (bins l) + 2

def query (l k : ℕ) := 500000*(bits l+1)^2*(k+1)^3*512

def perCall (l : ℕ) := localPasses l + count l * query l (2*degree l)

variable {m d B area : ℕ} (hm : 0 < m) (hd : 0 < d) (hb : m*d ≤ B)

include hm hd hb

private theorem hash_le :
    Hash.buildWork (Setup.q m d) (height d) ≤ B * hashWork (L m d) := by
  obtain ⟨h₀,_,hd'⟩ := scale hm hd hb
  have hw : 2^height d + 1 ≤ B * 3 := by have := Padding.width_le hd; omega
  have hn := Setup.height_le hm hd
  have hq : Setup.q m d ≤ bins (L m d) := Setup.q_le hm hd
  refine (Hash.buildWork_le _ _).trans ?_
  let l := L m d
  refine le_trans (b := 2*l * ((bins l+1) * (B*3) * (8 + 2*l * (16*(bins l+1)) + 16))) ?_ ?_
  · gcongr
  · exact le_of_eq (by change _ = B * hashWork l; unfold hashWork; ring)

private theorem local_le :
    Direction.extra m d + (2*m*d + 2^height d + 1) *
      Blocks.Work.factor (L m d) (Setup.q m d) (height d) ≤ B * localPasses (L m d) := by
  obtain ⟨h₀,_,hd'⟩ := scale hm hd hb
  have hw := Padding.width_le hd
  have hw' : 2*m*2^height d ≤ 4*B := by
    rw [show 4*B = 2*(2*B) by ring]
    exact (Nat.mul_le_mul_left (2*m) hw).trans
      ((le_of_eq (by ring : 2*m*(2*d) = 2*(2*(m*d)))).trans
        (Nat.mul_le_mul_left _ (Nat.mul_le_mul_left _ hb)))
  have hn := Setup.height_le hm hd
  have hq : Setup.q m d ≤ bins (L m d) := Setup.q_le hm hd
  have he : 32 * (2*m*2^height d+d+1) ≤ B*192 := by omega
  have hr : 2*m*d + 2^height d + 1 ≤ B * 5 := by rw [mul_assoc]; omega
  rw [localPasses, mul_add B, mul_add B 192, ← mul_assoc B 5]
  apply Nat.add_le_add (Nat.add_le_add he (hash_le hm hd hb)) (Nat.mul_le_mul hr _)
  unfold Blocks.Work.factor Rough.Work.factor Blocks.Work.levelCalls
  gcongr

omit hm hd hb in
theorem query_le (ha : area ≤ 512*B) (k : ℕ) :
    Evaluate.work m d k area ≤ B * query (L m d) k := by
  unfold Evaluate.work
  refine (Nat.mul_le_mul_left _ ha).trans_eq ?_
  change 500000*(bits (L m d)+1)^2*(k+1)^3*(512*B) = _
  unfold query
  ring

theorem direction_le (ha : area ≤ 512*B) :
    Direction.work m d area ≤ B * perCall (L m d) := by
  have hn := Setup.height_le hm hd
  have hq : Setup.q m d ≤ bins (L m d) := Setup.q_le hm hd
  have hc : Direction.calls m d ≤ count (L m d) := by
    unfold Direction.calls count Blocks.Work.levelCalls
    gcongr
  rw [perCall, mul_add B, mul_left_comm B (count _)]
  exact Nat.add_le_add (local_le hm hd hb) (Nat.mul_le_mul hc (query_le ha _))

end WalshSigns.Scan.Accounting
