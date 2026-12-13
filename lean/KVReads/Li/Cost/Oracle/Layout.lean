module

public import KVReads.Li.Cost.Oracle.Tariff
public import KVReads.Li.Index.Tariff
public import KVReads.Li.Marks.Tariff

/-!
# Addressed source and working records

The source stays in the index writer's layout. The outer slot is addressed
by block and the inner source record by local row ID. The input and working
arrays below are each bounded separately, with the one-past-end sentinel
included. All bounds are in bits. A wider working record on a later retry
is a transfer allowance, with no change to the published source array.
-/

@[expose] public section

namespace KVReads.Li.Cost.Oracle

open Halfspace.Wire (fixedBits wordBits margin)

variable {B m H b e w : ℕ}

def allowance (B m H b e r : ℕ) := Marks.width m H (tariffBits B m H b e) r

theorem room (B m H b e r : ℕ) :
    Marks.precision m r + 4096 * operandBits B m H b e + 24 ≤ allowance B m H b e r := by
  unfold allowance Marks.precision Marks.width tariffBits
  omega

private theorem extent {n : ℕ} (hn : n ≤ 2^w) :
    n * fixedBits w < 2^(wordBits w - 2) := by
  have hw : w + margin ≤ 2^(w+margin) := Nat.lt_two_pow_self.le
  calc
    _ ≤ 2^w * (1024 * 2^(w+margin)) := Nat.mul_le_mul hn (Nat.mul_le_mul_left 1024 hw)
    _ = 2^(w+(10+(w+margin))) := by rw [pow_add 2 w (10+(w+margin)), pow_add 2 10]; rfl
    _ < _ := Nat.pow_lt_pow_right (by decide) (by unfold wordBits margin; omega)

structure Layout (B m H b w : ℕ) : Prop where
  minimum : 4096*1024 ≤ w
  input : (2*128+16) * wordBits (Index.frame b m) ≤ fixedBits (Index.frame b m)
  aligned : 1024 ∣ fixedBits (Index.frame b m)
  localOffset : m * fixedBits (Index.frame b m) < 2^(wordBits (Index.frame b m) - 2)
  sourceWidth : 514*b+10 ≤ Index.frame b m
  read : fixedBits (Index.frame b m) ≤ fixedBits w
  staging : (2*128+16) * wordBits w ≤ fixedBits w ∧ 1024 ∣ fixedBits w
  dot : 514*b+8 ≤ w
  signed : 2*w+2 ≤ wordBits w
  blocks : B * fixedBits w < 2^(wordBits w - 2)
  tests : H * fixedBits w < 2^(wordBits w - 2)
  rows : (B*m) * fixedBits w < 2^(wordBits w - 2)
  address : ∀ j : Fin B, ∀ i : Fin m, j.val*m + i.val < B*m

theorem layout (B m H b e r : ℕ) : Layout B m H b (allowance B m H b e r) := by
  let w := allowance B m H b e r
  have hw : 4096 * operandBits B m H b e ≤ w := by
    unfold w allowance Marks.width tariffBits
    omega
  obtain ⟨hl,ha,hs,_⟩ := Index.frame_layout b m
  have hf := Index.frame_le b m
  unfold operandBits at hw
  have hframe : Index.frame b m ≤ w := by omega
  have hmin : 4096*1024 ≤ w := (minimum_tariff B m H b e).trans hw
  have hB : B ≤ 2^w := (Nat.lt_size_self B).le.trans (Nat.pow_le_pow_right (by decide) (by omega))
  have hH : H ≤ 2^w := Nat.lt_two_pow_self.le.trans (Nat.pow_le_pow_right (by decide) (by omega))
  have hn : B*m ≤ 2^w :=
    (Nat.lt_size_self _).le.trans (Nat.pow_le_pow_right (by decide) (by omega))
  refine ⟨hmin, hl, ha, Index.source_extent b m, hs, ?_, Halfspace.Wire.fixed_layout le_rfl w,
    show 514*b+8 ≤ w by omega, ?_, extent hB, extent hH, extent hn, ?_⟩
  · exact Nat.mul_le_mul_left 1024 (Nat.add_le_add_right hframe _)
  · unfold wordBits margin
    omega
  · intro j i
    calc
      _ < j.val*m + m := Nat.add_lt_add_left i.isLt _
      _ = (j.val+1)*m := (Nat.succ_mul _ _).symm
      _ ≤ B*m := Nat.mul_le_mul_right _ j.isLt

end KVReads.Li.Cost.Oracle
