module

public import CalibrationInformation.Normal.Bank.Intervals
public import CalibrationInformation.Normal.Bank.Reference
public import CalibrationInformation.Normal.Bank.RealLoss
public import CalibrationInformation.Normal.Bank.Products

/-! The two native BF16 batches give the physical table for the fixed
normal-scale bank. First-task improvements lower the first loss, while a
negative /8 minus /7 change on the second task is a positive price. -/

@[expose] public section

namespace CalibrationInformation.Normal

open Finset

def table (x : Raw) : Table Tile :=
  Table.ofGainPrice
    (lossValue (∑ i, tileLoss false false (x false) i))
    (lossValue (∑ i, tileLoss false true (x true) i))
    (fun i ↦ lossValue (gain false (x false) i))
    (fun i ↦ -lossValue (gain true (x true) i))

theorem table_losses (x : Raw) (s : Finset Tile) :
    (table x).losses s = toLex (lossValue (maskLoss true (x true) s),
      lossValue (maskLoss false (x false) s)) := by
  rw [table, Table.ofGainPrice_losses, mask_loss_eq, mask_loss_eq]
  simp only [lossValue, Int.cast_sub, Int.cast_sum, div_eq_mul_inv, sub_mul, sum_mul, sum_neg_distrib]
  simp only [sub_eq_add_neg]

theorem table_physical_losses (x : Raw) (h : ∀ t, Consistent t (x t)) (s : Finset Tile) :
    (table x).losses s = toLex (frobeniusLoss (represented (x true)) s,
      frobeniusLoss (represented (x false)) s) := by
  rw [table_losses, physical_loss true (h true), physical_loss false (h false)]

end CalibrationInformation.Normal
