module

public import CalibrationInformation.Normal.Upper.Words
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Reflection averages the digit sum in a full cube. On the ordered words,
reverse the positions as well, so the reflection preserves monotonicity. -/

@[expose] public section

noncomputable section

namespace CalibrationInformation.Normal.Upper.Counting

open Finset

variable {top : ℕ} {sorted : Bool} {w : Word top}

theorem full_mem : w ∈ wordSet sorted false top ↔ (sorted = true → Monotone w) := by
  classical
  simp [wordSet]

theorem face_mem : w ∈ wordSet sorted true top ↔
    (sorted = true → Monotone w) ∧ ∃ i, (w i).val = top := by
  classical
  simp [wordSet]

theorem face_sub (sorted : Bool) (top : ℕ) : wordSet sorted true top ⊆ wordSet sorted false top :=
  fun _ hw ↦ full_mem.mpr (face_mem.mp hw).1

def inner (sorted : Bool) (top : ℕ) := wordSet sorted false top \ wordSet sorted true top

theorem inner_mem : w ∈ inner sorted top ↔
    (sorted = true → Monotone w) ∧ ∀ i, (w i).val < top := by
  rw [inner,mem_sdiff,full_mem,face_mem]
  constructor
  · rintro ⟨h,hn⟩
    exact ⟨h,fun i ↦ lt_of_le_of_ne (Nat.lt_succ_iff.mp (w i).isLt) fun he ↦ hn ⟨h,i,he⟩⟩
  · rintro ⟨h,hl⟩
    exact ⟨h,fun ⟨_,i,he⟩ ↦ (hl i).ne he⟩

def flip (w : Word top) : Word top := fun i ↦ (w i.rev).rev

theorem flip_mem (h : w ∈ wordSet sorted false top) : flip w ∈ wordSet sorted false top :=
  full_mem.mpr fun hs _ _ hij ↦ Fin.rev_le_rev.mpr (full_mem.mp h hs (Fin.rev_le_rev.mpr hij))

theorem flip_flip (w : Word top) : flip (flip w) = w := by
  funext i
  simp [flip]

theorem flip_sum (w : Word top) : digitSum w + digitSum (flip w) = 76 * top := by
  have h := Equiv.sum_comp (Fin.revPerm (n := 76)) (fun i ↦ (w i).val)
  unfold digitSum
  rw [← h,← sum_add_distrib]
  have he (i : Tile) : (w (Fin.revPerm i)).val + (flip w i).val = top := by
    change (w i.rev).val + (w i.rev).rev.val = top
    simp only [Fin.val_rev]
    omega
  simp only [he, sum_const,card_univ,Fintype.card_fin,smul_eq_mul]

theorem full_sum (s : Bool) (n : ℕ) :
    2 * (∑ w ∈ wordSet s false n, digitSum w) = 76 * n * (wordSet s false n).card := by
  have h : ∑ w ∈ wordSet s false n, digitSum (flip w) = ∑ w ∈ wordSet s false n, digitSum w := by
    exact sum_bij' (fun w _ ↦ flip w) (fun w _ ↦ flip w)
      (fun _ hw ↦ flip_mem hw) (fun _ hw ↦ flip_mem hw)
      (fun w _ ↦ flip_flip w) (fun w _ ↦ flip_flip w) (fun _ _ ↦ rfl)
  rw [two_mul]
  conv_lhs => rhs; rw [← h]
  rw [← sum_add_distrib]
  simp only [flip_sum,sum_const,smul_eq_mul,mul_comm _ (76*n)]

def includeWord (n : ℕ) : Word n ↪ Word (n+1) where
  toFun v i := (v i).castSucc
  inj' := by
    intro v w h
    exact funext fun i ↦ Fin.ext (congrArg (@Fin.val (n+2)) (congrFun h i))

private theorem inner_empty (s : Bool) (n : ℕ) (hn : n = 0) : inner s n = ∅ := by
  apply eq_empty_iff_forall_notMem.mpr
  intro v hv
  have ht := (inner_mem.mp hv).2 0
  omega

theorem inner_zero (s : Bool) : inner s 0 = ∅ := inner_empty s 0 rfl

theorem inner_succ (s : Bool) (n : ℕ) :
    inner s (n+1) = (wordSet s false n).map (includeWord n) := by
  ext v
  rw [inner_mem,mem_map]
  constructor
  · rintro ⟨hm,h⟩
    exact ⟨fun i ↦ ⟨(v i).val,h i⟩,full_mem.mpr (fun hs _ _ hi ↦ hm hs hi),by ext; rfl⟩
  · rintro ⟨w,hw,rfl⟩
    exact ⟨fun hs _ _ hi ↦ full_mem.mp hw hs hi,fun i ↦ (w i).isLt⟩

theorem inner_sum (s : Bool) (n : ℕ) :
    2 * (∑ w ∈ inner s n, digitSum w) = 76 * (n-1) * (inner s n).card := by
  cases n with
  | zero => simp [inner_zero]
  | succ n =>
    rw [inner_succ,sum_map,card_map,Nat.succ_sub_one]
    exact full_sum s n

theorem partition_count (s : Bool) (n : ℕ) :
    (inner s n).card + (wordSet s true n).card = (wordSet s false n).card :=
  card_sdiff_add_card_eq_card (face_sub s n)

theorem partition_sum (s : Bool) (n : ℕ) :
    76 * (n-1) * (inner s n).card + 2 * (∑ w ∈ wordSet s true n, digitSum w) =
      76 * n * (wordSet s false n).card := by
  rw [← full_sum,← inner_sum,← mul_add]
  exact congrArg (2 * ·) (sum_sdiff (face_sub s n))

end CalibrationInformation.Normal.Upper.Counting
