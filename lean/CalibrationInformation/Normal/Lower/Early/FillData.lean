module

public import CalibrationInformation.Normal.Lower.Early.Products

/-! The nine column stages in physical order. Amplitudes have unit 2⁻²¹,
target sizes have unit 2⁻⁴⁰, and site counts have unit 2⁻⁸⁰. -/

@[expose] public section

namespace CalibrationInformation.Normal.Lower.Early

open Finset

abbrev Stage := Fin 9

def stageCol (s : Stage) : EarlyCol := s.natAdd 4

def driveCount (s : Stage) : ℕ := if s.val = 0 then 32 else 512
def biasCount (s : Stage) : ℕ := if s.val < 3 then 0 else 36
def count (s : Stage) : ℕ := driveCount s + biasCount s

def peakLevel (s : Stage) : ℕ := if s.val < 3 then 255 else if s.val < 8 then 32768 else 131072
def lastLevel (s : Stage) : ℕ := if s.val < 3 then 128 else if s.val < 8 then 1025 else 1281
def gap (s : Stage) : ℕ := if s.val < 8 then 128 else 512

/-- Enumerate zero, the first positive BF16 binade, then the successive binades. -/
def level (i : ℕ) : ℕ :=
  if i = 0 then 0 else (128+(i-1)%128)*2^((i-1)/128)

@[simp] theorem level_zero : level 0 = 0 := rfl
theorem level_last : ∀ s, level (lastLevel s) = peakLevel s := by decide +kernel

private theorem level_limit : ∀ s, lastLevel s ≤ 1281 := by decide +kernel

set_option maxRecDepth 16000 in
set_option maxHeartbeats 3000000 in
private theorem level_table : ∀ (s : Stage) (k : Fin 1282), k.val ≤ lastLevel s →
    level k.val ≤ peakLevel s ∧
    (k.val < lastLevel s → level k.val ≤ level (k.val+1) ∧ level (k.val+1) ≤ level k.val + gap s) ∧
    ∀ t, InCell (scaleClass (earlyCol (stageCol s))) 0 (2*(sign t*(level k.val : ℤ))) := by
  decide +kernel

theorem level_le {s : Stage} {k : ℕ} (hk : k ≤ lastLevel s) : level k ≤ peakLevel s :=
  (level_table s ⟨k, by have := level_limit s; omega⟩ hk).1

theorem level_step {s : Stage} {k : ℕ} (hk : k < lastLevel s) :
    level k ≤ level (k+1) ∧ level (k+1) ≤ level k+gap s :=
  (level_table s ⟨k, by have := level_limit s; omega⟩ hk.le).2.1 hk

theorem level_cell (t : Bool) {s : Stage} {k : ℕ} (hk : k ≤ lastLevel s) :
    InCell (scaleClass (earlyCol (stageCol s))) 0 (2*(sign t*(level k : ℤ))) :=
  (level_table s ⟨k, by have := level_limit s; omega⟩ hk).2.2 t

def regularCap (s : Stage) : ℕ := (491520*driveCount s+53248*biasCount s)*peakLevel s
def specialCap (s : Stage) : ℕ := 528384*driveCount s*peakLevel s

/-- Bound for the magnitude of the initial private product of one repeated row. -/
def initialCap (s : Stage) : ℕ :=
  917504 * (if s.val < 3 then 510 else if s.val < 8 then 2040 else 261120)

def growth (s : Stage) : ℕ := (52*76)*regularCap s^2

/-- The previous sites must span every adjacent loss increment, including
the initial jump from zero to the smallest positive BF16 magnitude. -/
def jump (s : Stage) : ℕ :=
  (52*76)*(2*regularCap s*(491520*gap s)) +
  2*((52*76)*initialCap s)*(491520*gap s) + 2*specialCap s*(528384*gap s)

def sites (n : ℕ) : ℕ := 2^72 + ∑ s : Stage, if s.val < n then growth s else 0

theorem sites_zero : sites 0 = 2^72 := by simp [sites]

theorem sites_succ (s : Stage) : sites (s.val+1) = sites s.val + growth s := by
  have step (q : Stage) : (if q.val < s.val+1 then growth q else 0) =
      (if q.val < s.val then growth q else 0) + (if q = s then growth s else 0) := by
    by_cases he : q = s
    · subst q; simp
    · have hn : q.val ≠ s.val := fun h ↦ he (Fin.ext h)
      split_ifs <;> omega
  simp only [sites, step, sum_add_distrib, sum_ite_eq', mem_univ, ↓reduceIte, add_assoc]

theorem schedule_fits : ∀ s, jump s ≤ sites s.val := by decide +kernel
theorem final_capacity : 1199*(52*76)*2^80 < sites 9 := by decide +kernel

/-- Every low input in columns 4–12 has the filling sign on its own task. -/
private theorem initial_digit : ∀ t s b,
    let x := sign t * ((48*917504+4*786432)*lowInput t (stageCol s) b)
    0 ≤ x ∧ x ≤ 52*(initialCap s : ℤ) := by decide +kernel

theorem initial_bounds (t : Bool) (d : LowDigits) (s : Stage) :
    0 ≤ sign t * initial t d (stageCol s) ∧
      sign t * initial t d (stageCol s) ≤ (52*76)*(initialCap s : ℤ) := by
  rw [initial, mul_sum]
  constructor
  · exact sum_nonneg (fun i _ ↦ (initial_digit t s (d i (lane (stageCol s)))).1)
  · calc
      _ ≤ ∑ _ : Tile, 52*(initialCap s : ℤ) :=
        sum_le_sum (fun i _ ↦ (initial_digit t s (d i (lane (stageCol s)))).2)
      _ = _ := by simp; ring

end CalibrationInformation.Normal.Lower.Early
