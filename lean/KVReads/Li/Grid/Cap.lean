module

public import KVReads.Li.Grid.Threshold

/-! # One outward dyadic cap for all preassigned tests

Round before taking the maximum, so each candidate denominator is bounded
independently of the number of heads. Rounding costs one unit per block. -/

@[expose] public section

namespace KVReads.Li

open Finset
open Halfspace (precision)

abbrev Grid (H : ℕ) := Fin H → Level

namespace Grid

variable {B m H : ℕ}

def Valid (g : Grid H) := ∀ h, (g h).Valid

def ratio (u : ℕ) (l : Level) : ℚ := (u:ℚ) * l.k / l.s

def capNum (v : Summary B H) (g : Grid H) (p : ℕ) (j : Fin B) : ℕ :=
  min (2^p) (univ.sup fun h => ⌈ratio (v.upper j h) (g h) * (2:ℚ)^p⌉₊)

def cap (v : Summary B H) (g : Grid H) (p : ℕ) (j : Fin B) : ℚ :=
  capNum v g p j / (2:ℚ)^p

theorem capNum_le (v : Summary B H) (g : Grid H) (p : ℕ) (j : Fin B) :
    capNum v g p j ≤ 2^p := min_le_left ..

theorem cap_unit (v : Summary B H) (g : Grid H) (p : ℕ) (j : Fin B) :
    cap v g p j ≤ 1 := by
  rw [cap, div_le_one (by positivity)]
  exact_mod_cast capNum_le v g p j

theorem cap_nonneg (v : Summary B H) (g : Grid H) (p : ℕ) (j : Fin B) :
    0 ≤ cap v g p j := by unfold cap; positivity

private theorem cap_cast (v : Summary B H) (g : Grid H) (p : ℕ) (j : Fin B) :
    cap v g p j =
      min 1 ((↑(univ.sup fun h => ⌈ratio (v.upper j h) (g h) * (2:ℚ)^p⌉₊) : ℚ) / 2^p) := by
  rw [cap, capNum, Nat.cast_min, Nat.cast_pow, Nat.cast_ofNat,
    ← min_div_div_right (by positivity), div_self (by positivity)]

theorem cap_dominates (v : Summary B H) (g : Grid H) (p : ℕ) (j : Fin B) (h : Fin H) :
    min 1 (ratio (v.upper j h) (g h)) ≤ cap v g p j := by
  rw [cap_cast]
  apply min_le_min_left
  rw [le_div_iff₀ (by positivity)]
  exact (Nat.le_ceil _).trans (Nat.cast_le.mpr
    (le_sup (f := fun h => ⌈ratio (v.upper j h) (g h) * (2:ℚ)^p⌉₊) (mem_univ h)))

/-- The packed gap routine takes the survival probability rather than the cap. -/
theorem survival_size (v : Summary B H) (g : Grid H) (p : ℕ) (j : Fin B) :
    (1-cap v g p j).num.natAbs ≤ 2^p ∧ (1-cap v g p j).den ≤ 2^p := by
  let c := cap v g p j
  have hc : 0 ≤ 1-c := sub_nonneg.mpr (cap_unit v g p j)
  have hrep : 1-c = Rat.divInt ((2:ℤ)^p - capNum v g p j) (↑(2^p:ℕ)) := by
    rw [Rat.divInt_eq_div]
    push_cast
    rw [sub_div, div_self (by positivity)]
    rfl
  have hd : (1-c).den ≤ 2^p := by
    rw [hrep]
    exact Nat.le_of_dvd (by positivity) (Int.natCast_dvd_natCast.mp (Rat.den_dvd _ _))
  refine ⟨le_trans ?_ hd, hd⟩
  have he : ((1-c).num.natAbs:ℚ) / (1-c).den = 1-c := by
    rw [← Int.cast_natCast, Int.natAbs_of_nonneg (Rat.num_nonneg.mpr hc), Rat.num_div_den]
  have hu : (1-c).num.natAbs ≤ (1-c).den := by
    have h := he.le.trans (sub_le_self 1 (cap_nonneg v g p j))
    rw [div_le_one (by exact_mod_cast (1-c).den_pos)] at h
    exact_mod_cast h
  exact hu

variable {v : Summary B H} {g : Grid H}

theorem cap_pos [NeZero H] (hg : Valid g) (hu : ∀ j h, 0 < v.upper j h) (p : ℕ) (j : Fin B) :
    0 < cap v g p j := by
  have hl := hg 0
  obtain ⟨hs,hk⟩ := hl
  have := hu j 0
  exact lt_of_lt_of_le (by unfold ratio; positivity) (cap_dominates v g p j 0)

theorem cap_sum_step [NeZero H] (v : Summary B H) (g : Grid H) (p : ℕ) (j : Fin B) :
    cap v g p j ≤ 1 / (2:ℚ)^p + ∑ h, ratio (v.upper j h) (g h) := by
  have hnn (h : Fin H) : 0 ≤ ratio (v.upper j h) (g h) := by unfold ratio; positivity
  obtain ⟨h, _, he⟩ := exists_mem_eq_sup univ univ_nonempty
    (fun h => ⌈ratio (v.upper j h) (g h) * (2:ℚ)^p⌉₊)
  rw [cap_cast, he]
  refine (min_le_right ..).trans (le_trans ?_
    (add_le_add_right (single_le_sum (fun i _ => hnn i) (mem_univ h)) _))
  rw [div_le_iff₀ (by positivity), add_mul, div_mul_cancel₀ _ (by positivity), add_comm 1]
  exact (Nat.ceil_lt_add_one (mul_nonneg (hnn h) (by positivity))).le

end Grid
end KVReads.Li
