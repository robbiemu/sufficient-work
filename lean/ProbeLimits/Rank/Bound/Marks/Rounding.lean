module

public import ProbeLimits.Rank.Bound.Marks.Arithmetic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Ring

/-! The integer row calculation bounds the actual, unnormalized product weights.
Outward rounding occurs only after taking the half maxima and the joint maximum. -/

@[expose] public section

namespace ProbeLimits.Rank.Bound.Marks

open Finset

theorem entry_getElem {α : Type*} (d : α) (xs : List α) (k : ℕ) (h : k < xs.length) :
    entry d xs k = xs[k] := by
  induction xs generalizing k with
  | nil => simp at h
  | cons x xs ih =>
    cases k with
    | zero => rfl
    | succ k => exact ih k (by simpa using h)

theorem entry_range_map {α : Type*} (f : ℕ → α) (d : α) {k n : ℕ} (h : k < n) :
    entry d ((List.range n).map f) k = f k := by
  rw [entry_getElem _ _ _ (by simpa using h)]
  simp

theorem fullCoeffs_eq (n : ℕ) : fullCoeffs n = Coeffs.exact (range n) := by
  induction n with
  | zero => simp [fullCoeffs]
  | succ n ih => rw [range_add_one,Coeffs.exact_insert notMem_range_self,fullCoeffs,ih]

theorem denominator_eq : denominator = value (range 32) 7 := by
  unfold denominator
  rw [fullCoeffs_eq]
  rfl

theorem value_le_den {p : Finset ℕ} (hp : p ⊆ range 32) : value p 7 ≤ denominator := by
  rw [denominator_eq]
  exact sum_le_sum_of_subset_of_nonneg (powersetCard_mono hp) (fun _ _ _ ↦ Nat.zero_le _)

theorem denominator_pos : 0 < denominator := by
  rw [denominator_eq]
  apply Nat.cast_pos (α := ℚ) |>.mp
  rw [cast_value]
  apply elem_pos _ (by simp)
  intro t
  apply Nat.cast_pos.mpr
  exact Nat.mul_pos (Nat.pow_pos (by decide)) (Nat.pow_pos (by decide))

theorem ceilRatio_upper (x : ℕ) {d : ℕ} (hd : 0 < d) : x ≤ ceilRatio x d * d := by
  have hc := Nat.div_add_mod (x+d-1) d
  have hr := Nat.mod_lt (x+d-1) hd
  rw [ceilRatio,Nat.mul_comm]
  omega

theorem maxSeven_ge {v : Coeffs} {xs : Front} (hv : v ∈ xs) : v.seven ≤ maxSeven xs := by
  induction xs with
  | nil => contradiction
  | cons x xs ih =>
    exact (List.mem_cons.mp hv).elim
      (fun he ↦ he ▸ le_max_left ..) (fun h ↦ (ih h).trans (le_max_right ..))

@[simp] theorem upperHalf_empty : upperHalf [] = 0 := by
  simp only [upperHalf,maxSeven,Nat.mul_zero,ceilRatio,Nat.zero_add,
    Nat.div_eq_of_lt (show denominator - 1 < denominator from Nat.sub_lt denominator_pos (by decide)),
    Nat.min_zero]

theorem half_bound {p : Finset ℕ} (hp : p ⊆ range 32) {k delta : ℕ}
    (hk : k+p.card = 32) (hcap : k ≤ cap delta) :
    precision * value p 7 ≤
      entry 0 (entry [] (profile delta) k) (score delta p 32) * denominator := by
  obtain ⟨q,hq,hv⟩ := full_scan hp hk hcap
  have hmax : value p 7 ≤ maxSeven (cell (scan delta (cap delta) 32) k (score delta p 32)) :=
    (hv 7 le_rfl).trans (maxSeven_ge hq)
  have ep := entry_map (List.map upperHalf) [] (scan delta (cap delta) 32) k
  have ec := entry_map upperHalf [] (entry [] (scan delta (cap delta) 32) k) (score delta p 32)
  simp only [List.map_nil] at ep
  rw [upperHalf_empty] at ec
  rw [profile,ep,ec]
  rw [upperHalf,Nat.min_def]
  split <;> rename_i e
  · exact Nat.mul_le_mul_left _ (value_le_den hp)
  · exact (Nat.mul_le_mul_left precision hmax).trans (ceilRatio_upper _ denominator_pos)

private theorem entry_max (xs ys : List ℕ) (k : ℕ) :
    entry 0 (maxEntries xs ys) k = max (entry 0 xs k) (entry 0 ys k) := by
  induction xs generalizing ys k with
  | nil => simp [maxEntries,entry]
  | cons x xs ih =>
    cases ys with
    | nil => simp [maxEntries,entry]
    | cons y ys => cases k with
      | zero => rfl
      | succ k => exact ih ys k

theorem convolution_bound (xs ys : List ℕ) (k l : ℕ) :
    entry 0 xs k * entry 0 ys l ≤ entry 0 (convolution xs ys) (k+l) := by
  induction xs generalizing k with
  | nil => simp [entry]
  | cons x xs ih =>
    rw [convolution,entry_max]
    cases k with
    | zero =>
      apply le_trans _ (le_max_left ..)
      rw [entry,Nat.zero_add]
      have he := entry_map (x*·) 0 ys l
      simpa using he.symm.le
    | succ k =>
      apply le_trans _ (le_max_right ..)
      simpa only [Nat.succ_add,entry] using ih k

private theorem head_entry (xs : List ℕ) : xs.headD 0 = entry 0 xs 0 := by cases xs <;> rfl

theorem fromAbove_bound (xs : List ℕ) {k l : ℕ} (h : k ≤ l) :
    entry 0 xs l ≤ entry 0 (fromAbove xs) k := by
  induction xs generalizing k l with
  | nil => rfl
  | cons x xs ih =>
    cases l with
    | zero =>
      obtain rfl := Nat.eq_zero_of_le_zero h
      exact le_max_left ..
    | succ l => cases k with
      | zero =>
        exact (ih (Nat.zero_le l)).trans ((head_entry _).symm ▸ le_max_right ..)
      | succ k => exact ih (by omega)

private theorem entry_le {xs : List ℕ} {a : ℕ} (h : ∀ x ∈ xs, x ≤ a) (i : ℕ) :
    entry 0 xs i ≤ a := by
  induction xs generalizing i with
  | nil => exact Nat.zero_le _
  | cons x xs ih => cases i with
    | zero => exact h x List.mem_cons_self
    | succ i => exact ih (fun y hy ↦ h y (List.mem_cons_of_mem x hy)) i

set_option maxRecDepth 4096 in
private theorem pack_lane (xs : List ℕ) (h : ∀ x ∈ xs, x < 2^128) (k : ℕ) :
    lane (pack xs) k = entry 0 xs k := by
  induction xs generalizing k with
  | nil =>
    change ((0 : ℕ) >>> (128*k)) % (2^128) = 0
    rw [Nat.shiftRight_eq_div_pow,Nat.zero_div,Nat.zero_mod]
  | cons x xs ih =>
    have hx := h x List.mem_cons_self
    cases k with
    | zero =>
      change (x+(pack xs <<< 128)) % (2^128) = x
      rw [Nat.shiftLeft_eq,Nat.add_mul_mod_self_right,Nat.mod_eq_of_lt hx]
    | succ k =>
      have hl : (x+(pack xs <<< 128)) >>> 128 = pack xs := by
        rw [Nat.shiftRight_eq_div_pow,Nat.shiftLeft_eq,Nat.add_mul_div_right _ _ (by decide),
          Nat.div_eq_of_lt hx,Nat.zero_add]
      change ((x+(pack xs <<< 128)) >>> (128*(k+1))) % (2^128) = entry 0 xs k
      rw [show 128*(k+1) = 128 + 128*k by omega,Nat.shiftRight_add,hl]
      exact ih (fun y hy ↦ h y (List.mem_cons_of_mem x hy)) k

@[simp] theorem upperJoint_zero : upperJoint 0 = 0 := by decide +kernel

theorem lookup_buildRow (i j : ℕ) (a b : List ℕ) {m : ℕ} (hm : m ≤ 505) :
    lane (buildRow i j a b) m =
      upperJoint (entry 0 (fromAbove (convolution a b)) (need i j m)) := by
  have hb : ∀ x ∈ (fromAbove (convolution a b)).map upperJoint, x ≤ unit := by
    intro x hx
    obtain ⟨y,_,rfl⟩ := List.mem_map.mp hx
    exact min_le_left ..
  have hsmall : unit < 2^128 := by decide +kernel
  unfold buildRow
  rw [pack_lane _ (fun x hx ↦ ?_),entry_range_map _ _ (by omega)]
  · have he := entry_map upperJoint 0 (fromAbove (convolution a b)) (need i j m)
    simpa only [upperJoint_zero] using he
  · obtain ⟨y,_,rfl⟩ := List.mem_map.mp hx
    exact (entry_le hb _).trans_lt hsmall

private theorem round_joint {x total v : ℕ} (hx : x ≤ total)
    (h : precision^2 * x ≤ v * total) : unit*x ≤ upperJoint v * total := by
  have hscale : precision^2 = unit*2^144 := by decide +kernel
  have hu := Nat.mul_le_mul_right total (ceilRatio_upper v (d := 2^144) (by decide))
  have hc : 2^144 * (unit*x) ≤ 2^144 * (ceilRatio v (2^144)*total) := by
    simpa only [hscale,Nat.mul_assoc,Nat.mul_left_comm,Nat.mul_comm] using h.trans hu
  have hr := Nat.le_of_mul_le_mul_left hc (by decide)
  rw [upperJoint,Nat.min_def]
  split
  · exact Nat.mul_le_mul_left _ hx
  · exact hr

theorem joint_bound {p q : Finset ℕ} (hp : p ⊆ range 32) (hq : q ⊆ range 32)
    {i j m : ℕ} (hi : i+p.card = 32) (hj : j+q.card = 32) (hc : i ≤ cap (j-i))
    (hc' : j ≤ cap 0) (hm : m ≤ 505)
    (eligible : need i j m ≤ score (j-i) p 32 + score 0 q 32) :
    unit * (value p 7 * value q 7) ≤
      lane (buildRow i j (entry [] (profile (j-i)) i) (entry [] (profile 0) j)) m *
        (denominator * denominator) := by
  rw [lookup_buildRow _ _ _ _ hm]
  apply round_joint (Nat.mul_le_mul (value_le_den hp) (value_le_den hq))
  have hl := half_bound hp hi hc
  have hr := half_bound hq hj hc'
  have hh := (convolution_bound (entry [] (profile (j-i)) i) (entry [] (profile 0) j)
    (score (j-i) p 32) (score 0 q 32)).trans (fromAbove_bound _ eligible)
  calc
    _ = (precision * value p 7) * (precision * value q 7) := by ring
    _ ≤ _ := Nat.mul_le_mul hl hr
    _ = _ := by rw [Nat.mul_mul_mul_comm]
    _ ≤ _ := Nat.mul_le_mul_right _ hh

end ProbeLimits.Rank.Bound.Marks
