module

public import CalibrationInformation.Normal.Lower.PrivateData

/-! In any order on the free fields, their consecutive intervals cover the
free request range. At a single integer request at most one such interval
contains the request, including its left endpoint. -/

@[expose] public section

namespace CalibrationInformation.Normal.Lower

open Finset

def start {n : ℕ} (len : Fin n → ℕ) (k : ℕ) : ℕ :=
  ∑ j, if j.val < k then len j else 0

@[simp] theorem start_zero {n : ℕ} (len : Fin n → ℕ) : start len 0 = 0 := by simp [start]
@[simp] theorem start_all {n : ℕ} (len : Fin n → ℕ) : start len n = ∑ j, len j := by
  simp [start]

theorem start_succ {n : ℕ} (len : Fin n → ℕ) {k : ℕ} (hk : k < n) :
    start len (k+1) = start len k + len ⟨k,hk⟩ := by
  let q : Fin n := ⟨k,hk⟩
  have parts (j : Fin n) : (if j.val < k+1 then len j else 0) =
      (if j.val < k then len j else 0) + (if j = q then len j else 0) := by
    by_cases h : j = q
    · subst j; simp [q]
    · have hj : j.val ≠ k := fun e ↦ h (Fin.ext e)
      split_ifs <;> omega
  simp_rw [start, parts, sum_add_distrib]
  simp [q]

theorem start_mono {n : ℕ} (len : Fin n → ℕ) : Monotone (start len) := by
  intro i j h
  apply sum_le_sum
  intro k _
  split_ifs <;> omega

theorem start_separate {n : ℕ} (len : Fin n → ℕ) {i j : Fin n} (h : i < j) :
    start len i + len i ≤ start len j := by
  rw [← start_succ len i.isLt]
  exact start_mono len (show i.val+1 ≤ j.val from h)

theorem start_min_sum {n : ℕ} (len : Fin n → ℕ) (x : ℕ) :
    (∑ i, min (len i) (x-start len i)) = min x (∑ i, len i) := by
  let used (i : Fin n) := min (len i) (x-start len i)
  have part (k : ℕ) (h : k ≤ n) : start used k = min x (start len k) := by
    induction k with
    | zero => simp
    | succ k ih =>
      have hk : k < n := by omega
      rw [start_succ _ hk, start_succ _ hk, ih hk.le]
      dsimp only [used]
      omega
  simpa [used] using part n le_rfl

abbrev Order := Fin 76 ≃ InputField

def begins (o : Order) (p : InputField) : ℕ := start (capacity ∘ o) (o.symm p)
def grant (o : Order) (x : ℕ) (p : InputField) : ℕ := min (capacity p) (x-begins o p)

theorem begins_sum (o : Order) (p : InputField) :
    begins o p = ∑ q, if o.symm q < o.symm p then capacity q else 0 := by
  rw [← o.sum_comp]
  simp only [begins, start, Equiv.symm_apply_apply, Function.comp_apply, Fin.lt_def]

theorem sum_grant (o : Order) (x : ℕ) : ∑ p, grant o x p = min x freeSites := by
  unfold freeSites
  rw [← o.sum_comp, ← o.sum_comp capacity]
  simpa [grant,begins] using start_min_sum (capacity ∘ o) x

theorem before_end (o : Order) (p : InputField) : begins o p + capacity p ≤ freeSites := by
  have hp := (o.symm p).isLt
  have hm := start_mono (capacity ∘ o) (show (o.symm p).val+1 ≤ 76 from hp)
  rw [start_succ _ hp, start_all] at hm
  simpa [begins,freeSites,Equiv.sum_comp] using hm

theorem inside_unique (o : Order) {x : ℕ} {p q : InputField}
    (hp : begins o p ≤ x ∧ x < begins o p + capacity p)
    (hq : begins o q ≤ x ∧ x < begins o q + capacity q) : p = q := by
  by_contra hn
  have hne := fun h ↦ hn (o.symm.injective h)
  rcases lt_or_gt_of_ne hne with h|h
  · have h' := start_separate (capacity ∘ o) h
    change begins o p + capacity (o (o.symm p)) ≤ begins o q at h'
    rw [o.apply_symm_apply] at h'
    omega
  · have h' := start_separate (capacity ∘ o) h
    change begins o q + capacity (o (o.symm q)) ≤ begins o p at h'
    rw [o.apply_symm_apply] at h'
    omega

/-- Midpoint of the unit request interval after clipping to this field. -/
def midGrant (o : Order) (x : ℕ) (p : InputField) : ℚ :=
  if x < begins o p then 0
  else if x < begins o p + capacity p then (x-begins o p : ℕ) + 1/2
  else (capacity p : ℚ)

theorem mid_bounds (o : Order) (x : ℕ) (p : InputField) :
    0 ≤ midGrant o x p ∧ midGrant o x p ≤ capacity p := by
  unfold midGrant
  split_ifs
  · simp
  · have hr : x-begins o p+1 ≤ capacity p := by omega
    have hr' : ((x-begins o p : ℕ) : ℚ)+1 ≤ capacity p := by exact_mod_cast hr
    exact ⟨by positivity, by linarith⟩
  · simp

theorem mid_full (o : Order) (x : ℕ) (hx : freeSites ≤ x) (p : InputField) :
    midGrant o x p = capacity p := by
  have h := before_end o p
  simp [midGrant, show ¬x < begins o p by omega, show ¬x < begins o p+capacity p by omega]

end CalibrationInformation.Normal.Lower
