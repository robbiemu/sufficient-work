module

public import CalibrationInformation.Normal.Lower.Schedule

/-! The requested free gain is paid by filling fields in order. Only the one
partially filled field can leave a remainder. The two reserved fields and the
11 digits pay it, including when the free fields have all saturated. -/

@[expose] public section

namespace CalibrationInformation.Normal.Lower

open Finset

def usedLevel (o : Order) (x : ℕ) (p : InputField) : Fin 513 :=
  ⟨grant o x p / step p, by
    have hp := (reserve_capacity.2.2 p).1
    have hc : capacity p ≤ 512*step p := by unfold capacity; split <;> omega
    have hg : grant o x p ≤ 512*step p := (min_le_left _ _).trans hc
    exact (Nat.div_lt_iff_lt_mul hp).mpr (by omega)⟩

def sent (o : Order) (x : ℕ) (p : InputField) : ℕ := step p * (usedLevel o x p).val
def rest (o : Order) (x : ℕ) (p : InputField) : ℕ := grant o x p % step p

theorem sent_add_rest (o : Order) (x : ℕ) (p : InputField) :
    sent o x p + rest o x p = grant o x p := Nat.div_add_mod _ _

theorem rest_lt (o : Order) (x : ℕ) (p : InputField) : rest o x p < step p :=
  Nat.mod_lt _ (reserve_capacity.2.2 p).1

theorem outside_exact (o : Order) (x : ℕ) (p : InputField)
    (h : ¬(begins o p ≤ x ∧ x < begins o p + capacity p)) :
    rest o x p = 0 ∧ (sent o x p : ℚ) = midGrant o x p := by
  have hx := sent_add_rest o x p
  by_cases hlo : x < begins o p
  · have hg : grant o x p = 0 := by simp [grant, Nat.sub_eq_zero_of_le hlo.le]
    have hs : sent o x p = 0 := by omega
    simp [hs,midGrant,hlo,rest,hg]
  · have hhi : begins o p + capacity p ≤ x := by omega
    have hg : grant o x p = capacity p := by unfold grant; omega
    have hr : rest o x p = 0 := by simp [rest,hg,capacity]; split <;> simp
    rw [hr,hg,add_zero] at hx
    simp [hr,hx,midGrant,hlo,not_lt.mpr hhi]

theorem sum_sent_rest (o : Order) (x : ℕ) :
    (∑ p, sent o x p) + (∑ p, rest o x p) = min x freeSites := by
  rw [← sum_add_distrib]
  simp_rw [sent_add_rest]
  exact sum_grant o x

theorem rest_sum_lt (o : Order) (x : ℕ) : (∑ p, rest o x p) < reserveSites := by
  by_cases h : ∃ p, begins o p ≤ x ∧ x < begins o p + capacity p
  · obtain ⟨p,hp⟩ := h
    rw [sum_eq_single_of_mem p (mem_univ _)]
    · exact (rest_lt o x p).trans_le (reserve_capacity.2.2 p).2
    · intro q _ hn
      exact (outside_exact _ _ _ (fun hq ↦ hn (inside_unique o hq hp))).1
  · have h0 : ∀ p, rest o x p = 0 := fun p ↦ (outside_exact _ _ _ (fun hp ↦ h ⟨p,hp⟩)).1
    simp only [h0,sum_const_zero]
    decide +kernel

theorem missing_small (o : Order) (x : ℕ) (hx : x < NormalBankCount.privateSites) :
    x- (∑ p, sent o x p) < reserveSites := by
  have hs := sum_sent_rest o x
  by_cases h : x < freeSites
  · have ht := rest_sum_lt o x
    omega
  · have h0 (p : InputField) : rest o x p = 0 :=
      (outside_exact _ _ _ (fun hp ↦ h (hp.2.trans_le (before_end o p)))).1
    simp only [h0,sum_const_zero,add_zero] at hs
    have hc := site_partition
    omega

theorem sent_reserved (o : Order) (x : ℕ) {p : InputField} (h : reserved p = true) :
    sent o x p = 0 := by simp [sent,usedLevel,grant,capacity,h]

structure Assigned (o : Order) (x : ℕ) (v : Selection) : Prop where
  request : v.request = x
  free : ∀ p, reserved p = false → v.level p = usedLevel o x p

theorem allocate (o : Order) (x : ℕ) (hx : x < NormalBankCount.privateSites) :
    ∃ v, Assigned o x v := by
  obtain ⟨k₀,k₁,lo,hr⟩ := fill_reserve (missing_small o x hx)
  let lev (p : InputField) := if p = (0,3) then k₀ else if p = (1,3) then k₁ else usedLevel o x p
  have val (p : InputField) : step p*(lev p).val = sent o x p +
      (if p = (0,3) then step (0,3)*k₀.val else 0) +
      (if p = (1,3) then step (1,3)*k₁.val else 0) := by
    by_cases h₀ : p = (0,3)
    · subst p
      simp [lev,sent_reserved o x (p := (0,3)) (by decide)]
    · by_cases h₁ : p = (1,3)
      · subst p
        simp [lev,sent_reserved o x (p := (1,3)) (by decide)]
      · simp [lev,h₀,h₁,sent]
  refine ⟨⟨lo, lev⟩, ?_, ?_⟩
  · simp only [Selection.request, val, sum_add_distrib]
    simp only [sum_ite_eq',mem_univ,↓reduceIte]
    have hs := sum_sent_rest o x
    omega
  · intro p h
    have unreserved : ∀ q : InputField, reserved q = false → q ≠ (0,3) ∧ q ≠ (1,3) := by
      decide +kernel
    simp [lev, (unreserved p h).1, (unreserved p h).2]

end CalibrationInformation.Normal.Lower
