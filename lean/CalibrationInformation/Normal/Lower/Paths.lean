module

public import CalibrationInformation.Normal.Lower.Blend
public import CalibrationInformation.Normal.Lower.Early
public import CalibrationInformation.Normal.Lower.EndpointEnergy
public import CalibrationInformation.Normal.Lower.Mean
public import CalibrationInformation.Normal.Lower.PathSpec
public import CalibrationInformation.Normal.Lower.TotalMean

/-! Assemble the physical sources along every fixed-gain path. The common
rounding depends only on the shift and the path position, so every ordinary
label at an endpoint samples the same translated request interval. -/

@[expose] public section

namespace CalibrationInformation.Normal.Lower

open Finset
open scoped BigOperators

structure Course where
  lo : Shift → Vector
  hi : Shift → Vector
  ends : ∀ s, Fits (shiftValue s) (lo s) ∧ Fits (shiftValue s) (hi s) ∧
    ∀ j : HighCol, j.val < 2 → lo s j = 0
  commonMean : (NormalBankCount.shifts : ℚ)*(7057383/1000) ≤ ∑ s, (quadratic (hi s)-quadratic (lo s))
  privateMean : (NormalBankCount.shifts : ℚ)*(251730/1000) ≤ ∑ s, endpointPrivate (lo s) (hi s)
  shared : Shift → Fin 513 → HighCol → Shared
  rounded : ∀ s k, Rounded s (blend (lo s) (hi s) k) (shared s k)

theorem hasCourse : Nonempty Course := by
  obtain ⟨lo,hi,ends,cm,pm⟩ := endpointMean
  choose u hu using fun s k ↦ round_common s _ (blend_fits (ends s).1 (ends s).2.1 k)
  exact ⟨⟨lo,hi,ends,cm,pm,u,hu⟩⟩

noncomputable def Course.order (p : Course) (s : Shift) (k : Fin 513) : Order :=
  if k = 512 then descending (linear (p.hi s)) else
    descending (negative (linear (blend (p.lo s) (p.hi s) k)))

noncomputable def Course.origin (p : Course) (w : Word) (k : Fin 513) : Origin :=
  chosenOrigin w (p.rounded w.1 k) (p.order w.1 k)

theorem Course.gains_at (p : Course) (t : Bool) (w : Word) (k : Fin 513) :
    gain t ((p.origin w k).batch t) = labelledGain t w :=
  funext (draw_gain t w (p.order w.1 k) (p.rounded w.1 k) earlyZero)

theorem Course.interval (p : Course) (t : Bool) (w : Word) (k : Fin 513)
    (n : Fin (1199*(52*76)*2^80+1)) :
    ∃ x, Consistent t x ∧ gain t x = labelledGain t w ∧
      baseline t x = baseline t ((p.origin w k).batch t) + 256*(n.val : ℤ) := by
  let z := p.origin w k
  obtain ⟨e,he,hb⟩ := earlyInterval t z.digits z.fields z.common z.validCommon z.validFields n
  exact ⟨draw t w (p.shared w.1 k) (p.order w.1 k) e,
    draw_consistent t w _ (p.rounded w.1 k) he,
    funext (draw_gain t w _ (p.rounded w.1 k) e),hb⟩

theorem Course.travel (p : Course) (t : Bool) (w : Word) (a b : Fin 513) :
    ((baseline t ((p.origin w b).batch t) - baseline t ((p.origin w a).batch t) : ℤ) : ℚ) =
      ((52*76)*2^88)*(energy t (p.origin w b)-energy t (p.origin w a)) :=
  baseline_energy t _ _ (fun i ↦ congrFun ((p.gains_at t w a).trans (p.gains_at t w b).symm) i)

theorem Course.step (p : Course) (t : Bool) (w : Word) (k : Fin 512) :
    |baseline t ((p.origin w k.succ).batch t) - baseline t ((p.origin w (k.castAdd 1)).batch t)| ≤
      700*(52*76)*2^88 := by
  let x := p.origin w (k.castAdd 1)
  let y := p.origin w k.succ
  have hg : ∀ i, gain t (x.batch t) i = gain t (y.batch t) i :=
    fun i ↦ congrFun ((p.gains_at t w _).trans (p.gains_at t w _).symm) i
  have hd := rounded_step (p.ends w.1).1 (p.ends w.1).2.1 k x y
    (p.rounded w.1 (k.castAdd 1)) (p.rounded w.1 k.succ)
  have hh := energy_jump t x y (p.rounded w.1 _) (p.rounded w.1 _) hg hd
  have result : |((baseline t (y.batch t)-baseline t (x.batch t) : ℤ) : ℚ)| ≤
      700*(52*76)*2^88 := by
    rw [p.travel t w (k.castAdd 1) k.succ,abs_mul,abs_of_pos (by norm_num : (0:ℚ)<(52*76)*2^88)]
    change ((52*76)*2^88)*|energy t y-energy t x| ≤ _
    linarith
  exact_mod_cast result

theorem Course.endpoints (p : Course) (t : Bool) (s : Shift) :
    quadratic (p.hi s) - quadratic (p.lo s) + endpointPrivate (p.lo s) (p.hi s)-27 ≤
      𝔼 q : Shape, (energy t (p.origin (s,q) 512)-energy t (p.origin (s,q) 0)) := by
  have low : Rounded s (p.lo s) (p.shared s 0) := by simpa using p.rounded s 0
  have high : Rounded s (p.hi s) (p.shared s 512) := by simpa using p.rounded s 512
  have e := endpoint_energy_mean t s (p.ends s).1 (p.ends s).2.1 (p.ends s).2.2 low high
  have orderLow : p.order s 0 = descending (negative (linear (p.lo s))) := by
    simp [Course.order, show (0 : Fin 513) ≠ 512 by decide]
  have orderHigh : p.order s 512 = descending (linear (p.hi s)) := by simp [Course.order]
  have atLow (q : Shape) : p.origin (s,q) 0 =
      chosenOrigin (s,q) low (descending (negative (linear (p.lo s)))) := by
    unfold Course.origin
    dsimp only
    rw [orderLow]
    rfl
  have atHigh (q : Shape) : p.origin (s,q) 512 =
      chosenOrigin (s,q) high (descending (linear (p.hi s))) := by
    unfold Course.origin
    dsimp only
    rw [orderHigh]
    rfl
  simp_rw [atLow,atHigh]
  exact e

theorem Course.mean (p : Course) (t : Bool) :
    (Fintype.card Word : ℚ)*(7282*(52*76)*2^88) ≤
      ∑ w, ((baseline t ((p.origin w 512).batch t)-baseline t ((p.origin w 0).batch t) : ℤ) : ℚ) := by
  have h := total_travel (α := Shift) (β := Shape)
    (fun s ↦ quadratic (p.hi s)-quadratic (p.lo s)) (fun s ↦ endpointPrivate (p.lo s) (p.hi s))
    (fun w ↦ energy t (p.origin w 512)-energy t (p.origin w 0))
    (by simpa only [Fintype.card_fin] using p.commonMean)
    (by simpa only [Fintype.card_fin] using p.privateMean) (p.endpoints t)
  simp_rw [p.travel,←mul_sum]
  have reorder (m : ℚ) : m*(7282*(52*76)*2^88) = ((52*76)*2^88)*(m*7282) := by ring
  rw [reorder]
  exact mul_le_mul_of_nonneg_left h (by norm_num)

theorem paths (t : Bool) : Nonempty (Paths t) := by
  obtain ⟨p⟩ := hasCourse
  exact ⟨{
    source := fun w k ↦ (p.origin w k).batch t
    consistent := fun w k ↦ draw_consistent t w (p.order w.1 k) (p.rounded w.1 k) earlyZero_valid
    gains := p.gains_at t
    interval := p.interval t
    adjacent := p.step t
    mean := p.mean t }⟩

end CalibrationInformation.Normal.Lower
