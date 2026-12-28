module

public import WordBudget.Challenge

@[expose] public section

open Std Lean.Grind

namespace WordBudget

variable {R : Type} [Field R] [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R]

abbrev Table (F : Type) := List (F × Encoding)

def mass {F : Type} [Field F] : Table F → F
  | [] => 0
  | (p,_)::t => p + mass t

def total {F : Type} [Field F] (loss : Encoding → F) : Table F → F
  | [] => 0
  | (p,e)::t => p * loss e + total loss t

/-- Nonnegative probabilities on legal deterministic assignments,
    prior to normalization. -/
def Legal (m : Access) (t : Table R) : Prop :=
  ∀ a ∈ t, 0 ≤ a.1 ∧ a.2.allowed m

private theorem mass_nonneg {m : Access} {t : Table R} (h : Legal m t) : 0 ≤ mass t := by
  induction t with
  | nil => simp [mass]
  | cons a t ih =>
    obtain ⟨p,e⟩ := a
    have hp : 0 ≤ p := (h (p,e) (by simp)).1
    have := ih (fun a ha => h a (by simp [ha]))
    rw [mass]
    grind

private theorem no_mass {m : Access} {t : Table R} (h : Legal m t) (ht : mass t = 0)
    (cost : Encoding → R) : total cost t = 0 := by
  induction t with
  | nil => rfl
  | cons a t ih =>
    obtain ⟨p,e⟩ := a
    have hp : 0 ≤ p := (h (p,e) (by simp)).1
    have hq : Legal m t := fun a ha => h a (by simp [ha])
    have := mass_nonneg hq
    rw [mass] at ht
    rw [total, ih hq (by grind)]
    grind

private theorem average {p q x y : R} (h : 0 < p) (k : 0 < q) :
    p/(p+q)*x + (1-p/(p+q))*(y/q) = (p*x + y)/(p+q) := by
  have hq : q ≠ 0 := by grind
  have hpq : p+q ≠ 0 := by grind
  grind

private theorem normalize (b : Books R) {m : Access} {t : Table R}
    (h : Legal m t) (ht : 0 < mass t) :
    Sums b m (total (firstSum b) t / mass t) (total (secondSum b) t / mass t) := by
  induction t with
  | nil =>
    rw [mass] at ht
    grind
  | cons a t ih =>
    obtain ⟨p,e⟩ := a
    have hp : 0 ≤ p := (h (p,e) (by simp)).1
    have he : e.allowed m := (h (p,e) (by simp)).2
    have hq : Legal m t := fun a ha => h a (by simp [ha])
    have hn := mass_nonneg hq
    rw [mass] at ht
    rw [mass, total, total]
    by_cases hpz : p = 0
    · have left (x : R) : p+x=x := by grind
      have scale (x y : R) : p*x+y=y := by grind
      rw [left, scale, scale]
      exact ih hq (by grind)
    by_cases hqz : mass t = 0
    · rw [no_mass hq hqz, no_mass hq hqz, hqz]
      have scale (x : R) : (p*x + 0)/(p+0) = x := by grind
      rw [scale, scale]
      exact Sums.pure e he
    have a : 0 < p := by grind
    have c : 0 < mass t := by grind
    have positive := Field.IsOrdered.inv_pos_iff.mpr ht
    have lower : 0 < p / (p+mass t) := by
      rw [Field.div_eq_mul_inv]
      exact OrderedRing.mul_pos a positive
    have upper : p / (p+mass t) < 1 := by
      have := OrderedRing.mul_lt_mul_of_pos_right (show p < p+mass t by grind) positive
      rw [Field.mul_inv_cancel (by grind)] at this
      rwa [Field.div_eq_mul_inv]
    rw [← average a c, ← average a c]
    exact Sums.mix _ lower upper (.pure e he) (ih hq c)

theorem from_table (b : Books R) {m : Access} {t : Table R}
    (h : Legal m t) (ht : mass t = 1) :
    Attains m (total (firstSum b) t / 4) (total (secondSum b) t / 4) := by
  have a := normalize b h (by grind)
  have id (x : R) : x / 1 = x := by grind
  rw [ht, id, id] at a
  have scale (x : R) : 4 * (x / 4) = x := by grind
  unfold Attains
  rw [scale, scale]
  exact ⟨b, a⟩

end WordBudget
