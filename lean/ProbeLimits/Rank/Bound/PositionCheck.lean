module

public import ProbeLimits.Rank.Bound.Units
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! The positional verifier checks only reachable states. After h maximum-degree
deletions each deleted degree was at least the current cap D, so m+hD ≤ 505.
The induction in Position proves and propagates this invariant. -/

@[expose] public section

namespace ProbeLimits.Rank.Bound

open Finset

namespace Grid

/-- Check both possible halves of the next pivot in a single pass. -/
def checkR (h d : ℕ) (omitted : ℕ → ℕ)
    (prev here graph toLeft toRight hitLeft hitRight : ℕ) : Bool :=
  let limit := min (505-h*d) ((64-h)*d/2)
  (List.range (limit+1)).all fun m ↦
    let z := digit here m
    let w := omitted m
    decide (digit prev m ≤ z) &&
      (if m == 0 then decide (w ≤ z)
       else if d == 0 || m < d || 63 < d + h then true
       else decide (w * digit graph m ≤ z*unit) ||
         (decide (h ≤ 15) &&
          decide (digit toLeft (m-d) * unit + w * hitLeft ≤ z*unit) &&
          decide (digit toRight (m-d) * unit + w * hitRight ≤ z*unit)))

def checkRSlice (hit M : Three) (A B : Data) (i j d : ℕ) :=
  checkR (i+j) d (M i j) (column B (index i j) (d-1)) (column B (index i j) d)
    (column A 7 d) (column B (index (i+1) j) d) (column B (index (j+1) i) d)
    (hit i j d) (hit j i d)

private structure Valid (hit M : Three) (A B : Data) (i j m d : ℕ) : Prop where
  lasts : r B i j m (d-1) ≤ r B i j m d
  start : m = 0 → M i j m ≤ r B i j m d
  step : 1 ≤ d → d ≤ m → d + i + j ≤ 63 →
    M i j m * f A 7 m d ≤ r B i j m d * unit ∨
      ((i+j ≤ 15 ∧ r B (i+1) j (m-d) d * unit + M i j m * hit i j d ≤ r B i j m d * unit) ∧
       r B (j+1) i (m-d) d * unit + M i j m * hit j i d ≤ r B i j m d * unit)

variable {M hit : Three} {A B : Data} {i j m d : ℕ}

private theorem reverse_valid (hsym : M j i m = M i j m) (h : Valid hit M A B i j m d) :
    Valid hit M A B j i m d where
  lasts := by rw [r_comm B j i,r_comm B j i]; exact h.lasts
  start h0 := by rw [hsym,r_comm B j i]; exact h.start h0
  step pd dm size := by
    rw [hsym,r_comm B j i]
    rcases h.step pd dm (by omega) with hg | ⟨⟨hl,h₁⟩,h₂⟩
    · exact .inl hg
    · exact .inr ⟨⟨by omega,h₂⟩,h₁⟩

private theorem slice_valid (hc : checkRSlice hit M A B i j d = true)
    (cost : m+(i+j)*d ≤ 505) (dense : 2*m ≤ (64-i-j)*d) :
    Valid hit M A B i j m d := by
  rw [checkRSlice,checkR,List.all_eq_true] at hc
  rw [Nat.sub_sub] at dense
  have hitStep := hc m (List.mem_range.mpr (by omega))
  simp only [Bool.and_eq_true,decide_eq_true_eq] at hitStep
  refine ⟨hitStep.1,?_,?_⟩
  · intro hz
    subst m
    simpa only [beq_self_eq_true,↓reduceIte,decide_eq_true_eq,r] using hitStep.2
  · intro hd hdm hsz
    have zm : m ≠ 0 := by omega
    have zd : d ≠ 0 := by omega
    have sz : ¬ 63 < d + (i+j) := by omega
    simpa only [beq_iff_eq, Bool.or_eq_true,decide_eq_true_eq,zm,zd,not_lt.mpr hdm,sz,
      or_self,↓reduceIte,Bool.and_eq_true,f,r] using hitStep.2

/-- The table is symmetric in the deletion counts. Rather than check both copies,
reflect the verified pair, including its two distinct hit terms. -/
theorem global_of_check (sym : ∀ i j m, M j i m = M i j m)
    (checks : ∀ i j d, i ≤ j → i+j ≤ 16 → d ≤ 63 → checkRSlice hit M A B i j d = true)
    (root : r B 0 0 505 63 * 10000000000 ≤ 496927925 * unit) :
    GlobalCheck hit M (f A) (r B) := by
  have checked {i j d m : ℕ} (small : i+j ≤ 16) (dc : d ≤ 63)
      (cost : m+(i+j)*d ≤ 505) (dense : 2*m ≤ (64-i-j)*d) : Valid hit M A B i j m d := by
    rcases le_total i j with hij|hji
    · exact slice_valid (checks i j d hij small dc) cost dense
    · apply reverse_valid (sym j i m)
      exact slice_valid (checks j i d hji (by omega) dc) (by rw [add_comm j i]; exact cost)
        (by rw [Nat.sub_sub,add_comm j i,← Nat.sub_sub]; exact dense)
  constructor
  · exact r_comm B
  · intro i j D h hd cost
    apply rate_mono
    exact (checked h hd (m := 0) (by simpa) (by simp)).start rfl
  · intro i j m d D h cost le hd dense
    apply rate_mono
    induction D,le using Nat.le_induction with
    | base => exact le_rfl
    | succ D h₀ ih =>
      have next := checked h hd cost (dense.trans (Nat.mul_le_mul_left _ (by omega)))
      exact (ih (by rw [Nat.mul_succ] at cost; omega) (by omega)).trans next.lasts
  · intro i j m d h cost pd dm room dense
    obtain step|⟨⟨sm,h₁⟩,_⟩ := (checked h (by omega : d ≤ 63) cost dense).step pd dm room
    · exact .inl (rate_product step)
    · exact .inr ⟨sm,rate_child h₁⟩
  · unfold rate
    rw [div_le_div_iff₀ unit_pos (by norm_num)]
    exact_mod_cast root

end Grid

end ProbeLimits.Rank.Bound
