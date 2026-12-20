module

public import WalshSigns.Research.Direction
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Lift the level choices back to a single direction on the input coordinates.
The theorem assumes the rough-signing interface. It proves the two energy guarantees
for the particular sign vector produced by the recursion, independently of its cost. -/

@[expose] public section
noncomputable section

namespace WalshSigns.CappedEnergy

variable {ι R : Type}

def total [Fintype ι] (x s : ι → ℝ) : ℝ := ∑ i, x i * s i

/-- The right subtree receives the relative sign chosen at this merge. -/
def liftSigns (t s : ι → ℝ) : Bool × ι → ℝ
  | (true, j) => s j
  | (false, j) => t j * s j

theorem lift_sign {t s : ι → ℝ} (ht : ∀ j, IsSign (t j)) (hs : ∀ j, IsSign (s j)) :
    ∀ i, IsSign (liftSigns t s i)
  | (true, j) => hs j
  | (false, j) => (ht j).mul (hs j)

theorem total_lift [Fintype ι] (x : Bool × ι → ℝ) (t s : ι → ℝ) :
    total x (liftSigns t s) = total (merge x t) s := by
  unfold total
  rw [sum_siblings]
  apply Finset.sum_congr rfl
  intro i _
  simp only [liftSigns, merge]
  ring

theorem initial_ready (p : Cap) {D δ : ℝ} {n : ℕ} (hD : D ^ 2 ≤ p.limit)
    (hdepth : 1 + n * (4 / p.η) ≤ D) (hslack : n * δ ≤ 1)
    (x : R → Slots n → ℝ) (hx : ∀ r, energy (x r) ≤ 1) : Ready p D δ n x := by
  have hunit : 1 ≤ D :=
    (le_add_of_nonneg_right
      (mul_nonneg (Nat.cast_nonneg _) (div_nonneg (by linarith) p.pos.le))).trans hdepth
  have hlim : 1 ≤ p.limit := by nlinarith
  intro r
  have hcell (j : Slots n) : x r j ^ 2 ≤ 1 := by
    refine le_trans ?_ (hx r)
    exact Finset.single_le_sum (f := fun i => x r i ^ 2)
      (fun i _ => sq_nonneg _) (Finset.mem_univ j)
  have hb : budget (x r) = 0 := by
    apply Finset.sum_eq_zero
    intro j _
    exact max_eq_left (by nlinarith [hcell j, sq_abs (x r j)])
  have hc : p.charge (x r) ≤ energy (x r) :=
    Finset.sum_le_sum fun j _ => (p.bounds (sq_nonneg _) ((hcell j).trans hlim)).2.2
  exact ⟨by linarith [hx r], by rw [hb, add_zero]; exact hdepth⟩

variable [Fintype R] (p : Cap) (w : R → ℝ) (choose : Signer R)

/-- The direction is common to all constraint rows. -/
def select : (n : ℕ) → (R → Slots n → ℝ) → Slots n → ℝ
  | 0, _ => fun _ => 1
  | n + 1, x =>
    let t := step p w choose n x
    liftSigns t (select n (combine x t))

def Guarantees {n : ℕ} (D : ℝ) (x : R → Slots n → ℝ) (s : Slots n → ℝ) : Prop :=
  (∀ i, IsSign (s i)) ∧ (∀ r, |total (x r) s| ≤ D) ∧
    (∑ r, w r * total (x r) s ^ 2) ≤ weighted w x

private theorem select_ready {D δ : ℝ} {levels : ℕ} (hη : p.η ≤ 1 / 4)
    (hD : D ^ 2 ≤ p.limit) (hδ : 0 ≤ δ) (good : Rough choose p δ levels)
    (n : ℕ) (hn : n ≤ levels) (x : R → Slots n → ℝ) (hx : Ready p D δ n x) :
    Guarantees w D x (select p w choose n x) := by
  induction n with
  | zero =>
    have single (v : Unit → ℝ) : total v (fun _ => 1) = v () := by simp [total]
    have square (v : Unit → ℝ) : energy v = v () ^ 2 := by simp [energy]
    have single' (v : Slots 0 → ℝ) : total v (fun _ => 1) = v (show Slots 0 from ()) := single v
    have square' (v : Slots 0 → ℝ) : energy v = v (show Slots 0 from ()) ^ 2 := square v
    change Guarantees w D x (fun _ => 1)
    refine ⟨fun _ => Or.inl rfl, ?_, ?_⟩
    · intro r
      have hb := (hx r).2
      simp only [Nat.cast_zero, zero_mul, add_zero] at hb
      have h := (abs_le_budget (x r) (show Slots 0 from ())).trans hb
      rw [single']
      exact h
    · apply Finset.sum_le_sum
      intro r _
      rw [single', square']
  | succ n ih =>
    let t := step p w choose n x
    let s := select p w choose n (combine x t)
    obtain ⟨ht, hready, he⟩ := step_spec p w choose hη hD hδ good hn x hx
    obtain ⟨hs, hb, hw⟩ := ih (Nat.le_of_succ_le hn) (combine x t) hready
    change Guarantees w D (n := n + 1) x (liftSigns t s)
    have lift (r : R) : total (x r) (liftSigns t s) = total (combine x t r) s :=
      total_lift (x r) t s
    refine ⟨lift_sign ht hs, fun r => ?_, ?_⟩
    · rw [lift]; exact hb r
    · simp only [lift]
      exact hw.trans he

/-- The direction step of the full-scan algorithm. The constants are stated as
inequalities so the caller can choose a smaller depth after padding. -/
theorem select_spec {D δ : ℝ} {n : ℕ} (hη : p.η ≤ 1 / 4)
    (hD : D ^ 2 ≤ p.limit) (hδ : 0 ≤ δ) (hdepth : 1 + n * (4 / p.η) ≤ D)
    (hslack : n * δ ≤ 1) (good : Rough choose p δ n)
    (x : R → Slots n → ℝ) (hx : ∀ r, energy (x r) ≤ 1) :
    Guarantees w D x (select p w choose n x) :=
  select_ready p w choose hη hD hδ good n le_rfl x
    (initial_ready p hD hdepth hslack x hx)

end WalshSigns.CappedEnergy
