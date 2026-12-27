module

public import ProbeLimits.RankedPanels
public import ProbeLimits.SplitLaw
import Mathlib.Tactic.NormNum

/-! All feasible splits at the two losing caps, and the two winning clean-sample rules. -/

@[expose] public section

namespace ProbeLimits

open Finset

/-- Enumerate exactly the feasible insider counts at cap `b` on a 16 + 48 panel. -/
abbrev Split (b : ℕ) := Fin (min b 16 + 1 - (b - 48))

def insiderCount {b : ℕ} (j : Split b) : ℕ := (b - 48) + j.val

def outsiderCount {b : ℕ} (j : Split b) : ℕ := b - insiderCount j

theorem split_feasible {b : ℕ} (j : Split b) :
    insiderCount j ≤ 16 ∧ outsiderCount j ≤ 48 ∧ insiderCount j + outsiderCount j = b := by
  have h := j.isLt
  unfold outsiderCount insiderCount
  omega

theorem split_complete {b s t : ℕ} (hs : s ≤ 16) (ht : t ≤ 48) (hb : s + t = b) :
    ∃ j : Split b, insiderCount j = s ∧ outsiderCount j = t := by
  refine ⟨⟨s - (b - 48), by omega⟩, ?_⟩
  unfold outsiderCount insiderCount
  dsimp
  omega

def x {b : ℕ} (r : ℕ) (s : Split b) : ℚ := miss 16 (insiderCount s) r

def y {b : ℕ} (r : ℕ) (s : Split b) : ℚ := miss 48 (outsiderCount s) r

theorem split_counts :
    Fintype.card (Split 30) = 17 ∧ insiderCount (0 : Split 30) = 0 ∧
    insiderCount (16 : Split 30) = 16 ∧ Fintype.card (Split 61) = 4 ∧
    insiderCount (⟨0, by decide⟩ : Split 61) = 13 ∧ insiderCount (⟨3, by decide⟩ : Split 61) = 16 := by decide

theorem recall_split_sums : ∀ s : Split 30, (1127 / 21996 : ℚ) ≤ x 5 s + y 5 s := by
  simp only [x, y, miss, Nat.choose_eq_fast_choose]
  decide +kernel

theorem recall_minimum_attained : x 5 (8 : Split 30) + y 5 (8 : Split 30) = 1127 / 21996 := by
  simp only [x, y, miss, Nat.choose_eq_fast_choose]
  decide +kernel

theorem exact_split_maxima : ∀ s : Split 61, (1 / 16 : ℚ) ≤ max (x 1 s) (y 1 s) := by
  simp only [x, y, miss, Nat.choose_eq_fast_choose]
  decide +kernel

theorem exact_minimum_attained :
    x 1 (⟨3, by decide⟩ : Split 61) + y 1 (⟨3, by decide⟩ : Split 61) = 1 / 16 ∧
    max (x 1 (⟨3, by decide⟩ : Split 61)) (y 1 (⟨3, by decide⟩ : Split 61)) = 1 / 16 := by
  simp only [x, y, miss, Nat.choose_eq_fast_choose]
  decide +kernel

theorem clean_split_fixtures :
    miss 16 9 5 + miss 48 22 5 - miss 16 9 5 * miss 48 22 5 = 1683 / 39104 ∧
    miss 16 16 1 + miss 48 46 1 - miss 16 16 1 * miss 48 46 1 = 1 / 24 := by
  simp only [miss, Nat.choose_eq_fast_choose]
  decide +kernel

theorem cap_constants :
    9 + 22 = 31 ∧ 16 + 46 = 62 ∧ 64 + 2 * 5 * 100 = 1064 ∧ 64 + 2 * 1 * 6 = 76 ∧
    (1683 / 39104 : ℚ) < 1 / 20 ∧ (1 / 24 : ℚ) < 1 / 20 ∧
    (1 / 20 : ℚ) < 2422406483 / 48382401600 ∧ (1 / 20 : ℚ) < 5 / 96 := by decide +kernel

theorem recall_upper (rank : Ranking 16 48) (failure : (fullTop rank).toLeft.card < 12) :
    cleanRisk 9 22 (fun i o ↦ rank (.inr o) < rank (.inl i)) ≤ 1683 / 39104 := by
  simpa only [clean_split_fixtures.1] using clean_rank_risk rank (s := 9) (t := 22) (r := 5)
    (by decide) (by decide) (by omega)

theorem exact_upper (rank : Ranking 16 48) (failure : fullTop rank ≠ headSet 16 48) :
    cleanRisk 16 46 (fun i o ↦ rank (.inr o) < rank (.inl i)) ≤ 1 / 24 := by
  have h := (perfect_iff_all_insiders rank).not.mp failure
  have hk : (fullTop rank).toLeft.card ≤ 16 := by simpa using (fullTop rank).toLeft.card_le_univ
  simpa only [clean_split_fixtures.2] using clean_rank_risk rank (s := 16) (t := 46) (r := 1)
    (by decide) (by decide) (by omega)

variable {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]

abbrev CapLaw (K : Type*) [Field K] [LinearOrder K] [IsStrictOrderedRing K] (b r m : ℕ) :=
  SplitLaw (Split b) K m (fun s ↦ ((x r s : ℚ) : K)) (fun s ↦ ((y r s : ℚ) : K))

theorem recall_lower (law : CapLaw K 30 5 99) (cover : ∀ j, 1 ≤ ∑ s, law.middle j s) :
    (2422406483 / 48382401600 : K) ≤ ∑ s, (law.events s).total := by
  have hsum (s : Split 30) : (1127 / 21996 : K) ≤ (x 5 s : K) + (y 5 s : K) := by
    simpa using (Rat.cast_le (K := K)).2 (recall_split_sums s)
  have h := law.risk_bound (1127 / 21996) ((1127 / 21996) ^ 2 / 4) 1 (by norm_num)
    (by norm_num) (fun s ↦ by exact_mod_cast miss_nonneg 16 (insiderCount s) 5)
    (fun s ↦ by exact_mod_cast miss_nonneg 48 (outsiderCount s) 5)
    hsum (fun s ↦ SplitLaw.square_charge _ _) cover
  convert h using 1
  norm_num

theorem exact_lower (law : CapLaw K 61 1 5) (cover : ∀ j, 1 ≤ ∑ s, law.middle j s) :
    (5 / 96 : K) ≤ ∑ s, (law.events s).total := by
  have hx (s : Split 61) : (0 : K) ≤ (x 1 s : K) := by exact_mod_cast miss_nonneg 16 (insiderCount s) 1
  have hy (s : Split 61) : (0 : K) ≤ (y 1 s : K) := by exact_mod_cast miss_nonneg 48 (outsiderCount s) 1
  have hmax (s : Split 61) : (1 / 16 : K) ≤ max (x 1 s : K) (y 1 s : K) := by
    simpa using (Rat.cast_le (K := K)).2 (exact_split_maxima s)
  have h := law.risk_bound (1 / 16) 0 1 (by norm_num) le_rfl hx hy
    (fun s ↦ (hmax s).trans (max_le (le_add_of_nonneg_right (hy s)) (le_add_of_nonneg_left (hx s))))
    (fun s ↦ by rw [max_eq_right (sub_nonpos.mpr (hmax s)), mul_zero]) cover
  convert h using 1
  norm_num

end ProbeLimits
