module

public import CalibrationInformation.Normal.Lower.GreedyMean
public import CalibrationInformation.Normal.Lower.Words
public import Mathlib.Algebra.Order.BigOperators.Expect

/-! A uniform labelled word has one prescribed maximum and 75 independent
ordinary digits. This is the average used for the two endpoint allocations. -/

@[expose] public section

namespace CalibrationInformation.Normal.Lower

open Finset
open scoped BigOperators

abbrev Shape := Tile × (Fin 75 → Fin NormalBankCount.ordinary)

instance : NeZero NormalBankCount.ordinary := ⟨by decide +kernel⟩
instance : NeZero NormalBankCount.shifts := ⟨by decide +kernel⟩

theorem expect_prod {α β : Type*} [Fintype α] [Fintype β] (f : α × β → ℚ) :
    (𝔼 q, f q) = 𝔼 i, 𝔼 j, f (i,j) := by
  simpa using expect_product (univ : Finset α) (univ : Finset β) f

private theorem expect_eval {α : Type*} [Fintype α] [Nonempty α] {n : ℕ}
    (j : Fin (n+1)) (h : α → ℚ) : (𝔼 d : Fin (n+1) → α, h (d j)) = 𝔼 v, h v := by
  let E := Fin.insertNthEquiv (fun _ : Fin (n+1) ↦ α) j
  calc
    _ = 𝔼 x : α × (Fin n → α), h x.1 := by
      symm
      apply Fintype.expect_equiv E
      intro q
      simp [E]
    _ = _ := by rw [expect_prod]; simp

theorem expect_labels (s : Shift) (f : ℕ → ℚ) :
    (𝔼 q : Shape, ∑ i, f (label (s,q) i)) =
      f NormalBankCount.ordinary + 75*(𝔼 k : Fin NormalBankCount.ordinary, f k.val) := by
  have one (j : Tile) (d : Fin 75 → Fin NormalBankCount.ordinary) :
      (∑ i, f (label (s,j,d) i)) = f NormalBankCount.ordinary + ∑ k, f (d k).val := by
    rw [Fin.sum_univ_succAbove _ j]
    simp [label]
  have each (j : Tile) : (𝔼 d : Fin 75 → Fin NormalBankCount.ordinary, ∑ i, f (label (s,j,d) i)) =
      f NormalBankCount.ordinary + 75*(𝔼 k : Fin NormalBankCount.ordinary, f k.val) := by
    simp_rw [one]
    rw [expect_add_distrib, Fintype.expect_const, expect_sum_comm]
    have eval (k : Fin 75) : (𝔼 d : Fin 75 → Fin NormalBankCount.ordinary, f (d k).val) =
        𝔼 p : Fin NormalBankCount.ordinary, f p.val := expect_eval (α := Fin NormalBankCount.ordinary)
          (n := 74) k (fun p ↦ f p.val)
    simp_rw [eval]
    simp
  rw [expect_prod]
  simp_rw [each]
  exact Fintype.expect_const _

theorem expect_range (s n : ℕ) (f : ℕ → ℚ) : (𝔼 k : Fin n, f (s+k.val)) = average s n f := by
  rw [Fintype.expect_eq_sum_div_card]
  simp only [Fintype.card_fin,average,segment]
  rw [Fin.sum_univ_eq_sum_range (fun i ↦ f (s+i)) n]

noncomputable def freeTerm (c : Vector) (o : Order) (w : Word) (u : HighCol → Shared) : ℚ :=
  (∑ i, freeScore c (selections o w u i))/76

theorem linear_bound {x : ℚ} {v : Vector} (h : Fits x v) (j : HighCol) :
    |linear v j| ≤ 150 := by
  have lb : ∀ j, 2*(|bias j|+limit j) ≤ 150 := by decide +kernel
  unfold linear
  rw [abs_mul, abs_of_pos (by norm_num : (0:ℚ)<2)]
  have h1 := abs_add_le (bias j) (v j)
  have h2 := h.2 j
  linarith [lb j]

theorem free_term_mean (c : Vector) (hc : ∀ j, |c j| ≤ 150) (s : Shift)
    {v : Vector} {u : HighCol → Shared} (hu : Rounded s v u) :
    (75*greedyMean c + dot c freeAmp)/76 - 2 ≤
      𝔼 q : Shape, freeTerm c (descending c) (s,q) u := by
  let o := descending c
  let b := requestStart s u
  let f k := freeScore c (selected o (b+k))
  have approx (k : ℕ) (hk : k ≤ NormalBankCount.ordinary) :
      modelScore c o (b+k)-1 ≤ f k := by
    have hit := selected_assigned o _ (request_lt hu hk)
    exact (by linarith [(abs_le.mp (freeScore_near hc o _ hit)).1] :
      modelScore c o (b+k)-1 ≤ freeScore c (selected o (b+k)))
  have forced : dot c freeAmp - 1 ≤ f NormalBankCount.ordinary := by
    have h := approx NormalBankCount.ordinary le_rfl
    rwa [model_full _ _ (free_overlap.2.1.le.trans (Nat.le_add_left _ _))] at h
  have normal : greedyMean c-2 ≤ 𝔼 k : Fin NormalBankCount.ordinary, f k.val := by
    have comp := expect_le_expect (s := (univ : Finset (Fin NormalBankCount.ordinary)))
      (fun k _ ↦ approx k.val k.isLt.le)
    have e := ordinary_mean_near (abs_modelScore hc o) (start_bound hu)
    rw [descending_mean] at e
    rw [expect_sub_distrib, Fintype.expect_const, expect_range] at comp
    linarith [(abs_le.mp e).1]
  change _ ≤ 𝔼 q : Shape, (∑ i, f (label (s,q) i))/76
  rw [←expect_div, expect_labels]
  linarith

theorem freeTerm_negative (c : Vector) (o : Order) (w : Word) (u : HighCol → Shared) :
    freeTerm (negative c) o w u = -freeTerm c o w u := by
  have score (k : Selection) : freeScore (negative c) k = -freeScore c k := by
    unfold freeScore negative
    rw [←sum_neg_distrib]
    apply sum_congr rfl
    intro p _
    ring
  simp [freeTerm,score,sum_neg_distrib]
  ring

theorem endpoints_free (s : Shift) (lo hi : Vector) (hlo : Fits (shiftValue s) lo)
    (hhi : Fits (shiftValue s) hi) {uLo uHi : HighCol → Shared}
    (rlo : Rounded s lo uLo) (rhi : Rounded s hi uHi) :
    endpointPrivate lo hi - 4 ≤ 𝔼 q : Shape,
      (freeTerm (linear hi) (descending (linear hi)) (s,q) uHi -
        freeTerm (linear lo) (descending (negative (linear lo))) (s,q) uLo) := by
  have a := free_term_mean (linear hi) (linear_bound hhi) s rhi
  have b := free_term_mean (negative (linear lo)) (fun j ↦ by simp [negative,linear_bound hlo j]) s rlo
  rw [mean_negative] at b
  simp_rw [freeTerm_negative, expect_neg_distrib] at b
  rw [expect_sub_distrib]
  have negdot : dot (negative (linear lo)) freeAmp = -dot (linear lo) freeAmp := by
    simp [dot,negative,sum_neg_distrib]
  have dd : dot (fun j ↦ linear hi j-linear lo j) freeAmp = dot (linear hi) freeAmp-dot (linear lo) freeAmp := by
    simp [dot, sub_mul, sum_sub_distrib]
  rw [negdot] at b
  unfold endpointPrivate
  rw [dd]
  linarith

end CalibrationInformation.Normal.Lower
