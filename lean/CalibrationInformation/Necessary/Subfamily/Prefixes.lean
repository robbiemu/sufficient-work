module

public import CalibrationInformation.Necessary.Subfamily.Books
public import Mathlib.Order.Interval.Finset.Fin

/-! The permutation puts the physical costs in strict order. At each size its
prefix uniquely minimizes the second loss, and the first loss depends only on
the size. Thus one prefix per size suffices even at an inclusive ceiling. -/

@[expose] public section

namespace CalibrationInformation.Necessary.Subfamily

open Finset

set_option exponentiation.threshold 1200

variable {g k : ℕ}

private theorem cheaper (x : Book g) {i j : Fin g} (h : x.1 i < x.1 j) :
    price remainder (core x) i < price remainder (core x) j := by
  have step : ((x.1 i).val : ℚ) + 1 ≤ (x.1 j).val := by
    exact_mod_cast (show (x.1 i).val + 1 ≤ (x.1 j).val from h)
  change (128 + ((x.1 i).val : ℚ)) * K - remainder - H (x.2.1 i) <
    (128 + ((x.1 j).val : ℚ)) * K - remainder - H (x.2.1 j)
  linarith [mul_le_mul_of_nonneg_right step K_pos.le, H_nonneg (x.2.1 i), (H_lt (x.2.1 j)).trans span_lt_K]

theorem price_order (x : Book g) (i j : Fin g) :
    price remainder (core x) i ≤ price remainder (core x) j ↔ x.1 i ≤ x.1 j := by
  refine ⟨fun h ↦ le_of_not_gt fun hji ↦ (cheaper x hji).not_ge h, fun h ↦ ?_⟩
  obtain lt | eq := lt_or_eq_of_le h
  · exact (cheaper x lt).le
  · rw [x.1.injective eq]

/-- The cheapest `n` labels in their original tile coordinates. -/
def cheapestPrefix (x : Book g) (n : Fin (g+1)) : Finset (Fin g) :=
  (univ.filter fun j : Fin g ↦ j.val < n.val).map x.1.symm.toEmbedding

@[simp] theorem mem_prefix (x : Book g) (n : Fin (g+1)) (i : Fin g) :
    i ∈ cheapestPrefix x n ↔ (x.1 i).val < n.val := by simp [cheapestPrefix]

@[simp] theorem card_prefix (x : Book g) (n : Fin (g+1)) : (cheapestPrefix x n).card = n.val := by
  rw [cheapestPrefix, card_map]
  by_cases h : n.val < g
  · have heq : (univ.filter fun j : Fin g ↦ j.val < n.val) = Iio (⟨n.val,h⟩ : Fin g) := by
      ext j
      simp
      rfl
    rw [heq, Fin.card_Iio]
  · have hfull : (univ.filter fun j : Fin g ↦ j.val < n.val) = univ :=
      filter_eq_self.mpr fun j _ ↦ j.isLt.trans_le (le_of_not_gt h)
    rw [hfull, card_univ, Fintype.card_fin]
    omega

private def size (s : Finset (Fin g)) : Fin (g+1) :=
  ⟨s.card, Nat.lt_succ_of_le (by simpa using s.card_le_univ)⟩

/-- Each prefix uniquely minimizes the second loss among masks of its size. -/
theorem prefix_cheapest (hg₀ : 0 < g) (hk : 6*g+88 ≤ k) (x : Book g) (n : Fin (g+1))
    (s : Finset (Fin g)) (hs : s.card = n.val) :
    (table hk x 0).second (cheapestPrefix x n) ≤ (table hk x 0).second s ∧
      ((table hk x 0).second s ≤ (table hk x 0).second (cheapestPrefix x n) → s = cheapestPrefix x n) := by
  by_cases hz : n.val = 0
  · rw [card_eq_zero.mp (hs.trans hz), card_eq_zero.mp ((card_prefix x n).trans hz)]
    exact ⟨le_rfl, fun _ ↦ rfl⟩
  · let last : Fin g := ⟨n.val-1, by omega⟩
    let i := x.1.symm last
    have cut : cheapestPrefix x n = through (price remainder (core x)) i := by
      ext j
      rw [mem_prefix, mem_through, price_order, show x.1 i = last from x.1.apply_symm_apply _]
      change (x.1 j).val < n.val ↔ (x.1 j).val ≤ n.val-1
      omega
    have hc : s.card = (through (price remainder (core x)) i).card :=
      hs.trans ((card_prefix x n).symm.trans (congrArg Finset.card cut))
    simp only [second_eq hg₀, cut, add_le_add_iff_left]
    exact ⟨through_minimum _ _ _ hc.symm, through_unique _ _ _ hc⟩

/-- The first ceiling and its forced mask for each count, including zero. -/
noncomputable def thresholds (hk : 6*g+88 ≤ k) (x : Book g) (n : Fin (g+1)) :
    ℚ × Finset (Fin g) := ((table hk x 0).second (cheapestPrefix x n), cheapestPrefix x n)

private theorem increasing (hg₀ : 0 < g) (hg : g ≤ 128) (hk : 6*g+88 ≤ k) (x : Book g) :
    StrictMono (fun n ↦ (thresholds hk x n).1) := by
  intro i j hij
  apply (tradeoff hg₀ hg hk x 0).price
  apply lt_of_le_of_ne
  · intro a ha
    exact (mem_prefix x j a).mpr (((mem_prefix x i a).mp ha).trans hij)
  · intro eq
    exact hij.ne (Fin.ext (by simpa only [card_prefix] using congrArg Finset.card eq))

def affordable (T : Fin (g+1) → ℚ × Finset (Fin g)) (B : ℚ) :=
  univ.filter fun n ↦ (T n).1 ≤ B

def longest (T : Fin (g+1) → ℚ × Finset (Fin g)) (B : ℚ) : Option (Finset (Fin g)) :=
  let a := affordable T B
  if h : a.Nonempty then some ((T (a.max' h)).2) else none

/-- The longest affordable prefix serves every rational query at every first offset. -/
theorem longest_admissible (hg₀ : 0 < g) (hk : 6*g+88 ≤ k) (x : Book g) (v : Offset) (B : ℚ) :
    MaskAdmissible (table hk x v) B (longest (thresholds hk x) B) := by
  let a := affordable (thresholds hk x) B
  have mem (n) : n ∈ a ↔ (table hk x 0).second (cheapestPrefix x n) ≤ B := by
    simp only [a, affordable, mem_filter, mem_univ, true_and]
    rfl
  have enters (s) (h : (table hk x v).second s ≤ B) : size s ∈ a :=
    (mem _).mpr ((prefix_cheapest hg₀ hk x (size s) s rfl).1.trans ((second_zero hg₀ hk x v s).ge.trans h))
  by_cases ha : a.Nonempty
  · rw [longest, dite_eq_left ha]
    let n := a.max' ha
    refine ⟨(second_zero hg₀ hk x v (cheapestPrefix x n)).le.trans ((mem n).mp (a.max'_mem ha)), rfl, ?_⟩
    intro t ht
    apply (first_le_iff hg₀ hk x v (cheapestPrefix x n) t).mpr
    rw [card_prefix]
    exact (a.le_max' _ (enters t ht) : size t ≤ n)
  · rw [longest, dite_eq_right ha]
    exact fun s ↦ lt_of_not_ge fun hs ↦ ha ⟨_, enters s hs⟩

/-- Every valid reader returns the indicated mask at its threshold. This is
also the least rational budget at which the reader returns that many tiles. -/
theorem forced_threshold (hg₀ : 0 < g) (hg : g ≤ 128) (hk : 6*g+88 ≤ k) (x : Book g) (v : Offset)
    (read : ℚ → Option (Finset (Fin g))) (ok : ∀ B, MaskAdmissible (table hk x v) B (read B))
    (n : Fin (g+1)) :
    read (thresholds hk x n).1 = some (cheapestPrefix x n) ∧
      IsLeast {B : ℚ | ∃ s, read B = some s ∧ n.val ≤ s.card} (thresholds hk x n).1 := by
  let β := fun j ↦ (thresholds hk x j).1
  have low (s : Finset (Fin g)) : β (size s) ≤ (table hk x v).second s :=
    (prefix_cheapest hg₀ hk x _ s rfl).1.trans (second_zero hg₀ hk x v s).ge
  have feasible : (table hk x v).second (cheapestPrefix x n) ≤ β n := (second_zero hg₀ hk x v _).le
  have forced : read (β n) = some (cheapestPrefix x n) := by
    cases hr : read (β n) with
    | none =>
      have noMask : ∀ s, β n < (table hk x v).second s := by simpa only [hr, MaskAdmissible] using ok (β n)
      exact False.elim ((noMask _).not_ge feasible)
    | some w =>
      have hw : Optimal (table hk x v) (β n) w ((table hk x v).first w) := by
        simpa only [hr, MaskAdmissible] using ok (β n)
      have hupper : size w ≤ n := (increasing hg₀ hg hk x).le_iff_le.mp ((low w).trans hw.feasible)
      have hlower := (first_le_iff hg₀ hk x v w (cheapestPrefix x n)).mp (hw.best _ feasible)
      have hc : w.card = n.val := le_antisymm hupper (by simpa only [card_prefix] using hlower)
      exact congrArg some ((prefix_cheapest hg₀ hk x n w hc).2 ((second_zero hg₀ hk x v w).ge.trans hw.feasible))
  refine ⟨forced, ⟨⟨cheapestPrefix x n,forced,(card_prefix x n).ge⟩, ?_⟩⟩
  rintro B ⟨s,hr,hs⟩
  have hw : Optimal (table hk x v) B s ((table hk x v).first s) := by simpa only [hr, MaskAdmissible] using ok B
  exact ((increasing hg₀ hg hk x).monotone (show n ≤ size s from hs)).trans ((low s).trans hw.feasible)

/-- The first ceilings and their forced masks determine the ordered, labelled
second words and second offset. -/
theorem thresholds_injective (hg₀ : 0 < g) (hg : g ≤ 128) (hk : 6*g+88 ≤ k) :
    Function.Injective (thresholds hk) := by
  intro x y eq
  by_contra hxy
  obtain ⟨q,separate⟩ := mask_finite_queries hg₀ hg hk
  obtain ⟨B,_,h⟩ := separate x y hxy
  exact h 0 0 _ ⟨longest_admissible hg₀ hk x 0 B, eq ▸ longest_admissible hg₀ hk y 0 B⟩

end CalibrationInformation.Necessary.Subfamily
