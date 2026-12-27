module

public import ProbeLimits.Rank.Upper
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Conditional product weights. All inequalities are stated without dividing by the
mass of a conditional event, so they apply even on a branch of weight zero. -/

@[expose] public section

namespace ProbeLimits.Rank.Bound

open Finset

variable {ι : Type*} {S T : Finset ι} {v : ι}

def elem (w : ι → ℚ) (s : Finset ι) (k : ℕ) : ℚ :=
  ∑ x ∈ s.powersetCard k, ∏ i ∈ x, w i

theorem elem_nonneg {w : ι → ℚ} (h : ∀ i, 0 ≤ w i) (s : Finset ι) (k : ℕ) :
    0 ≤ elem w s k := sum_nonneg fun _ _ ↦ prod_nonneg fun i _ ↦ h i

theorem elem_pos {w : ι → ℚ} (h : ∀ i, 0 < w i) {k : ℕ} (hk : k ≤ S.card) :
    0 < elem w S k :=
  sum_pos (fun _ _ ↦ prod_pos fun i _ ↦ h i) (powersetCard_nonempty.mpr hk)

@[simp] theorem elem_zero (w : ι → ℚ) (s : Finset ι) : elem w s 0 = 1 := by
  simp [elem]

theorem elem_eq_zero (w : ι → ℚ) {k : ℕ} (h : S.card < k) : elem w S k = 0 := by
  rw [elem, powersetCard_eq_empty.mpr h, sum_empty]

theorem elem_map {κ : Type*} (f : ι ↪ κ) (w : κ → ℚ) (s : Finset ι) (k : ℕ) :
    elem w (s.map f) k = elem (w ∘ f) s k := by
  rw [elem, powersetCard_map, sum_map, elem]
  exact sum_congr rfl fun x _ ↦ prod_map x f w

theorem sum_choices [DecidableEq ι] (h : v ∉ S) (k : ℕ) (g : Finset ι → ℚ) :
    (∑ x ∈ (insert v S).powersetCard (k+1), g x) =
    (∑ x ∈ S.powersetCard (k+1), g x) + ∑ x ∈ S.powersetCard k, g (insert v x) := by
  have out (x) (hx : x ∈ S.powersetCard k) : v ∉ x :=
    fun hv ↦ h ((mem_powersetCard.mp hx).1 hv)
  rw [powersetCard_succ_insert h, sum_union, sum_image]
  · intro x hx y hy he
    have he' := congrArg (fun z : Finset ι ↦ z.erase v) he
    simpa only [erase_insert (out x hx), erase_insert (out y hy)] using he'
  · apply disjoint_left.mpr
    intro x hx hy
    obtain ⟨y, _, rfl⟩ := mem_image.mp hy
    exact h ((mem_powersetCard.mp hx).1 (mem_insert_self ..))

theorem elem_insert [DecidableEq ι] (w : ι → ℚ) (h : v ∉ S) (k : ℕ) :
    elem w (insert v S) (k+1) = elem w S (k+1) + w v * elem w S k := by
  simp only [elem, sum_choices h, mul_sum]
  congr 1
  apply sum_congr rfl
  intro x hx
  exact prod_insert (fun hv ↦ h ((mem_powersetCard.mp hx).1 hv))

def slot (x : Row) : Half := ⟨min x.val (63-x.val), by omega⟩

def wt (x : Row) : ℚ := rowWeight (slot x)

theorem wt_pos (x : Row) : 0 < wt x := by unfold wt rowWeight; positivity
theorem wt_nn (x : Row) : 0 ≤ wt x := (wt_pos x).le

abbrev Pool := Finset Row
abbrev Edges := Finset (Row × Row)

def size (a : Pool) (k : ℕ) := elem wt a k

theorem size_nn (a : Pool) (k : ℕ) : 0 ≤ size a k := elem_nonneg wt_nn a k

theorem size_add {x : Row} {a : Pool} (h : x ∈ a) (k : ℕ) :
    size a (k+1) = size (a.erase x) (k+1) + wt x * size (a.erase x) k := by
  simpa [size, insert_erase h] using elem_insert wt (notMem_erase x a) k

theorem slot_left (i : Half) : slot (leftRow i) = i := by
  apply Fin.ext
  change min i.val (63 - i.val) = i.val
  omega

theorem slot_right (i : Half) : slot (rightRow i) = i := by
  apply Fin.ext
  change min (63 - i.val) (63 - (63 - i.val)) = i.val
  omega

def left : Pool := univ.map leftRow
def right : Pool := univ.map rightRow

@[simp] theorem mem_left {x : Row} : x ∈ left ↔ x.val < 32 := by
  simp only [left, mem_map, mem_univ, true_and]
  constructor
  · rintro ⟨i,rfl⟩
    exact i.isLt
  · exact fun h ↦ ⟨⟨x.val,h⟩, rfl⟩

@[simp] theorem mem_right {x : Row} : x ∈ right ↔ 32 ≤ x.val := by
  simp only [right, mem_map, mem_univ, true_and]
  constructor
  · rintro ⟨i,rfl⟩
    change 32 ≤ 63-i.val
    omega
  · intro h
    refine ⟨⟨63-x.val,by omega⟩,Fin.ext ?_⟩
    change 63 - (63-x.val) = x.val
    omega

@[simp] theorem left_card : left.card = 32 := by simp [left]
@[simp] theorem right_card : right.card = 32 := by simp [right]

theorem left_right : Disjoint left right :=
  disjoint_left.mpr fun _ hl hr ↦ (mem_left.mp hl).not_ge (mem_right.mp hr)

theorem halves : left ∪ right = univ := by
  ext x
  simp only [mem_union, mem_univ, mem_left, mem_right, iff_true]
  exact lt_or_ge _ _

/-- A pool of available vertices from either half. -/
def Inside (a : Pool) : Prop := a ⊆ left ∨ a ⊆ right

theorem Inside.mono {a b : Pool} (h : Inside a) (hs : b ⊆ a) : Inside b :=
  h.imp (hs.trans ·) (hs.trans ·)

theorem Inside.card {a : Pool} (h : Inside a) : a.card ≤ 32 := by
  rcases h with h|h
  · simpa using card_le_card h
  · simpa using card_le_card h

theorem Inside.inj {a : Pool} (h : Inside a) : Set.InjOn slot a := by
  intro x hx y hy he
  have hm : min x.val (63-x.val) = min y.val (63-y.val) := congrArg Fin.val he
  apply Fin.ext
  rcases h with h|h
  · have := mem_left.mp (h hx)
    have := mem_left.mp (h hy)
    omega
  · have := mem_right.mp (h hx)
    have := mem_right.mp (h hy)
    omega

end ProbeLimits.Rank.Bound
