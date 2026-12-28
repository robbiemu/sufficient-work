module

public import ProbeLimits.Rank.Bound.Odds.Order
public import Mathlib.Data.Finset.Sort
import Mathlib.Data.List.Nodup
import Mathlib.Tactic.Positivity

/-! Translate a pool of rows into its slot weights. Within either half the
slot map is injective, so sorting slots preserves every coefficient. -/

@[expose] public section

namespace ProbeLimits.Rank.Bound.Odds

open Finset

def level (v : Row) : ℕ := 31 - (slot v).val
def levels (p : Pool) := p.image level
def weights (p : Pool) := (levels p).sort.map weight

theorem wt_level (v : Row) : wt v = (weight (level v) : ℚ) := by
  have hv := (slot v).isLt
  unfold wt rowWeight weight level
  rw [show 31 - (31 - (slot v).val) = (slot v).val by omega]

theorem level_lt (v : Row) : level v < 32 := by unfold level; omega

theorem level_injective {p : Pool} (h : Inside p) : Set.InjOn level p := by
  intro x hx y hy he
  apply h.inj hx hy
  apply Fin.ext
  have hx' := (slot x).isLt
  have hy' := (slot y).isLt
  unfold level at he
  omega

theorem levels_card {p : Pool} (h : Inside p) : (levels p).card = p.card :=
  card_image_iff.mpr (level_injective h)

theorem weights_length {p : Pool} (h : Inside p) : (weights p).length = p.card := by
  simp [weights,levels_card h]

theorem weights_positive (p : Pool) (x : ℕ) (hx : x ∈ weights p) : 0 < x := by
  obtain ⟨r,_,rfl⟩ := List.mem_map.mp hx
  unfold weight
  positivity

private theorem size_levels {p : Pool} (h : Inside p) (k : ℕ) :
    elem (fun t ↦ (weight t : ℚ)) (levels p) k = size p k := by
  induction p using Finset.induction_on generalizing k with
  | empty => cases k <;> simp [levels,size,elem_eq_zero _ (by simp : (∅ : Pool).card < _+1),
      elem_eq_zero _ (by simp : (∅ : Finset ℕ).card < _+1)]
  | @insert x p hx ih =>
    have hp : Inside p := h.mono (subset_insert ..)
    have hout : level x ∉ levels p := by
      rintro hy
      obtain ⟨y,hy,he⟩ := mem_image.mp hy
      exact hx (level_injective h (mem_insert_of_mem hy) (mem_insert_self ..) he ▸ hy)
    cases k with
    | zero => simp [size]
    | succ k =>
      rw [show levels (insert x p) = insert (level x) (levels p) by simp [levels],
        elem_insert _ hout,ih hp,ih hp, ← wt_level]
      exact (elem_insert wt hx k).symm

theorem es_weights {p : Pool} (h : Inside p) (k : ℕ) : (es (weights p) k : ℚ) = size p k := by
  have hs := es_finset weight (levels p).sort ((levels p).sort_nodup _) k
  simpa only [sort_toFinset,size_levels h,weights] using hs

/-- The two lists retain distinct slots when disjoint pools from the same
half are joined. This is used for the forbidden and the permitted items. -/
theorem es_union {a b : Pool} (h : Inside (a ∪ b)) (hd : Disjoint a b) (k : ℕ) :
    (es (weights a ++ weights b) k : ℚ) = size (a ∪ b) k := by
  have dis : (levels a).sort.Disjoint (levels b).sort := by
    apply List.disjoint_left.mpr
    intro t ht hu
    obtain ⟨x,hx,he⟩ := mem_image.mp ((mem_sort _).mp ht : t ∈ levels a)
    obtain ⟨y,hy,hf⟩ := mem_image.mp ((mem_sort _).mp hu : t ∈ levels b)
    have eq := level_injective h (mem_union_left b hx) (mem_union_right a hy) (he.trans hf.symm)
    exact disjoint_left.mp hd (eq ▸ hx) hy
  have hs := es_finset weight ((levels a).sort ++ (levels b).sort)
    (((levels a).sort_nodup _).append ((levels b).sort_nodup _) dis) k
  rw [← size_levels h,show levels (a ∪ b) = levels a ∪ levels b from image_union ..]
  simpa only [List.map_append,List.toFinset_append,sort_toFinset,weights] using hs

theorem weight_mono : Monotone weight := by
  apply monotone_nat_of_le_succ
  intro t
  have h : 500^(31-t) ≤ 513 * 500^(31-(t+1)) := by
    by_cases ht : t < 31
    · rw [show 31 - t = (31 - (t+1)) + 1 by omega,pow_succ]
      exact (Nat.mul_le_mul_left _ (by decide : 500 ≤ 513)).trans_eq (mul_comm ..)
    · simp [Nat.sub_eq_zero_of_le (by omega : 31 ≤ t),
            Nat.sub_eq_zero_of_le (by omega : 31 ≤ t+1)]
  unfold weight
  rw [pow_succ,mul_assoc]
  exact Nat.mul_le_mul_left _ h

@[simp] theorem block_length (start n : ℕ) : (block start n).length = n := by simp [block]

theorem block_positive (start n : ℕ) (x : ℕ) (hx : x ∈ block start n) : 0 < x := by
  obtain ⟨r,_,rfl⟩ := List.mem_map.mp hx
  unfold weight
  positivity

private theorem rank_gap {xs : List ℕ} (hs : xs.SortedLT) (i d : ℕ)
    (hi : i < xs.length) (hd : i+d < xs.length) : xs[i] + d ≤ xs[i+d] := by
  induction d with
  | zero => simp
  | succ d ih =>
    have hprev : i+d < xs.length := by omega
    have hnext := List.pairwise_iff_getElem.mp hs.pairwise (i+d) (i+(d+1)) hprev hd (by omega)
    exact Nat.succ_le_of_lt (lt_of_le_of_lt (ih hprev) hnext)

/-- The element at increasing index `t` lies between the `t`-th lightest
universe element and the corresponding element of the heaviest possible list. -/
private theorem sorted_bounds (p : Pool) (t : ℕ) (ht : t < (levels p).sort.length) :
    t ≤ (levels p).sort[t] ∧ (levels p).sort[t] + ((levels p).sort.length - 1 - t) < 32 := by
  let xs := (levels p).sort
  have hs := (levels p).sortedLT_sort
  have hlow := rank_gap hs 0 t (by omega) (by simpa using ht)
  have hlast := rank_gap hs t (xs.length-1-t) ht (by dsimp [xs]; omega)
  have hmem := (mem_sort _).mp (List.getElem_mem (l := xs) (by dsimp [xs]; omega :
    t+(xs.length-1-t) < xs.length))
  obtain ⟨v,_,hv⟩ := mem_image.mp (hmem : _ ∈ levels p)
  have hbound := level_lt v
  rw [hv] at hbound
  dsimp [xs] at *
  simp only [Nat.zero_add] at hlow
  omega

/-- Among `p.card` distinct slots, the lightest possible values in increasing
order are the first `p.card` universe values. -/
theorem lower_block {p : Pool} (h : Inside p) :
    Ordered (block 0 p.card) (weights p) := by
  apply ordered_of_entries (by simp [weights_length h])
  intro t ht hu
  simp only [block,weights,List.getElem_map,List.getElem_range',one_mul,zero_add]
  apply weight_mono
  exact (sorted_bounds p t (by simpa [weights] using hu)).1

/-- Even if only some of the allowed slots are present, their decreasing list
is bounded entry by entry by the decreasing list of all available top weights. -/
theorem upper_block {p : Pool} (h : Inside p) {start : ℕ} (hlen : start + p.card ≤ 32) :
    Ordered (weights p) (block start (32-start)) := by
  have rev : Ordered (weights p).reverse (block start (32-start)).reverse := by
    apply ordered_of_entries (by simp only [List.length_reverse,weights_length h,block_length]; omega)
    intro t ht hu
    have hp : t < (levels p).sort.length := by simpa [weights] using ht
    have hb := (sorted_bounds p ((levels p).sort.length - 1 - t) (by omega)).2
    simp only [List.getElem_reverse,weights,block,List.getElem_map,List.length_map,
      List.getElem_range',List.length_range',one_mul]
    apply weight_mono
    have he : (levels p).sort.length = p.card := by simp [levels_card h]
    omega
  intro i j d hij
  simpa only [es_perm (List.reverse_perm _)] using rev i j d hij

end ProbeLimits.Rank.Bound.Odds
