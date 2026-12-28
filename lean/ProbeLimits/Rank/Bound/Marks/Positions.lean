module

public import ProbeLimits.Rank.Bound.Marks.Crossings

/-! From physical rows to the two identical center-out scans. The score of a mark
counts previously *kept* positions. The smaller deletion count can be on either side. -/

@[expose] public section

namespace ProbeLimits.Rank.Bound.Marks

open Finset

attribute [local irreducible] inversions

def half : Bool → Pool
  | false => left
  | true => right

theorem half_inside (b : Bool) : Inside (half b) := by
  cases b
  · exact Or.inl (Subset.refl _)
  · exact Or.inr (Subset.refl _)

@[simp] theorem half_card (b : Bool) : (half b).card = 32 := by cases b <;> simp [half]

theorem half_disjoint (b : Bool) : Disjoint (half b) (half (!b)) := by
  cases b
  · exact left_right
  · exact left_right.symm

theorem half_union (b : Bool) : half b ∪ half (!b) = univ := by
  cases b
  · exact halves
  · exact (union_comm ..).trans halves

/-- Center-out coordinate, zero for each of the two positions at the cut. -/
def coord (x : Row) := 31 - (slot x).val

def coords (a : Pool) := a.image coord

def weight (t : ℕ) := 513^t * 500^(31-t)

theorem wt_coord (x : Row) : wt x = (weight (coord x) : ℚ) := by
  have h := (slot x).isLt
  simp only [wt,rowWeight,weight,coord]
  rw [show 31 - (31 - (slot x).val) = (slot x).val by omega]

theorem coord_left {x : Row} (hx : x ∈ left) : coord x = 31-x.val := by
  have h := mem_left.mp hx
  unfold coord slot
  dsimp
  omega

theorem coord_right {x : Row} (hx : x ∈ right) : coord x = x.val-32 := by
  have h := mem_right.mp hx
  have h' := x.isLt
  unfold coord slot
  dsimp
  omega

theorem coord_inj {a : Pool} (ha : Inside a) : Set.InjOn coord a := by
  intro x hx y hy he
  apply ha.inj hx hy
  apply Fin.ext
  have := (slot x).isLt
  have := (slot y).isLt
  change 31-(slot x).val = 31-(slot y).val at he
  omega

theorem coords_subset (a : Pool) : coords a ⊆ range 32 := by
  intro t ht
  obtain ⟨v,_,rfl⟩ := mem_image.mp ht
  rw [mem_range,coord]
  omega

@[simp] theorem coords_card {a : Pool} (ha : Inside a) : (coords a).card = a.card :=
  card_image_of_injOn (coord_inj ha)

@[simp] theorem coords_half (b : Bool) : coords (half b) = range 32 := by
  apply eq_of_subset_of_card_le (coords_subset _)
  simp [coords_card (half_inside _)]

theorem coords_sdiff {b : Bool} {a : Pool} (ha : a ⊆ half b) :
    coords (half b \ a) = range 32 \ coords a := by
  rw [coords,image_sdiff_of_injOn (coord_inj (half_inside b)) ha]
  rw [← coords_half b]
  rfl

/-- Reindexing the subset coefficient preserves the given sampler's weight. -/
theorem size_coords (a : Pool) (ha : Inside a) (k : ℕ) :
    size a k = elem (fun t ↦ (weight t : ℚ)) (coords a) k := by
  induction a using Finset.induction_on generalizing k with
  | empty =>
    cases k with
    | zero => simp [size]
    | succ k =>
      simp only [size,coords,image_empty]
      rw [elem_eq_zero _ (by simp),elem_eq_zero _ (by simp)]
  | @insert x a hx ih =>
    have ha' := ha.mono (subset_insert x a)
    have hout : coord x ∉ coords a := by
      rintro h
      obtain ⟨y,hy,he⟩ := mem_image.mp h
      exact hx ((coord_inj ha (mem_insert_of_mem hy) (mem_insert_self ..) he) ▸ hy)
    cases k with
    | zero => simp [size]
    | succ k =>
      rw [show coords (insert x a) = insert (coord x) (coords a) from image_insert ..,
        elem_insert _ hout,size,elem_insert _ hx,← size,← size,ih ha',ih ha',wt_coord]

/-- The number of inner kept rows is used when a position is deleted. -/
def below (p : Finset ℕ) (t : ℕ) := (p.filter (· < t)).card

def gain (delta c : ℕ) := max c (delta-c)

def score (delta : ℕ) (p : Finset ℕ) (t : ℕ) :=
  ∑ v ∈ range t \ p, gain delta (below p v)

private def inward : Bool → Pool → Row → Pool
  | false => after
  | true => before

private theorem inward_mem (b : Bool) (s : Pool) (x v : Row) :
    x ∈ inward b s v ↔ x ∈ s ∧ (if b then x < v else v < x) := by
  cases b <;> simp [inward,before,after]

private theorem same_nearer {b : Bool} {x v : Row} (hx : x ∈ half b) (hv : v ∈ half b) :
    (if b then x < v else v < x) ↔ coord x < coord v := by
  cases b
  · simp only [Bool.false_eq_true,ite_false,coord_left hx,coord_left hv]
    have := mem_left.mp hx
    have := mem_left.mp hv
    change v.val < x.val ↔ _
    omega
  · simp only [ite_true,coord_right hx,coord_right hv]
    have := mem_right.mp hx
    have := mem_right.mp hv
    change x.val < v.val ↔ _
    omega

private theorem other_nearer {b : Bool} {x v : Row} (hx : x ∈ half (!b)) (hv : v ∈ half b) :
    if b then x < v else v < x := by
  cases b
  · have := mem_right.mp hx
    have := mem_left.mp hv
    change v.val < x.val
    omega
  · have := mem_left.mp hx
    have := mem_right.mp hv
    change x.val < v.val
    omega

private theorem inward_card {b : Bool} {a q : Pool} (ha : a ⊆ half b)
    (hq : q ⊆ half (!b)) {v : Row} (hv : v ∈ half b) :
    (inward b (a ∪ q) v).card = q.card + below (coords a) (coord v) := by
  have hset : inward b (a ∪ q) v = q ∪ a.filter (fun x ↦ coord x < coord v) := by
    ext x
    simp only [inward_mem,mem_union,mem_filter]
    constructor
    · rintro ⟨hx,h⟩
      rcases hx with ha' | hq'
      · exact Or.inr ⟨ha',(same_nearer (ha ha') hv).mp h⟩
      · exact Or.inl hq'
    · rintro (hq' | ⟨ha',h⟩)
      · exact ⟨Or.inr hq', other_nearer (hq hq') hv⟩
      · exact ⟨Or.inl ha',(same_nearer (ha ha') hv).mpr h⟩
  have hd := (half_disjoint b).symm.mono hq ((filter_subset (fun x ↦ coord x < coord v) a).trans ha)
  rw [hset,card_union_of_disjoint hd,below,coords,filter_image,
    card_image_of_injOn ((coord_inj ((half_inside b).mono ha)).mono (filter_subset ..))]

private theorem sideMax_formula {b : Bool} {a q : Pool} {i j : ℕ} (ha : a ⊆ half b)
    (hq : q ⊆ half (!b)) (hi : i+a.card = 32) (hj : j+q.card = 32) {v : Row}
    (hv : v ∈ half b \ a) :
    sideMax (a ∪ q) v = q.card + gain (j-i) (below (coords a) (coord v)) := by
  obtain ⟨hv,hva⟩ := mem_sdiff.mp hv
  have hd := (half_disjoint b).mono ha hq
  have hout : v ∉ a ∪ q := fun h ↦ (mem_union.mp h).elim hva
    (fun z ↦ disjoint_left.mp (half_disjoint b) hv (hq z))
  have he := before_add_after (a ∪ q) hout
  rw [card_union_of_disjoint hd] at he
  have hn := inward_card ha hq hv
  unfold sideMax gain
  cases b <;> dsimp only [inward] at hn <;> omega

private theorem half_sum {b : Bool} {a q : Pool} {i j : ℕ} (ha : a ⊆ half b)
    (hq : q ⊆ half (!b)) (hi : i+a.card = 32) (hj : j+q.card = 32) :
    ∑ v ∈ half b \ a, sideMax (a ∪ q) v = i*q.card + score (j-i) (coords a) 32 := by
  rw [sum_congr rfl (fun _ hv ↦ sideMax_formula ha hq hi hj hv),sum_add_distrib,
    sum_const,Nat.nsmul_eq_mul,card_sdiff_of_subset ha,half_card,show 32-a.card = i by omega]
  congr 1
  rw [score,← coords_sdiff ha]
  unfold coords
  rw [sum_image]
  exact (coord_inj (half_inside b)).mono sdiff_subset

theorem threshold {σ : Equiv.Perm Row} {a q : Pool} {b : Bool} {i j m : ℕ}
    (ha : a ⊆ half b) (hq : q ⊆ half (!b)) (hi : i+a.card = 32) (hj : j+q.card = 32)
    (small : i+j ≤ 16) (allEdges : (inversions σ).card = 505)
    (residual : (restrict (inversions σ) (a ∪ q)).card = m) :
    505 ≤ m + (i+j).choose 2 + (i+j)*(m/((65-(i+j))/2)) +
      i*(32-j) + j*(32-i) + score (j-i) (coords a) 32 + score (i-j) (coords q) 32 := by
  have hd := (half_disjoint b).mono ha hq
  have hcard := card_union_of_disjoint hd
  have hs : 0 < (a ∪ q).card := by omega
  have hc : (a ∪ q)ᶜ.card = i+j := by rw [card_compl,Fintype.card_fin,hcard]; omega
  have hcomp : (a ∪ q)ᶜ = (half b \ a) ∪ (half (!b) \ q) := by
    ext x
    have hx : x ∈ half b ∪ half (!b) := (half_union b).symm ▸ mem_univ x
    have hd' : x ∈ half b → x ∈ half (!b) → False := fun e ↦ disjoint_left.mp (half_disjoint b) e
    simp only [mem_union,mem_compl,mem_sdiff] at *
    exact ⟨fun h ↦ hx.elim (fun e ↦ Or.inl ⟨e,fun z ↦ h (Or.inl z)⟩)
      (fun e ↦ Or.inr ⟨e,fun z ↦ h (Or.inr z)⟩),
      fun h z ↦ h.elim (fun ⟨e,f⟩ ↦ z.elim f (fun k ↦ hd' e (hq k)))
        (fun ⟨e,f⟩ ↦ z.elim (fun k ↦ hd' (ha k) e) f)⟩
  have hbound := position_deletion σ (a ∪ q) hs
  rw [allEdges,residual,hc,show (a ∪ q).card+1 = 65-(i+j) by omega,hcomp,
    sum_union ((half_disjoint b).mono sdiff_subset sdiff_subset),half_sum ha hq hi hj] at hbound
  have other := half_sum (b := !b) hq (by simpa using ha) hj hi
  rw [union_comm q a] at other
  rw [other,show a.card = 32-i by omega,show q.card = 32-j by omega] at hbound
  omega

end ProbeLimits.Rank.Bound.Marks
