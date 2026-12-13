module

public import KVReads.Halfspace.Geometry.Systems
public import Mathlib.Analysis.Convex.Hull

/-!
# Finite rational halfspaces

For a bounded family of inequalities, move a noncorner in both directions
along a vector annihilating the active normals. Each first contact activates
a new constraint and preserves the old ones. Induction on the number left
proves the convex hull property directly over the rationals.
-/

@[expose] public section

namespace KVReads.Halfspace.Geometry

open Finset

structure Plane (n : ℕ) where
  a : Fin n → ℚ
  b : ℚ
  deriving DecidableEq

namespace Plane

variable {n : ℕ}

/-- No nonzero recession direction. The cube facets alone imply this. -/
def Bounded (P : Finset (Plane n)) : Prop :=
  ∀ v : Fin n → ℚ, v ≠ 0 → ∃ p ∈ P, 0 < p.a ⬝ᵥ v

def Feasible (P : Finset (Plane n)) (x : Fin n → ℚ) : Prop :=
  ∀ p ∈ P, p.a ⬝ᵥ x ≤ p.b

def active (P : Finset (Plane n)) (x : Fin n → ℚ) : Finset (Plane n) :=
  P.filter fun p => p.a ⬝ᵥ x = p.b

def Spans (P : Finset (Plane n)) : Prop :=
  ∀ v : Fin n → ℚ, (∀ p ∈ P, p.a ⬝ᵥ v = 0) → v = 0

variable {P : Finset (Plane n)} {x v : Fin n → ℚ}

theorem advance (hb : Bounded P) (hx : Feasible P x) (hv : v ≠ 0)
    (hd : ∀ p ∈ active P x, p.a ⬝ᵥ v = 0) :
    ∃ t : ℚ, 0 < t ∧ Feasible P (x + t • v) ∧ active P x ⊂ active P (x + t • v) := by
  let I := P.filter fun p => 0 < p.a ⬝ᵥ v
  have hi : I.Nonempty := by
    obtain ⟨p, hp, hpos⟩ := hb v hv
    exact ⟨p, mem_filter.mpr ⟨hp, hpos⟩⟩
  let step := fun p : Plane n => (p.b - p.a ⬝ᵥ x) / (p.a ⬝ᵥ v)
  obtain ⟨q, hq, hmin⟩ := I.exists_min_image step hi
  obtain ⟨hqP, hqv⟩ := mem_filter.mp hq
  have hnew : q ∉ active P x := fun h => hqv.ne' (hd _ h)
  have hlt := (hx q hqP).lt_of_ne (fun he => hnew (mem_filter.mpr ⟨hqP, he⟩))
  have hpos : 0 < step q := div_pos (sub_pos.mpr hlt) hqv
  refine ⟨step q, hpos, ?_, ?_⟩
  · intro p hp
    rw [dotProduct_add, dotProduct_smul, smul_eq_mul, add_comm, ← le_sub_iff_add_le]
    by_cases hdv : 0 < p.a ⬝ᵥ v
    · exact (le_div_iff₀ hdv).mp (hmin p (mem_filter.mpr ⟨hp, hdv⟩))
    · exact (mul_nonpos_of_nonneg_of_nonpos hpos.le (le_of_not_gt hdv)).trans
        (sub_nonneg.mpr (hx p hp))
  · have hsub : active P x ⊆ active P (x + step q • v) := by
      intro p hp
      refine mem_filter.mpr ⟨(mem_filter.mp hp).1, ?_⟩
      rw [dotProduct_add, dotProduct_smul, hd _ hp, smul_zero, add_zero, (mem_filter.mp hp).2]
    refine (ssubset_iff_of_subset hsub).mpr ⟨q, mem_filter.mpr ⟨hqP, ?_⟩, hnew⟩
    dsimp [step]
    rw [dotProduct_add, dotProduct_smul, smul_eq_mul, div_mul_cancel₀ _ hqv.ne',
      add_comm, sub_add_cancel]

theorem between {S : Set (Fin n → ℚ)} (hc : Convex ℚ S) {s t : ℚ}
    (hs : 0 < s) (ht : 0 < t) (hu : x + s • v ∈ S) (hw : x + t • (-v) ∈ S) :
    x ∈ S := by
  have hp := add_pos hs ht
  have hsum : t / (s + t) + s / (s + t) = 1 := by
    rw [← add_div, add_comm t, div_self hp.ne']
  have hcancel : t / (s + t) * s = s / (s + t) * t := by ring
  have hm := hc hu hw (div_nonneg ht.le hp.le) (div_nonneg hs.le hp.le) hsum
  rwa [smul_add, smul_add, smul_smul, smul_smul, hcancel, smul_neg, add_add_add_comm,
    ← add_smul, hsum, one_smul, add_neg_cancel, add_zero] at hm

/-- Any convex set containing the feasible corners contains the cell. -/
theorem hull (hb : Bounded P) {S : Set (Fin n → ℚ)} (hc : Convex ℚ S)
    (corner : ∀ y, Feasible P y → Spans (active P y) → y ∈ S)
    (hx : Feasible P x) : x ∈ S := by
  generalize hsize : P.card - (active P x).card = r
  induction r using Nat.strong_induction_on generalizing x with
  | ind r ih =>
    by_cases hsp : Spans (active P x)
    · exact corner _ hx hsp
    unfold Spans at hsp
    push Not at hsp
    obtain ⟨v, hdir, hv⟩ := hsp
    have recStep : ∀ y, Feasible P y → active P x ⊂ active P y → y ∈ S := by
      intro y hy hsub
      have h1 := card_lt_card hsub
      have h2 : (active P y).card ≤ P.card := card_filter_le _ _
      exact ih _ (by omega : P.card - (active P y).card < r) hy rfl
    obtain ⟨s, hs, hu, hux⟩ := advance hb hx hv hdir
    obtain ⟨t, ht, hw, hwx⟩ := advance hb hx (neg_ne_zero.mpr hv)
      (fun p hp => by rw [dotProduct_neg, hdir p hp, neg_zero])
    exact between hc hs ht (recStep _ hu hux) (recStep _ hw hwx)

end Plane

end KVReads.Halfspace.Geometry
