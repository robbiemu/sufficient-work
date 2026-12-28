module

public import CalibrationInformation.Normal.Upper.Sites
public import CalibrationInformation.Normal.Upper.Sum

/-! A book is the union of the aligned baseline sites paired with their
enclosing gain word. Subadditivity covers all overlaps and relabellings.
The integer cardinality is bounded by the floor of the total mass. -/

@[expose] public section

namespace CalibrationInformation.Normal.Upper

open Finset

noncomputable def byShift (sorted t : Bool) (b : Bin) (s : ℕ) : Finset Snapshot :=
  (wordSet sorted (face b) topDigit).biUnion (wordBook t b s)

noncomputable def byBin (sorted t : Bool) (b : Bin) : Finset Snapshot :=
  (Icc (left b) (right b)).biUnion (byShift sorted t b)

noncomputable def book (sorted t : Bool) : Finset Snapshot := univ.biUnion (byBin sorted t)

-- Preserve the symbolic enclosing cube when eliminating its membership proofs.
attribute [local irreducible] wordSet

theorem book_covers (sorted t : Bool) : Covers t sorted (book sorted t) := by
  intro x hx π hm
  obtain ⟨s,hs,w,hw,hg,low,high⟩ := enclosing hx sorted π hm
  obtain ⟨b,hl,hr,hface⟩ := covers_shifts hs
  rw [← hface] at hw low high
  simp only [book,byBin,byShift,mem_biUnion,mem_univ,true_and,mem_Icc]
  exact ⟨b,s,⟨hl,hr⟩,w,hw,fits_word hx π b s w hg ⟨low,high⟩⟩

private theorem scaled_union {ι α : Type*} [DecidableEq α] (s : Finset ι) (f : ι → Finset α)
    (cost : ℤ) (hc : 0 ≤ cost) :
    cost*((s.biUnion f).card : ℤ) ≤ ∑ i ∈ s, cost*((f i).card : ℤ) := by
  rw [← mul_sum, ← Nat.cast_sum]
  exact mul_le_mul_of_nonneg_left (Int.ofNat_le.mpr card_biUnion_le) hc

theorem book_card (sorted t : Bool) (hf : MomentFormula sorted) :
    (book sorted t).card ≤ capacity sorted t := by
  have ht : 0 ≤ tick := by decide
  have step (b : Bin) (s : ℕ) (hs : s ∈ Icc (left b) (right b)) :
      tick*((byShift sorted t b s).card : ℤ) ≤ ∑ w ∈ wordSet sorted (face b) topDigit,
        (allocation t b).atWord s w := by
    have h := mem_Icc.mp hs
    exact (scaled_union _ (wordBook t b s) tick ht).trans
      (sum_le_sum fun w _ ↦ word_card t b h.1 h.2 w)
  have bin (b : Bin) :
      (2*tick)*((byBin sorted t b).card : ℤ) ≤ groupMass b (allocation t b) (moments sorted (face b)) := by
    rw [moments_eq,← hf,← summed_bin,mul_assoc]
    exact mul_le_mul_of_nonneg_left ((scaled_union _ (byShift sorted t b) tick ht).trans
      (sum_le_sum fun s hs ↦ step b s hs)) (by decide)
  have h : (2*tick)*((book sorted t).card : ℤ) ≤ doubledMass sorted t :=
    (scaled_union _ (byBin sorted t) (2*tick) (by decide)).trans (sum_le_sum fun b _ ↦ bin b)
  unfold capacity
  norm_num [tick] at h ⊢
  omega

end CalibrationInformation.Normal.Upper
