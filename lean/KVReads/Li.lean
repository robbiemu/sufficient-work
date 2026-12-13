module

public import KVReads.Li.Reader.Writer
public import KVReads.Li.Reader.Raised
public import KVReads.Li.Reader.Blocks
public import KVReads.Li.Cost.Asymptotic

/-!
# Certified candidate generation for Li's sparse attention sample

The writer is publish and the single executable reader is query. Its
only policies are a supplied grid and a paid starting threshold.
Theorems 1 and 2 below take the original arrays. In both, the quantified
writer tape precedes the live query, and the query precedes the fresh
bits in the probability statements. See Li.md for the paper correspondence.
-/

@[expose] public section

open scoped ENNReal

namespace KVReads.Li

open Filter Asymptotics

variable {B m H b : ℕ} [NeZero B] [NeZero m] [NeZero H]

/-- Theorem 1. Buy the block maxima, freeze a supplied rational grid,
and couple all reports to one independent mark per original address.
Supplied.agreement states exact membership and zero missed weight.
Certified.skips gives the probability of an empty block. Certified.polynomial
bounds the whole grid, even when a caller reads only some replies. -/
theorem joint_retrieval (K : Keys B m) (hk : ∀ a, Index.Fits b (K a)) :
    WriterPaid b K ∧ ∀ (x : Writer B m) (Q : Queries H) (R : Window B m)
      (V : Values B m) (t : Fin H → ℚ),
      (∀ h, Index.Fits b (Q h)) → (∀ h, 0 < t h) →
      let db := publish b K x
      source db = K ∧ Supplied db Q R V t := by
  refine ⟨writer_paid hk, ?_⟩
  intro x Q R V t hq ht db
  have original_keys : source db = K := original b K x
  have fits : ∀ a, Index.Fits b (source db a) := by rwa [original_keys]
  have call := certified (f := .supplied t) fits hq ht R V
  exact ⟨original_keys, supplied call ht⟩

/-- Corollary to Theorem 1. If every supplied threshold is at least
the paid choice at the same test position, the entire grid fits the
same growth bound. The width schedule here includes threshold bits.
This corollary gives no accuracy promise for those larger levels. -/
theorem supplied_growth (H W : ℕ) [NeZero H] {width : ℕ → ℕ} (hw : Halfspace.Polylog width) :
    let L := fun m => Cost.paidLimit (m^2) m H (width m) W
    L =o[atTop] (fun m : ℕ => (m:ℝ)^3) ∧
    ∀ (m : ℕ) [NeZero m] (b : ℕ) (K : Keys (m^2) m) (x : Writer (m^2) m)
      (Q : Queries H) (R : Window (m^2) m) (V : Values (m^2) m) (t : Fin H → ℚ),
      (∀ a, Index.Fits b (K a)) → (∀ h, Index.Fits b (Q h)) → (∀ h, 0 < t h) →
      b + (Policy.supplied t).bits ≤ width m → (addresses R).card ≤ W →
      let db := publish b K x
      Raised db Q t → Supplied db Q R V t ∧
        expectedLines db Q R V (.supplied t) ≤ expectedWork db Q R V (.supplied t) ∧
        expectedWork db Q R V (.supplied t) ≤ ENNReal.ofReal (L m) := by
  refine ⟨Cost.paid_sublinear H W hw, ?_⟩
  intro m _ b K x Q R V t hk hq ht hd hR db raised
  have c := ((joint_retrieval K hk).2 x Q R V t hq ht).2
  exact ⟨c, c.lines, c.raised_cost raised hd hR⟩

/-- Theorem 2, finite part. Select one threshold per head from the
purchased maxima before sampling. OneLevel.budget controls proposals.
OneLevel.blocks bounds the number of blocks needing local tests.
OneLevel.accuracy applies to the actual returned FP32 words, with
nontermination counted as failure and one budget for the whole call. -/
theorem paid_start (K : Keys B m) (hk : ∀ a, Index.Fits b (K a)) :
    WriterPaid b K ∧ ∀ (x : Writer B m) (Q : Queries H) (R : Window B m)
      (V : Values B m), (∀ h, Index.Fits b (Q h)) →
      let db := publish b K x
      source db = K ∧ OneLevel db Q R V ∧
        law B m (failure db Q R V) < ENNReal.ofReal (1/20) := by
  refine ⟨writer_paid hk, ?_⟩
  intro x Q R V hq db
  have original_keys : source db = K := original b K x
  have fits : ∀ a, Index.Fits b (source db a) := by rwa [original_keys]
  have call := certified (f := .paid) fits hq trivial R V
  have issued := oneLevel call
  exact ⟨original_keys, issued, issued.five_percent⟩

/-- Theorem 2, growth part. One sublinear bound works for all histories
at the stated widths and all windows of at most W rows. The exponent
comes from summing m² integer searches of length m. -/
theorem paid_growth (H W : ℕ) [NeZero H] {width : ℕ → ℕ} (hw : Halfspace.Polylog width) :
    let L := fun m => Cost.paidLimit (m^2) m H (width m) W
    L =o[atTop] (fun m : ℕ => (m:ℝ)^3) ∧
    (∃ a : ℝ, L =O[atTop] fun m : ℕ =>
      ((m:ℝ)^3)^(1 - 1 / 1500000 : ℝ) * (Real.log (m:ℝ))^a) ∧
    ∀ (m : ℕ) [NeZero m] (K : Keys (m^2) m) (x : Writer (m^2) m)
      (Q : Queries H) (R : Window (m^2) m) (V : Values (m^2) m),
      (∀ a, Index.Fits (width m) (K a)) → (∀ h, Index.Fits (width m) (Q h)) →
      (addresses R).card ≤ W →
      let db := publish (width m) K x
      OneLevel db Q R V ∧
      expectedLines db Q R V .paid ≤ expectedWork db Q R V .paid ∧
      expectedWork db Q R V .paid ≤ ENNReal.ofReal (L m) := by
  refine ⟨Cost.paid_sublinear H W hw, Cost.paid_bigO H W hw, ?_⟩
  intro m _ K x Q R V hk hq hR
  have c := ((paid_start K hk).2 x Q R V hq).2.1
  exact ⟨c, c.lines, c.paid W hR⟩

end KVReads.Li
