module

public import KVReads.Halfspace.Geometry.Enumeration

/-!
# Operand widths at a reader node

The local height is computed on the actual rational and integer fields.
A single width schedule covers the normalized query, both evaluations of
a sign product, and every tested rectangular system, whether accepted or
rejected. The same product bounds apply to the writer's pair tests.
-/

@[expose] public section

namespace KVReads.Halfspace.Geometry

open Matrix Finset

variable {d t : ℕ}

def queryHeight (h : Header d) (Q : Key d) (T : ℤ) :=
  max (headerHeight h) (max (keyHeight Q) T.natAbs.log2)

/-- Each stage expands a positive width by a dimension-only factor. -/
def inputWidth (t : ℕ) := 8 * (t+1)
def productWidth (t : ℕ) := dotFactor 130 * inputWidth t
def solutionWidth (t : ℕ) := solveFactor 130 * productWidth t
def checkWidth (t : ℕ) := dotFactor 130 * solutionWidth t

theorem inputWidth_pos (t : ℕ) : 0 < inputWidth t := Nat.mul_pos (by decide) (Nat.succ_pos _)

theorem inputWidth_le (t : ℕ) : inputWidth t ≤ productWidth t :=
  Nat.le_mul_of_pos_left _ (dotFactor_pos _)

theorem productWidth_le (t : ℕ) : productWidth t ≤ solutionWidth t :=
  Nat.le_mul_of_pos_left _ (solveFactor_pos _)

theorem solutionWidth_le (t : ℕ) : solutionWidth t ≤ checkWidth t :=
  Nat.le_mul_of_pos_left _ (dotFactor_pos _)

theorem fits_query {Q : Key d} {T : ℤ} (hq : keyHeight Q ≤ t) (ht : T.natAbs.log2 ≤ t)
    (j : Fin (d+1)) : Fits (inputWidth t) (query Q T j) := by
  have he : T.natAbs ≤ 2^(t+1) := Nat.lt_log2_self.le.trans
    (Nat.pow_le_pow_right (by decide) (Nat.add_le_add_right ht 1))
  apply (query_width (key_of_height hq) he j).mono
  unfold inputWidth
  omega

theorem fits_vertex {u : Point d} (hu : pointHeight u ≤ t) (j : Fin (d+1)) :
    Fits (inputWidth t) (u j) :=
  (point_of_height hu j).mono (Nat.le_mul_of_pos_left _ (by decide : 0 < 8))

theorem fits_score {u : Point d} {k : Key d} (hd : d ≤ 128) (hk : keyHeight k ≤ t)
    (hu : ∀ j, Fits (inputWidth t) (u j)) : Fits (productWidth t) (form k u) := by
  apply Fits.dotProduct (by omega : d+1 ≤ 130) (inputWidth_pos _) _ hu
  intro j
  exact (fits_normal (key_of_height hk) j).mono (Nat.le_mul_of_pos_left _ (by decide : 0 < 8))

theorem fits_signProduct {u v : Point d} {k : Key d} (hd : d ≤ 128) (hk : keyHeight k ≤ t)
    (hu : ∀ j, Fits (inputWidth t) (u j)) (hv : ∀ j, Fits (inputWidth t) (v j)) :
    Fits (2 * productWidth t) (form k u * form k v) := by
  rw [two_mul]
  exact (fits_score hd hk hu).mul (fits_score hd hk hv)

theorem fits_cell_sign (h : Header d) (Q : Key d) (T : ℤ) (hd : d ≤ 128)
    {u : Point d} (hu : u ∈ h.vertices) {k : Key d} (hk : k ∈ h.sample) :
    Fits (2 * productWidth (queryHeight h Q T)) (form k u * form k (query Q T)) :=
  fits_signProduct hd ((keyHeight_sample hk).trans (le_max_left _ _))
    (fits_vertex ((pointHeight_vertex hu).trans (le_max_left _ _)))
    (fits_query ((le_max_left _ _).trans (le_max_right _ _))
      ((le_max_right _ _).trans (le_max_right _ _)))

/-- The exact matrices and vectors used by `simplexTest`. -/
structure SystemWidths (t : ℕ) (z : Point d) (c : Candidate d) : Prop where
  size : c.1 ≤ 130
  matrix : ∀ i j, Fits (inputWidth t) (augment c.2 i j)
  target : ∀ i, Fits (inputWidth t) (vecCons 1 z i)
  gram : ∀ i j, Fits (productWidth t) (((augment c.2)ᵀ * augment c.2) i j)
  rhs : ∀ i, Fits (productWidth t) (((augment c.2)ᵀ *ᵥ vecCons 1 z) i)
  coefficients : ∀ j, Fits (solutionWidth t) (solveTall (augment c.2) (vecCons 1 z) j)
  verification : ∀ i, Fits (checkWidth t)
    ((augment c.2 *ᵥ solveTall (augment c.2) (vecCons 1 z)) i)

/-- Even the candidates preceding the first success have bounded operands. -/
theorem candidate_widths (h : Header d) (Q : Key d) (T : ℤ) (hd : d ≤ 128)
    (c : Candidate d) (hc : c ∈ candidates (cell h (query Q T))) :
    SystemWidths (queryHeight h Q T) (query Q T) c := by
  obtain ⟨r, p⟩ := c
  obtain ⟨hr, hp⟩ := mem_candidates.mp hc
  let H := queryHeight h Q T
  have hn : d+2 ≤ 130 := by omega
  have hw : ∀ i j, Fits (inputWidth H) (augment p i j) := by
    intro i j
    refine Fin.cases (Fits.one _) (fun l => ?_) i
    exact fits_vertex ((pointHeight_vertex (mem_cell.mp (hp j)).1).trans (le_max_left _ _)) l
  have hb : ∀ i, Fits (inputWidth H) (vecCons 1 (query Q T) i) := by
    intro i
    refine Fin.cases (Fits.one _) (fun l => ?_) i
    exact fits_query ((le_max_left _ _).trans (le_max_right _ _))
      ((le_max_right _ _).trans (le_max_right _ _)) l
  have ht := Fits.tall hn (hr.trans hn) (inputWidth_pos _) hw hb
  refine ⟨hr.trans hn, hw, hb, Fits.gram hn (inputWidth_pos _) hw,
    Fits.mulVec hn (inputWidth_pos _) (fun i k => hw k i) hb, ht, ?_⟩
  have hs := (inputWidth_le H).trans (productWidth_le H)
  exact Fits.mulVec (hr.trans hn) ((inputWidth_pos H).trans_le hs)
    (fun i j => (hw i j).mono hs) ht

end KVReads.Halfspace.Geometry
