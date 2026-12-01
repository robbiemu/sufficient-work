module

public import Mathlib.Algebra.BigOperators.Group.Finset.Basic
public import Mathlib.Analysis.Real.Sqrt
public import Mathlib.Data.Fintype.Basic
import Mathlib.Tactic

/-! Exact incremental evaluation of RefineKV's aggregate certificate. -/

@[expose] public section

open scoped BigOperators

namespace KVReads.RefineKV

/-- The retained mixed mass and the two remaining error coefficients. -/
structure Totals (R : Type*) where
  mass : R
  margin : R
  distortion : R
  deriving Repr, DecidableEq

namespace Totals

variable {R S : Type*}

def map (f : R → S) (t : Totals R) : Totals S :=
  ⟨f t.mass, f t.margin, f t.distortion⟩

/-- One expansion after the exact page mass is available. The arithmetic parameters
also let us execute the same expression with operation counting. -/
def updateWith (add sub : R → R → R) (t : Totals R)
    (approxMass exactMass margin distortion : R) : Totals R :=
  ⟨add t.mass (sub exactMass approxMass), sub t.margin margin,
    sub t.distortion distortion⟩

def update [Add R] [Sub R] (t : Totals R)
    (approxMass exactMass margin distortion : R) : Totals R :=
  t.updateWith (· + ·) (· - ·) approxMass exactMass margin distortion

/-- Evaluation of the normalized aggregate error bound from retained totals. -/
def boundWith (add mul div : R → R → R) (two : R) (t : Totals R) : R :=
  mul two (add (div t.margin (add t.mass t.margin)) (div t.distortion t.mass))

def bound [Add R] [Mul R] [Div R] [OfNat R 2] (t : Totals R) : R :=
  t.boundWith (· + ·) (· * ·) (· / ·) 2

def countBinary (op : R → R → R) (x y : R × ℕ) : R × ℕ :=
  (op x.1 y.1, x.2 + y.2 + 1)

/-- Count just the arithmetic in the update, starting with the known page mass
and cached inputs. -/
def countedUpdate [Add R] [Sub R] (t : Totals R)
    (approxMass exactMass margin distortion : R) : Totals R × ℕ :=
  let r := (t.map (·, 0)).updateWith (countBinary (· + ·)) (countBinary (· - ·))
    (approxMass, 0) (exactMass, 0) (margin, 0) (distortion, 0)
  (r.map Prod.fst, r.mass.2 + r.margin.2 + r.distortion.2)

theorem countedUpdate_eq [Add R] [Sub R] (t : Totals R) (a z m d : R) :
    t.countedUpdate a z m d = (t.update a z m d, 4) := rfl

def countedBound [Add R] [Mul R] [Div R] [OfNat R 2] (t : Totals R) : R × ℕ :=
  (t.map (·, 0)).boundWith (countBinary (· + ·)) (countBinary (· * ·))
    (countBinary (· / ·)) (2, 0)

theorem countedBound_eq [Add R] [Mul R] [Div R] [OfNat R 2] (t : Totals R) :
    t.countedBound = (t.bound, 5) := rfl

theorem bound_eq (t : Totals ℝ) :
    t.bound = 2 * (t.margin / (t.mass + t.margin) + t.distortion / t.mass) := rfl

/-- Larger mixed mass and smaller remaining coefficients yield a smaller bound. -/
theorem bound_le {old next : Totals ℝ}
    (hZ : 0 < old.mass) (hM : 0 ≤ next.margin) (hD : 0 ≤ next.distortion)
    (hMass : old.mass ≤ next.mass) (hMargin : next.margin ≤ old.margin)
    (hDistortion : next.distortion ≤ old.distortion) :
    next.bound ≤ old.bound := by
  have hZ' : 0 < next.mass := lt_of_lt_of_le hZ hMass
  have hOldSum : 0 < old.mass + old.margin := by linarith
  have hNewSum : 0 < next.mass + next.margin := by linarith
  have hMassTerm : next.margin / (next.mass + next.margin) ≤
      old.margin / (old.mass + old.margin) := by
    apply (div_le_div_iff₀ hNewSum hOldSum).2
    have h₁ := mul_le_mul_of_nonneg_right hMargin hZ.le
    have h₂ := mul_le_mul_of_nonneg_left hMass (hM.trans hMargin)
    nlinarith only [h₁, h₂]
  have hDistTerm : next.distortion / next.mass ≤ old.distortion / old.mass := by
    calc
      next.distortion / next.mass ≤ next.distortion / old.mass :=
        div_le_div_of_nonneg_left hD hZ hMass
      _ ≤ old.distortion / old.mass := div_le_div_of_nonneg_right hDistortion hZ.le
  rw [bound_eq, bound_eq]
  linarith

noncomputable def pageRisk (t : Totals ℝ) (m d : ℝ) : ℝ :=
  m / (t.mass + t.margin) + d / t.mass

def rankFactorWith (add div : R → R → R) (t : Totals R) : R :=
  div (add t.mass t.margin) t.mass

def rankScoresWith (add mul : R → R → R) (factor : R)
    (coefficients : List (R × R)) : List R :=
  coefficients.map fun (m, d) => add m (mul factor d)

/-- A fresh within-head ranking pass computes the multiplier once, then uses
only the retained page coefficients. -/
def rankPass [Add R] [Mul R] [Div R] (t : Totals R) (coefficients : List (R × R)) : List R :=
  rankScoresWith (· + ·) (· * ·) (t.rankFactorWith (· + ·) (· / ·)) coefficients

def countedRankPass [Add R] [Mul R] [Div R] (t : Totals R)
    (coefficients : List (R × R)) : List R × ℕ :=
  let factor := (t.map (·, 0)).rankFactorWith (countBinary (· + ·)) (countBinary (· / ·))
  let scores := rankScoresWith (countBinary (· + ·)) (countBinary (· * ·))
    (factor.1, 0) (coefficients.map fun (m, d) => ((m, 0), (d, 0)))
  (scores.map Prod.fst, factor.2 + (scores.map Prod.snd).sum)

theorem countedRankPass_eq [Add R] [Mul R] [Div R] (t : Totals R)
    (coefficients : List (R × R)) :
    t.countedRankPass coefficients = (t.rankPass coefficients, 2 + 2 * coefficients.length) := by
  have hCosts : (coefficients.map fun _ => (2 : ℕ)).sum = 2 * coefficients.length := by
    induction coefficients with
    | nil => rfl
    | cons c cs ih =>
      simp only [List.map_cons, List.sum_cons, List.length_cons, ih]
      omega
  simp only [countedRankPass, rankPass, rankScoresWith, rankFactorWith, map, countBinary,
    List.map_map, Function.comp_def, Nat.zero_add, Nat.add_zero, hCosts]

noncomputable def rankScore (t : Totals ℝ) (m d : ℝ) : ℝ :=
  m + ((t.mass + t.margin) / t.mass) * d

theorem rankPass_eq_map (t : Totals ℝ) (coefficients : List (ℝ × ℝ)) :
    t.rankPass coefficients = coefficients.map fun (m, d) => t.rankScore m d := rfl

/-- Re-ranking by cached coefficients is equivalent within a head. -/
theorem pageRisk_le_iff_rankScore_le (t : Totals ℝ)
    (hZ : 0 < t.mass) (hT : 0 < t.mass + t.margin) (m₁ d₁ m₂ d₂ : ℝ) :
    t.pageRisk m₁ d₁ ≤ t.pageRisk m₂ d₂ ↔
      t.rankScore m₁ d₁ ≤ t.rankScore m₂ d₂ := by
  have scale (m d : ℝ) : t.pageRisk m d * (t.mass + t.margin) = t.rankScore m d := by
    unfold pageRisk rankScore
    field_simp
  rw [← scale, ← scale]
  exact (mul_le_mul_iff_left₀ hT).symm

end Totals

/-- Per-head page data before choosing which prompt pages to expand. The suffix
mass is already exact and remains in every state. -/
structure PageTable (Page : Type*) where
  suffixMass : ℝ
  approxMass : Page → ℝ
  exactMass : Page → ℝ
  margin : Page → ℝ
  distortion : Page → ℝ

namespace PageTable

variable {Page : Type*} [Fintype Page] [DecidableEq Page]

noncomputable def gain (a : PageTable Page) (p : Page) : ℝ :=
  a.exactMass p - a.approxMass p

noncomputable def initialMass (a : PageTable Page) : ℝ :=
  a.suffixMass + ∑ p, a.approxMass p

/-- Sum the gains of the open pages and the error coefficients of closed pages. -/
noncomputable def totals (a : PageTable Page) (opened : Finset Page) : Totals ℝ :=
  ⟨a.initialMass + ∑ p ∈ opened, a.gain p,
    ∑ p ∈ Finset.univ \ opened, a.margin p,
    ∑ p ∈ Finset.univ \ opened, a.distortion p⟩

structure Valid (a : PageTable Page) : Prop where
  initialMass_pos : 0 < a.initialMass
  gain_nonneg : ∀ p, 0 ≤ a.gain p
  gain_le_margin : ∀ p, a.gain p ≤ a.margin p
  distortion_nonneg : ∀ p, 0 ≤ a.distortion p

omit [DecidableEq Page] in
theorem Valid.margin_nonneg {a : PageTable Page} (h : a.Valid) (p : Page) :
    0 ≤ a.margin p := (h.gain_nonneg p).trans (h.gain_le_margin p)

theorem totals_mass_pos {a : PageTable Page} (h : a.Valid) (opened : Finset Page) :
    0 < (a.totals opened).mass :=
  add_pos_of_pos_of_nonneg h.initialMass_pos (Finset.sum_nonneg fun p _ => h.gain_nonneg p)

theorem totals_insert (a : PageTable Page) (opened : Finset Page) {p : Page}
    (hp : p ∉ opened) :
    a.totals (insert p opened) =
      (a.totals opened).update (a.approxMass p) (a.exactMass p)
        (a.margin p) (a.distortion p) := by
  have hmem : p ∈ (Finset.univ \ opened) := by simp [hp]
  have hclosed : Finset.univ \ insert p opened = (Finset.univ \ opened).erase p := by
    ext j
    simp
  unfold totals Totals.update Totals.updateWith
  rw [Finset.sum_insert hp, hclosed, Finset.sum_erase_eq_sub hmem, Finset.sum_erase_eq_sub hmem]
  simp only [gain]
  congr 1
  ring

/-- Expansion cannot increase the mass with the closed-page margins included. -/
theorem totalMass_insert_le {a : PageTable Page} (h : a.Valid) (opened : Finset Page) {p : Page}
    (hp : p ∉ opened) :
    (a.totals (insert p opened)).mass + (a.totals (insert p opened)).margin ≤
      (a.totals opened).mass + (a.totals opened).margin := by
  rw [totals_insert a opened hp]
  have hg := h.gain_le_margin p
  unfold gain at hg
  change (a.totals opened).mass + (a.exactMass p - a.approxMass p) +
    ((a.totals opened).margin - a.margin p) ≤ _
  linarith

/-- The normalized certificate is twice the sum of the remaining per-page risks. -/
theorem bound_eq_sum_risks (a : PageTable Page) (opened : Finset Page) :
    (a.totals opened).bound =
      2 * ∑ p ∈ Finset.univ \ opened, (a.totals opened).pageRisk (a.margin p) (a.distortion p) := by
  unfold Totals.bound Totals.boundWith Totals.pageRisk
  rw [Finset.sum_add_distrib, ← Finset.sum_div, ← Finset.sum_div]
  rfl

/-- Opening more pages increases the mixed mass weakly and decreases both remaining sums weakly. -/
theorem totals_order_of_subset {a : PageTable Page} (h : a.Valid) {opened more : Finset Page}
    (hSub : opened ⊆ more) :
    (a.totals opened).mass ≤ (a.totals more).mass ∧
      (a.totals more).margin ≤ (a.totals opened).margin ∧
      (a.totals more).distortion ≤ (a.totals opened).distortion := by
  have hc : Finset.univ \ more ⊆ Finset.univ \ opened := Finset.sdiff_subset_sdiff_right _ hSub
  exact ⟨add_le_add_right
      (Finset.sum_le_sum_of_subset_of_nonneg hSub fun p _ _ => h.gain_nonneg p) _,
    Finset.sum_le_sum_of_subset_of_nonneg hc fun p _ _ => h.margin_nonneg p,
    Finset.sum_le_sum_of_subset_of_nonneg hc fun p _ _ => h.distortion_nonneg p⟩

theorem bound_antitone {a : PageTable Page} (h : a.Valid) {opened more : Finset Page}
    (hSub : opened ⊆ more) :
    (a.totals more).bound ≤ (a.totals opened).bound := by
  obtain ⟨hMass, hMargin, hDistortion⟩ := totals_order_of_subset h hSub
  exact Totals.bound_le (totals_mass_pos h opened)
    (Finset.sum_nonneg fun p _ => h.margin_nonneg p)
    (Finset.sum_nonneg fun p _ => h.distortion_nonneg p) hMass hMargin hDistortion

/-- The factor multiplying the cached distortion coefficient is nonincreasing
as more pages are opened. -/
theorem rankFactor_antitone {a : PageTable Page} (h : a.Valid) {opened more : Finset Page}
    (hSub : opened ⊆ more) :
    (a.totals more).rankFactorWith (· + ·) (· / ·) ≤
      (a.totals opened).rankFactorWith (· + ·) (· / ·) := by
  let old := a.totals opened
  let next := a.totals more
  obtain ⟨hMass, hMargin, _⟩ := totals_order_of_subset h hSub
  have hOldMargin : 0 ≤ old.margin := Finset.sum_nonneg fun p _ => h.margin_nonneg p
  have hOldMass := totals_mass_pos h opened
  have hNewMass := totals_mass_pos h more
  change (next.mass + next.margin) / next.mass ≤ (old.mass + old.margin) / old.mass
  apply (div_le_div_iff₀ hNewMass hOldMass).2
  nlinarith only [mul_le_mul_of_nonneg_right hMargin hOldMass.le,
    mul_le_mul_of_nonneg_left hMass hOldMargin]

/-- If leaving one page closed already fails, closing any superset fails too. -/
theorem singleton_closed_reject {a : PageTable Page} (h : a.Valid) {opened : Finset Page}
    {p : Page} (hp : p ∉ opened) {tolerance : ℝ}
    (hReject : tolerance < (a.totals (Finset.univ.erase p)).bound) :
    tolerance < (a.totals opened).bound := by
  refine hReject.trans_le (bound_antitone h ?_)
  intro q hq
  exact Finset.mem_erase.mpr ⟨fun hqp => hp (hqp ▸ hq), Finset.mem_univ q⟩

end PageTable
end KVReads.RefineKV
