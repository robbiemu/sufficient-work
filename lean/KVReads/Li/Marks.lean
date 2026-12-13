module

public import KVReads.Li.Marks.Expectation
public import KVReads.Li.Marks.Ledger

/-!
# Joint retrieval from a single paid block cap

The executable `run` takes only the rational cap, precision and tariff
parameters, a rational box program, and addressed bits. The independent
source has the joint prefix law `fair_prefixes`; `tape_preserving`
identifies the complete product tape on original row IDs. All tests are
resolved using the same mark at a row. The eventual receipt contains
all earlier retry charges.
-/

@[expose] public section

open MeasureTheory
open scoped ENNReal

namespace KVReads.Li.Marks

variable {m H p d : ℕ} {c : ℚ} {cut : Fin m → Fin H → ℝ} {box : Boxes m H}

/-- Every precision reached by a finite observation has its own prefix
and operation allowance. An insufficient observation also pays for
all its attempts, as specified by `exhausted`. -/
structure Covered (c : ℚ) (p d : ℕ) (box : Boxes m H) (x : Bits m) : Prop where
  pass : ∀ r, let k := counts (attempt c box x r)
              k.fairBits m r ≤ k.budget m H p d r ∧
              k.budget m H p d r ≤ charge m H p d r k.rows
  reservation : ∀ r, let k := counts (attempt c box x r)
                     (slots c x r).length ≤ k.gaps ∧ delivered c x r ≤ k.rows
  receipt : ∀ fuel a, run c p d box x fuel = some a →
    let bits := tally c box x (fun i _ => prefixReads c x i) 0 fuel
    let work := tally c box x (fun i _ => reachedWork c H p d x i) 0 fuel
    bits ≤ work ∧ work ≤ a.fee

/-- The first decisive pass fixes the receipt for all larger fuel bounds.
The bound includes every failed earlier attempt. -/
theorem paid_run (hv : Valid c p cut box) (hd : 4 ≤ d) :
    ∀ᵐ z ∂source m, Covered c p d box (digits z) ∧
      ∃ f r, (∀ fuel ≥ f, run c p d box (digits z) fuel = some r) ∧
        Correct c cut (tape c z) r ∧ (r.fee:ℝ≥0∞) ≤ majorant c p d box z := by
  filter_upwards [ae_coupled m hv.positive hv.unit, ae_clear hv] with z hz clear
  obtain ⟨k, before, hs⟩ := first_success hv hz clear d
  have covered : Covered c p d box (digits z) :=
    ⟨pass_bill hv hd hz, reservations hv hz, fun _ _ ha => receipt_reached hv hd hz ha⟩
  refine ⟨covered, k+1, _, hs, ?_, bill_le_majorant hz cut before p d⟩
  exact correct_of_target hv hz _ (bill_covers _ _ _ _ _ _)

/-- Joint sample IDs for every test with a measurable expected-work
bound on the very same finite-bit execution. -/
theorem sampling (hv : Valid c p cut box) (hd : 4 ≤ d) :
    ∃ U : Seed m → ℝ≥0∞, Measurable U ∧
      (∫⁻ z, U z ∂source m) ≤ ENNReal.ofReal (limit m H p d c) ∧
      ∀ᵐ z ∂source m, ∃ f r, (∀ fuel ≥ f, run c p d box (digits z) fuel = some r) ∧
        Correct c cut (tape c z) r ∧ (r.fee:ℝ≥0∞) ≤ U z :=
  ⟨majorant c p d box, majorant_measurable hv d, expected_majorant hv d,
    (paid_run hv hd).mono fun _ h => h.2⟩

end KVReads.Li.Marks
