module

public import KVReads.Li.Grid.Raised
public import KVReads.Li.Reader.Supplied

/-! # An explicit sublinear regime for supplied grids

All supplied tests are priced, including repeat queries at different
levels. The sum of the two declared widths absorbs the grid input. -/

@[expose] public section

open scoped ENNReal

namespace KVReads.Li

open Finset
open Halfspace (precision)

variable {B m H b d : ℕ}

theorem Cost.width_mono {e : ℕ} (hd : b + e ≤ d) (B m H W : ℕ) :
    limit B m H b e W (1 + H * (sampleBudget H:ℝ)) ≤ paidLimit B m H d W := by
  have hb : b ≤ d := by omega
  have hw : tariffBits B m H b e ≤ tariffBits B m H d 0 := by
    unfold tariffBits operandBits
    omega
  have ht := Index.queryConstant_nonneg H
  have hm := Marks.geometric_nonneg degree
  dsimp only [paidLimit, limit, sampleLimit, Index.queryLimit, overhead, Marks.base]
  gcongr

variable [NeZero B] [NeZero m] [NeZero H] {db : Cache b B m} {Q : Queries H}
  {R : Window B m} {V : Values B m} {t : Fin H → ℚ}

/-- Compare with the paid threshold at these same test positions. -/
def Raised (db : Cache b B m) (Q : Queries H) (t : Fin H → ℚ) :=
  ∀ h, (prepare db Q .paid).threshold h ≤ t h

omit [NeZero H] in
theorem raised_of_large (hp : Ready db Q .paid (prepare db Q .paid))
    (ht : ∀ h, 3*(B:ℚ)/sampleBudget H ≤ t h) : Raised db Q t := by
  intro h
  rw [Plan.threshold, hp.paid]
  exact (hp.sound.raised_example h).trans (ht h)

theorem Supplied.raised_budget (c : Supplied db Q R V t) (ht : Raised db Q t) :
    Cost.capTotal (prepare db Q (.supplied t)) ≤ 1 + H * (sampleBudget H:ℝ) := by
  let v := (prepare db Q (.supplied t)).summary
  let g := (prepare db Q (.supplied t)).grid
  have hv := c.ready.sound
  have he (h) : (paidLevel v h).threshold (precision (B*m)) ≤
      (g h).threshold (precision (B*m)) := by
    change _ ≤ (prepare db Q (.supplied t)).threshold h
    rw [c.requested]
    have e : (prepare db Q .paid).grid = paidLevel v := freeze_paid m v
    simpa only [Plan.threshold, e] using ht h
  exact (sum_le_sum fun j _ => (Rat.cast_le (K := ℝ)).mpr
    (Grid.cap_antitone hv.paid_valid c.ready.valid he j)).trans (Grid.budget hv)

theorem Supplied.raised_cost (c : Supplied db Q R V t) (ht : Raised db Q t)
    (hd : b + (Policy.supplied t).bits ≤ d) {W : ℕ} (hR : (addresses R).card ≤ W) :
    expectedWork db Q R V (.supplied t) ≤ ENNReal.ofReal (Cost.paidLimit B m H d W) := by
  refine c.work.trans (ENNReal.ofReal_le_ofReal ?_)
  exact (Cost.monotone (c.raised_budget ht) hR B m H b _).trans (Cost.width_mono hd B m H W)

end KVReads.Li
