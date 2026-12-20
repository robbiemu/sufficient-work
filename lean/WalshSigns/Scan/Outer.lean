module

public import WalshSigns.Scan.Outer.Peak
public import WalshSigns.Scan.Outer.Work

/-! # Outer walk at the stated peak threshold

The direction routine is called on the two prepared integer tables and
normalized weights. The same output sign vector is used across the whole
bank. See `execute_calls` and `execute_work_le` for the costs of this run.
-/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan.Outer

open CappedEnergy

/-- The deterministic walk on a normalized bank, including rows of energy zero. -/
theorem run_spec {m d : ℕ} (hm : 0 < m) (hd : 0 < d) {p : Params} (hp : p.Valid m d)
    {A : Table d} (hA : ∀ i j, IsSign (A i j)) {u : Bank m d} (hu : ∀ i, energy (u i) ≤ 1)
    {choose : Oracle m d} (good : Good choose A p) :
    (∀ j, IsSign (run p choose u j)) ∧
    ∀ i k, |∑ j, A k j * u i j * run p choose u j| < p.lam - Real.log (4 / 3) / p.lam := by
  obtain ⟨hi, hpot⟩ := execute_spec hp hm hd hA hu good
  exact ⟨hi.endpoints hp hd hpot, hi.margin hp hm hd hA hu hpot⟩

end WalshSigns.Scan.Outer
