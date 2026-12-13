module

public import KVReads.Li.Marks.Tariff
public import KVReads.Li.Marks.Tails

/-!
# Executing the retries

A finite observation is given the precision at which to start and the
number of available attempts. It short-circuits on the first success.
Even an exhausted observation reports the total charge for its failed
attempts. A successful observation always includes those earlier debits.
-/

@[expose] public section

open MeasureTheory Set

namespace KVReads.Li.Marks

variable {m H p d : ℕ} {c : ℚ} {z : Seed m}
  {box : Boxes m H} {cut : Fin m → Fin H → ℝ}

/-- In every branch the attempt result determines the charged dimensions.
A retry keeps both its input streams and the price of failed work. -/
def observe (c : ℚ) (p d : ℕ) (box : Boxes m H) (x : Bits m) :
    ℕ → ℕ → Option (Report m H) × ℕ
  | _, 0 => (none, 0)
  | r, fuel+1 =>
    let result := attempt c box x r
    let fee := charge m H p d r (counts result).rows
    match result with
    | some (a,_) => (some a, fee)
    | none =>
      let later := observe c p d box x (r+1) fuel
      (later.1, fee + later.2)

/-- The bounded observation of the bit reader, starting from attempt zero. -/
def run (c : ℚ) (p d : ℕ) (box : Boxes m H) (x : Bits m) (fuel : ℕ) :
    Option (Receipt m H) :=
  let out := observe c p d box x 0 fuel
  out.1.map fun a => ⟨a, out.2⟩

theorem exhausted (c : ℚ) (p d : ℕ) (box : Boxes m H) (x : Bits m) (r k : ℕ)
    (hf : ∀ i < k, attempt c box x (r+i) = none) :
    observe c p d box x r k = (none, ∑ i ∈ Finset.range k, charge m H p d (r+i) m) := by
  induction k generalizing r with
  | zero => simp [observe]
  | succ k ih =>
    have hh := hf 0 (by omega)
    have ht := ih (r+1) (fun i hi => by
      rw [show r + 1 + i = r + (i+1) by omega]
      exact hf _ (by omega))
    rw [observe, Nat.add_zero] at *
    simp only [hh, counts, ht, Finset.sum_range_succ', Nat.add_zero, Nat.add_assoc,
      Nat.add_comm 1, Nat.add_comm (charge m H p d r m)]

private theorem observed (c : ℚ) (p d : ℕ) (box : Boxes m H) (x : Bits m)
    (r k fuel : ℕ) (a : Report m H) (g : ℕ)
    (hf : ∀ i < k, attempt c box x (r+i) = none)
    (hs : attempt c box x (r+k) = some (a,g)) (hk : k < fuel) :
    observe c p d box x r fuel =
      (some a, (∑ i ∈ Finset.range k, charge m H p d (r+i) m) +
        charge m H p d (r+k) a.proposals.card) := by
  induction k generalizing r fuel with
  | zero =>
    cases fuel with
    | zero => omega
    | succ fuel =>
      simp only [Nat.add_zero] at hs
      simp [observe, hs, counts]
  | succ k ih =>
    cases fuel with
    | zero => omega
    | succ fuel =>
      have hh := hf 0 (by omega)
      simp only [Nat.add_zero] at hh
      have ht := ih (r+1) fuel (fun i hi => by
        rw [show r + 1 + i = r + (i+1) by omega]
        exact hf _ (by omega)) (by rwa [show r + 1 + k = r + (k+1) by omega]) (by omega)
      rw [observe, hh, Finset.sum_range_succ']
      simp only [counts, ht, Nat.add_zero, Nat.add_assoc, Nat.add_comm 1]
      congr 1
      omega

/-- On success at precision index k, the first k attempts have all been
billed. The last debit uses the run's actual proposal count. -/
def bill (m H p d k n : ℕ) :=
  (∑ i ∈ Finset.range k, charge m H p d i m) + charge m H p d k n

theorem run_after (c : ℚ) (p d : ℕ) (box : Boxes m H) (x : Bits m)
    (k : ℕ) (a : Report m H) (g : ℕ) (hf : ∀ i < k, attempt c box x i = none)
    (hs : attempt c box x k = some (a,g)) :
    ∀ fuel ≥ k+1, run c p d box x fuel = some ⟨a, bill m H p d k a.proposals.card⟩ := by
  intro fuel h
  have ho := observed c p d box x 0 k fuel a g (by simpa) (by simpa) h
  simp [run, ho, bill]

theorem bill_covers (m H p d k n : ℕ) : 1 + m*n ≤ bill m H p d k n :=
  (charge_covers m H p d k n).trans (Nat.le_add_left _ _)

private theorem charge_rows (m H p d k : ℕ) {n : ℕ} (hn : n ≤ m) :
    charge m H p d k n ≤ charge m H p d k m := by
  unfold charge
  gcongr

private theorem charge_later (m H p d k : ℕ) :
    charge m H p d 0 m ≤ charge m H p d k m := by
  unfold charge rate width
  gcongr
  omega

/-- The charge on a failed first pass and the charge on the eventual
success can both be covered by the shifted full-block retry sum. -/
theorem bill_le (m H p d k n : ℕ) (hn : n ≤ m) :
    bill m H p d k n ≤ charge m H p d 0 n +
      2 * ∑ i ∈ Finset.range k, charge m H p d (i+1) m := by
  cases k with
  | zero => simp [bill]
  | succ k =>
    rw [bill, Finset.sum_range_succ', Finset.sum_range_succ]
    have ha := charge_rows m H p d (k+1) hn
    have hb := charge_later m H p d (k+1)
    omega

theorem first_success (hv : Valid c p cut box) (hz : Coupled c z)
    (hclear : ∃ r, z ∉ bad c box r) (d : ℕ) :
    ∃ k, (∀ j < k, z ∈ bad c box j) ∧
      ∀ fuel ≥ k+1, run c p d box (digits z) fuel =
        some ⟨target c cut z, bill m H p d k (target c cut z).proposals.card⟩ := by
  classical
  have success : ∃ r, attempt c box (digits z) r = some (target c cut z, requests c z) := by
    obtain ⟨r,hr⟩ := hclear
    exact ⟨r, (attempt_spec hv hz r).resolve_right fun h => hr h.2⟩
  let k := Nat.find success
  have before (j : ℕ) (hj : j < k) : attempt c box (digits z) j = none ∧ z ∈ bad c box j :=
    (attempt_spec hv hz j).resolve_left (Nat.find_min success hj)
  exact ⟨k, fun j hj => (before j hj).2, run_after c p d box (digits z) k _ _
    (fun j hj => (before j hj).1) (Nat.find_spec success)⟩

end KVReads.Li.Marks
