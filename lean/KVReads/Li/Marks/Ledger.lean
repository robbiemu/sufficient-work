module

public import KVReads.Li.Marks.Run
public import KVReads.Li.Marks.Slots

/-!
# Adding the debits of reached attempts

`tally` folds a charge over exactly the prefix of precision attempts
ending at the first successful result or observation limit. Summing
the actual debits recovers the executable's fee, including when the
observation is too short to issue a result.
-/

@[expose] public section

namespace KVReads.Li.Marks

variable {m H p d : ℕ} {c : ℚ} {z : Seed m}
  {box : Boxes m H} {cut : Fin m → Fin H → ℝ}

def tally (c : ℚ) (box : Boxes m H) (x : Bits m) (fee : ℕ → Counts → ℕ) :
    ℕ → ℕ → ℕ
  | _, 0 => 0
  | r, fuel+1 =>
    let result := attempt c box x r
    let here := fee r (counts result)
    if result.isSome then here else here + tally c box x fee (r+1) fuel

theorem observe_debits (c : ℚ) (p d : ℕ) (box : Boxes m H) (x : Bits m)
    (r fuel : ℕ) :
    (observe c p d box x r fuel).2 =
      tally c box x (fun i k => charge m H p d i k.rows) r fuel := by
  induction fuel generalizing r with
  | zero => rfl
  | succ fuel ih =>
    cases h : attempt c box x r with
    | none => simp [observe, tally, h, ih]
    | some v => simp [observe, tally, h]

theorem tally_mono (c : ℚ) (box : Boxes m H) (x : Bits m)
    {a b : ℕ → Counts → ℕ}
    (h : ∀ r, let k := counts (attempt c box x r)
              a r k ≤ b r k) (r fuel : ℕ) :
    tally c box x a r fuel ≤ tally c box x b r fuel := by
  induction fuel generalizing r with
  | zero => exact le_rfl
  | succ fuel ih =>
    rw [tally, tally]
    split
    · exact h r
    · exact Nat.add_le_add (h r) (ih _)

/-- Even an inconclusive observation has a debit. The prefix column
charges a fresh read for each repeated bit on every retry. -/
theorem observed_work (hv : Valid c p cut box) (hd : 4 ≤ d) (hz : Coupled c z)
    (r fuel : ℕ) :
    let bits := tally c box (digits z) (fun i k => k.fairBits m i) r fuel
    let work := tally c box (digits z) (fun i k => k.budget m H p d i) r fuel
    bits ≤ work ∧ work ≤ (observe c p d box (digits z) r fuel).2 := by
  rw [observe_debits]
  exact ⟨tally_mono _ _ _ (fun i => (pass_bill hv hd hz i).1) _ _,
    tally_mono _ _ _ (fun i => (pass_bill hv hd hz i).2) _ _⟩

/-- At any successful fuel bound the charged result includes the gap
and mark prefixes, box calls, list work, and previously failed attempts. -/
theorem receipt_work (hv : Valid c p cut box) (hd : 4 ≤ d) (hz : Coupled c z)
    {fuel : ℕ} {a : Receipt m H} (ha : run c p d box (digits z) fuel = some a) :
    let bits := tally c box (digits z) (fun i k => k.fairBits m i) 0 fuel
    let work := tally c box (digits z) (fun i k => k.budget m H p d i) 0 fuel
    bits ≤ work ∧ work ≤ a.fee := by
  obtain ⟨out, _, rfl⟩ := Option.map_eq_some_iff.mp ha
  exact observed_work hv hd hz _ _

/-- Sum the meters of the reached gap calls with the allowances for
their prefixes, delivered rows, and sparse list operations. -/
theorem receipt_reached (hv : Valid c p cut box) (hd : 4 ≤ d) (hz : Coupled c z)
    {fuel : ℕ} {a : Receipt m H} (ha : run c p d box (digits z) fuel = some a) :
    let bits := tally c box (digits z) (fun i _ => prefixReads c (digits z) i) 0 fuel
    let work := tally c box (digits z) (fun i _ => reachedWork c H p d (digits z) i) 0 fuel
    bits ≤ work ∧ work ≤ a.fee := by
  refine ⟨tally_mono _ _ _ (fun i => (reached_le hv hd hz i).1) _ _, ?_⟩
  apply le_trans _ (receipt_work hv hd hz ha).2
  exact tally_mono _ _ _ (fun i => (reached_le hv hd hz i).2) _ _

end KVReads.Li.Marks
