module

public import KVReads.Halfspace.Reader.Packet
public import KVReads.Halfspace.Reader
public import KVReads.Halfspace.Tree.RangeCost

/-!
# Paying the range reader on exactly the reached cutoffs

A probe pays for every traversed page and every inspected record, even
if the same backing line has already been read. The final bound adds the
arithmetic and control bill of the same head. No execution-time access to
the source, the work bound or a certificate is required.
-/

@[expose] public section

namespace KVReads.Halfspace

variable {n d b : ℕ} {K V : Fin n → Fin d → ℤ}

noncomputable def headConstant : ℝ :=
  (1+(fanout:ℝ)) * 100 * Forest.forestConstant * rangeConstant + localConstant

theorem headConstant_nonneg : 0 ≤ headConstant := by
  have := Forest.forestConstant_pos
  unfold headConstant
  positivity

noncomputable def headLimit (n b : ℕ) : ℝ :=
  headConstant * (n:ℝ)^alpha * ((queryBits n b+1 : ℕ):ℝ)^6

/-- Keep the dimension-only constants symbolic. In particular there is
no assumption that they are small compared to `n`. -/
private theorem total_bound {ranges rest visits inspections calls c l f w : ℕ} {v : ℝ}
    (hn : 0 < n) (hw : 1 ≤ w) (hv : 0 ≤ v)
    (hi : ranges ≤ (visits + inspections) * (c * w^3)) (hl : rest ≤ l * w^6)
    (hc : calls ≤ 100*w) (hs : inspections ≤ f * visits)
    (hp : (visits:ℝ) ≤ calls * (v * (n:ℝ)^alpha)) :
    ((ranges + rest : ℕ):ℝ) ≤
      ((1+(f:ℝ))*100*v*c + l) * (n:ℝ)^alpha * (w:ℝ)^6 := by
  have h : (visits:ℝ) ≤ 100*w * (v * (n:ℝ)^alpha) :=
    hp.trans (mul_le_mul_of_nonneg_right (by exact_mod_cast hc) (by positivity))
  have hu : visits + inspections ≤ (1+f) * visits := by
    rw [add_mul, one_mul]
    exact Nat.add_le_add le_rfl hs
  have h4 : (w:ℝ)^4 ≤ (w:ℝ)^6 := pow_le_pow_right₀ (by exact_mod_cast hw) (by decide)
  rw [Nat.cast_add, add_mul, add_mul]
  apply add_le_add
  · have h' : (ranges:ℝ) ≤ (1+(f:ℝ))*visits * (c*(w:ℝ)^3) := by
      exact_mod_cast hi.trans (Nat.mul_le_mul_right _ hu)
    calc
      _ ≤ (1+(f:ℝ))*(100*w * (v*(n:ℝ)^alpha)) * (c*(w:ℝ)^3) := by
        exact h'.trans (by gcongr)
      _ = (1+(f:ℝ))*100*v*c * (n:ℝ)^alpha * (w:ℝ)^4 := by ring
      _ ≤ _ := mul_le_mul_of_nonneg_left h4 (by positivity)
  · have h' : (rest:ℝ) ≤ l * (w:ℝ)^6 := by exact_mod_cast hl
    exact h'.trans (mul_le_mul_of_nonneg_right
      (le_mul_of_one_le_right (by positivity) (one_le_potential hn)) (by positivity))

/-- The actual adaptive trace and its counters, together with one bill
covering bit work and aligned transfers before staging. -/
structure Billed (f : Forest K V 0 n) (Q : Fin d → ℤ) (b : ℕ) (r : Receipt d) : Prop where
  keyBits : keyWidth K ≤ b
  trace : Tally.Traced (f.read Q) (queryBits n b) r.tally
  counters : Counters n b r
  index : r.tally.cost (f.charge Q) ≤ r.tally.units * rangeUnit (queryBits n b)
  localWork : r.localWork n b ≤ localConstant * (queryBits n b+1)^6
  total : (r.work n b (f.charge Q) : ℝ) ≤ headLimit n b

theorem forest_bill {f : Forest K V 0 n} (ok : f.Published) (Q : Fin d → ℤ)
    (hn : 0 < n) (hd : d ≤ 128) (hr : InRange (fun i => dot Q (K i)) b)
    (hk : keyWidth K ≤ b) (hq : width Q ≤ b)
    (hv : ∀ i j, (V i j).natAbs ≤ 255 * 2^253) :
    Billed f Q b (forestHead f Q b) := by
  let w := queryBits n b
  have hw : n ≤ 2^w := (Nat.lt_size_self n).le.trans
    (Nat.pow_le_pow_right (by decide) (by unfold w queryBits; omega))
  have hb : 2^b ≤ 2^w := Nat.pow_le_pow_right (by decide) (by unfold w queryBits; omega)
  have hk' (i j) : (K i j).natAbs ≤ 2^w := (keyWidth_covers K i j).le.trans
    ((Nat.pow_le_pow_right (by decide) hk).trans hb)
  have hq' (j) : (Q j).natAbs ≤ 2^w := (width_covers Q j).le.trans
    ((Nat.pow_le_pow_right (by decide) hq).trans hb)
  have ha : Answers (fun i => dot Q (K i)) V (f.read Q) := ⟨f.read_count Q, f.read_sum Q⟩
  have hp := (forest_issued f Q hn hr hv).payment
  have hx := issue_trace ha hn hr
  have hi : (forestHead f Q b).tally.cost (f.charge Q) ≤
      (forestHead f Q b).tally.units * rangeUnit w := by
    apply hx.cost_le
    intro t ht
    rw [rangeUnit, ← Nat.mul_assoc]
    exact Forest.range_bound ok Q t hd hw hk' hv hq' ht
  have hl := local_bound ha hn hr hd hv hp
  refine ⟨hk, hx, counter_bounds ha hn hr hd hv hp hx ?_, hi, hl, ?_⟩
  · intro t ht
    obtain ⟨_, _, visits, inspections, _⟩ := Forest.range_certificate ok Q t hd hw hk' hv hq' ht
    exact ⟨visits, inspections⟩
  · exact total_bound hn (Nat.succ_pos w) Forest.forestConstant_pos.le hi hl
      (hp.calls.trans ((Nat.le_succ _).trans (probes_le n b))) hp.work.children hp.work.nodes

end KVReads.Halfspace
