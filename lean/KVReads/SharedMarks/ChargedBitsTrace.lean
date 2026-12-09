module

public import KVReads.SharedMarks.ChargedDiscovery
public import KVReads.SharedMarks.ChargedBitsInverse
public import Mathlib.Probability.Distributions.Bernoulli

/-! # Independent gap requests realize the complete Bernoulli pattern

Each trace cylinder lives on the same `m+1` independent unit uniforms for
a band with `m` survivors. Surplus streams have no constraints. A terminal
request of length zero contributes probability one and can be skipped.
-/

@[expose] public section

open MeasureTheory Set
open scoped ENNReal
open KVReads.SharedMarks.Gaps KVReads.SharedMarks.ChargedDiscovery

namespace KVReads.SharedMarks.ChargedBits

/-- Truncation and returned rank of each request on a complete trace. -/
def requests : Trace → List (ℕ × ℕ)
  | .done m => [(m,m)]
  | .hit g rest => (g + 1 + rest.span, g) :: requests rest

private theorem length_requests (tr : Trace) : (requests tr).length ≤ tr.span + 1 := by
  induction tr with
  | done => simp [requests, Trace.span]
  | hit g rest ih => simp [requests, Trace.span]; omega

def requestEvent (q : ℝ) (request : ℕ × ℕ) : Set ℝ :=
  {w ∈ Ioc (0:ℝ) 1 | inverse q w request.1 = request.2}

private theorem request_product {q : ℝ} (h₀ : 0 ≤ q) (h₁ : q ≤ 1) (tr : Trace) :
    ((requests tr).map (fun a => intervalLaw 0 1 (requestEvent q a))).prod =
      tr.mass (ENNReal.ofReal (1-q)) (ENNReal.ofReal q) := by
  induction tr with
  | done m =>
    simp only [requests, List.map_cons, List.map_nil, List.prod_cons, List.prod_nil, mul_one,
      Trace.mass]
    exact (inverse_terminal_mass h₀ h₁ m).trans (ENNReal.ofReal_pow h₀ _)
  | hit g rest ih =>
    have h := inverse_hit_mass h₀ h₁ (show g < g + 1 + rest.span by omega)
    simp only [requests, List.map_cons, List.prod_cons, ih, Trace.mass]
    rw [show intervalLaw 0 1 (requestEvent q (g + 1 + rest.span, g)) =
          ENNReal.ofReal (q^g * (1-q)) from h,
        ENNReal.ofReal_mul (pow_nonneg h₀ _), ENNReal.ofReal_pow h₀]

/-- Unrequested coordinates of the common underlying tape are free. -/
def requestCell (q : ℝ) (tr : Trace) (i : ℕ) : Set ℝ :=
  if h : i < (requests tr).length then requestEvent q (requests tr)[i] else univ

def requestCylinder (q : ℝ) (tr : Trace) (m : ℕ) : Set (Fin m → ℝ) :=
  univ.pi fun i => requestCell q tr i.val

private theorem padded_product {M : Type*} [CommMonoid M] {α : Type*} (xs : List α)
    (f : α → M) (n : ℕ) (h : xs.length ≤ n) :
    (∏ i : Fin n, if hi : i.val < xs.length then f xs[i.val] else 1) = (xs.map f).prod := by
  obtain ⟨k, rfl⟩ := Nat.exists_eq_add_of_le h
  rw [Fin.prod_univ_add]
  have hleft : (∏ i : Fin xs.length, if hi : (Fin.castAdd k i).val < xs.length then
      f xs[(Fin.castAdd k i).val] else 1) = (xs.map f).prod := by
    simp only [Fin.val_castAdd, Fin.is_lt, ↓reduceDIte]
    rw [← Fin.prod_ofFn, List.ofFn_getElem_eq_map]
  rw [hleft]
  simp

/-- Equality on *every* complete pattern, on a common tape of independent
fresh gap uniforms. This includes zero-mass patterns at both endpoint rates. -/
theorem requestCylinder_mass {q : ℝ} (h₀ : 0 ≤ q) (h₁ : q ≤ 1) (tr : Trace)
    (m : ℕ) (hm : tr.span + 1 ≤ m) :
    (Measure.pi fun _ : Fin m => intervalLaw 0 1) (requestCylinder q tr m) =
      tr.mass (ENNReal.ofReal (1-q)) (ENNReal.ofReal q) := by
  let : IsProbabilityMeasure (intervalLaw (0:ℝ) 1) := intervalLaw_isProbability (by norm_num)
  rw [requestCylinder, Measure.pi_pi, ← request_product h₀ h₁ tr]
  convert padded_product (requests tr) (fun a => intervalLaw 0 1 (requestEvent q a)) m
    ((length_requests tr).trans hm) using 1
  apply Finset.prod_congr rfl
  intro i _
  by_cases hi : i.val < (requests tr).length <;> simp [requestCell, hi]

theorem requestCylinder_rowLaw {q : ℝ} (h₀ : 0 ≤ q) (h₁ : q ≤ 1) (bs : List Bool) :
    (Measure.pi fun _ : Fin (bs.length+1) => intervalLaw 0 1)
      (requestCylinder q (encode bs) (bs.length+1)) =
      rowMass (ENNReal.ofReal (1-q)) (ENNReal.ofReal q) bs := by
  rw [requestCylinder_mass h₀ h₁ _ _ (by simp), mass_encode]

private theorem replay_requests (q : ℝ) (w : ℕ → ℝ) (old : List ℕ) (tr : Trace)
    (budget pos serial : ℕ)
    (hw : ∀ i : Fin (requests tr).length, w (serial+i.val) ∈ requestEvent q (requests tr)[i.val]) :
    (streamBand old (fun j u => inverse q (w j) u) budget pos tr.span serial).1 =
      emitFunded old tr pos budget := by
  induction tr generalizing pos budget serial with
  | done m =>
    have h := (hw ⟨0, by simp [requests]⟩).2
    change inverse q (w (serial+0)) m = m at h
    simp only [Nat.add_zero] at h
    by_cases hm : m = 0 <;> rw [streamBand] <;> simp [Trace.span, hm, h, emitFunded]
  | hit g rest ih =>
    have h := (hw ⟨0, by simp [requests]⟩).2
    change inverse q (w (serial+0)) (g + 1 + rest.span) = g at h
    simp only [Nat.add_zero] at h
    have htail (i : Fin (requests rest).length) :
        w (serial + 1 + i.val) ∈ requestEvent q (requests rest)[i.val] := by
      rw [show serial + 1 + i.val = serial + (i.val + 1) by omega]
      exact hw ⟨i.val+1, by simp [requests]⟩
    have hn : g + 1 + rest.span ≠ 0 := by omega
    have hg : g < g + 1 + rest.span := by omega
    cases budget <;> rw [streamBand] <;>
      simp only [Trace.span, hn, h, hg, ↓reduceIte, Nat.add_sub_cancel_left, emitFunded]
    apply congrArg
    exact ih _ _ _ htail

/-- Consuming the cylinder's uniforms one at a time gives exactly the
coupled addresses, including an early cap. -/
theorem stream_on_requestCylinder (q : ℝ) (old : List ℕ) (tr : Trace) (budget pos m : ℕ)
    (hm : tr.span + 1 ≤ m) (w : Fin m → ℝ) (hw : w ∈ requestCylinder q tr m) :
    (streamBand old (fun j u => inverse q (if hj : j < m then w ⟨j,hj⟩ else 1) u)
      budget pos tr.span 0).1 = emitFunded old tr pos budget := by
  apply replay_requests q (fun j => if hj : j < m then w ⟨j,hj⟩ else 1)
  intro i
  have hi : i.val < m := i.isLt.trans_le ((length_requests tr).trans hm)
  have hj := hw ⟨i.val, hi⟩ (mem_univ _)
  simpa [requestCell, i.isLt, hi] using hj

/-- Generate one entire pattern for its law. The paid implementation instead
uses `streamBand`, which can stop generating these gaps mid-pattern. -/
noncomputable def drawTrace (q : ℝ) (w : ℕ → ℝ) (serial remaining : ℕ) : Trace :=
  let g := inverse q (w serial) remaining
  if hg : g < remaining then .hit g (drawTrace q w (serial+1) (remaining - (g+1)))
  else .done remaining
termination_by remaining

theorem drawTrace_span (q : ℝ) (w : ℕ → ℝ) (serial m : ℕ) :
    (drawTrace q w serial m).span = m := by
  rw [drawTrace]
  split
  · rw [Trace.span, drawTrace_span]
    omega
  · rfl
termination_by m

private def Agrees (q : ℝ) (w : ℕ → ℝ) (serial : ℕ) (tr : Trace) : Prop :=
  ∀ i : Fin (requests tr).length, w (serial+i.val) ∈ requestEvent q (requests tr)[i.val]

private theorem agrees_done (q : ℝ) (w : ℕ → ℝ) (j m : ℕ) :
    Agrees q w j (.done m) ↔ w j ∈ requestEvent q (m,m) := by
  constructor
  · intro hw
    exact hw ⟨0,by simp [requests]⟩
  · intro hw i
    have hi : i.val = 0 := by simpa [requests] using i.isLt
    simpa [hi, requests] using hw

private theorem agrees_hit (q : ℝ) (w : ℕ → ℝ) (j g : ℕ) (rest : Trace) :
    Agrees q w j (.hit g rest) ↔
    w j ∈ requestEvent q (g+1+rest.span,g) ∧ Agrees q w (j+1) rest := by
  constructor
  · intro hw
    refine ⟨hw ⟨0,by simp [requests]⟩, ?_⟩
    intro i
    rw [show j + 1 + i.val = j + (i.val+1) by omega]
    exact hw ⟨i.val+1, by simp [requests]⟩
  · rintro ⟨hh, ht⟩ ⟨i,hi⟩
    cases i with
    | zero => exact hh
    | succ i =>
      have hlen : i < (requests rest).length := by simpa [requests] using hi
      have h := ht ⟨i,hlen⟩
      rwa [show j + 1 + i = j + (i+1) by omega] at h

private theorem drawTrace_iff {q : ℝ} (h₀ : 0 ≤ q) (h₁ : q ≤ 1)
    (w : ℕ → ℝ) (hunit : ∀ i, w i ∈ Ioc (0:ℝ) 1) (serial : ℕ) (tr : Trace) :
    drawTrace q w serial tr.span = tr ↔ Agrees q w serial tr := by
  induction tr generalizing serial with
  | done m =>
    rw [agrees_done, drawTrace, Trace.span]
    change (if _ then _ else _) = _ ↔ w serial ∈ Ioc (0:ℝ) 1 ∧ inverse q (w serial) m = m
    split
    · rename_i h
      simp [Nat.ne_of_lt h]
    · rename_i h
      have he := Nat.le_antisymm (inverse_le h₀ h₁ (hunit serial).2 m) (Nat.le_of_not_gt h)
      simp [hunit serial, he]
  | hit g rest ih =>
    rw [agrees_hit, drawTrace, Trace.span]
    let m := g + 1 + rest.span
    let x := inverse q (w serial) m
    change (if x < m then Trace.hit x (drawTrace q w (serial+1) (m-(x+1))) else Trace.done m) =
      Trace.hit g rest ↔ (w serial ∈ Ioc (0:ℝ) 1 ∧ x = g) ∧ _
    by_cases hx : x = g
    · have hxb : x < m := by dsimp [m]; omega
      rw [ite_eq_left hxb]
      simp only [hx, hunit serial, and_self, true_and, Trace.hit.injEq, m, Nat.add_sub_cancel_left]
      exact ih (serial+1)
    · split <;> simp [hx]

private theorem measurable_requestEvent {q : ℝ} (h₀ : 0 ≤ q) (h₁ : q ≤ 1) (a : ℕ × ℕ) :
    MeasurableSet (requestEvent q a) := by
  obtain ⟨m,g⟩ := a
  rcases lt_trichotomy g m with hg | rfl | hg
  · have he : requestEvent q (m,g) = Ioc 0 1 ∩ Ioc (q^(g+1)) (q^g) := by
      ext w
      change (w ∈ Ioc (0:ℝ) 1 ∧ _) ↔ w ∈ Ioc (0:ℝ) 1 ∧ _
      exact and_congr_right fun hw => inverse_hit_iff h₀ h₁ hw.2 hg
    rw [he]; exact measurableSet_Ioc.inter measurableSet_Ioc
  · have he : requestEvent q (g,g) = Ioc 0 1 ∩ Iic (q^g) := by
      ext w
      exact and_congr_right fun hw => inverse_terminal_iff h₀ h₁ hw.2 g
    rw [he]; exact measurableSet_Ioc.inter measurableSet_Iic
  · have he : requestEvent q (m,g) = ∅ := by
      apply eq_empty_iff_forall_notMem.mpr
      rintro w ⟨hw,heq⟩
      change inverse q w m = g at heq
      exact hg.not_ge (heq ▸ inverse_le h₀ h₁ hw.2 m)
    rw [he]; exact MeasurableSet.empty

theorem measurable_requestCylinder {q : ℝ} (h₀ : 0 ≤ q) (h₁ : q ≤ 1) (tr : Trace) (n : ℕ) :
    MeasurableSet (requestCylinder q tr n) := by
  apply MeasurableSet.univ_pi
  intro i
  unfold requestCell
  split
  · exact measurable_requestEvent h₀ h₁ _
  · exact MeasurableSet.univ

/-- This totalizes the sampler on the null complement of the input support. -/
noncomputable def unitSeed (x : ℝ) : ℝ := if x ∈ Ioc (0:ℝ) 1 then x else 1

private theorem unitSeed_mem (x : ℝ) : unitSeed x ∈ Ioc (0:ℝ) 1 := by
  by_cases hx : x ∈ Ioc (0:ℝ) 1 <;> simp [unitSeed, hx]

private theorem measurable_unitSeed : Measurable unitSeed :=
  measurable_id.ite measurableSet_Ioc measurable_const

/-- Each request receives its own uniform coordinate, including a dummy
endpoint at surplus indices that cannot be reached by a valid pattern. -/
noncomputable def tapeAt {slots : ℕ} (w : Fin slots → ℝ) (k : ℕ) : ℝ :=
  if h : k < slots then unitSeed (w ⟨k,h⟩) else 1

private theorem tapeAt_mem {slots : ℕ} (w : Fin slots → ℝ) (k : ℕ) :
    tapeAt w k ∈ Ioc (0:ℝ) 1 := by
  unfold tapeAt
  split
  · exact unitSeed_mem _
  · norm_num

/-- Actual candidate mask sampled by successive independent uniform gaps. -/
noncomputable def drawBits (q : ℝ) (m slots : ℕ) (w : Fin slots → ℝ) (i : Fin m) : Bool :=
  (drawTrace q (tapeAt w) 0 m).bits[i.val]'(by simp [drawTrace_span])

private theorem make_drawBits (q : ℝ) (m slots : ℕ) (w : Fin slots → ℝ) :
    List.ofFn (drawBits q m slots w) = (drawTrace q (tapeAt w) 0 m).bits := by
  apply List.ext_getElem
  · simp [drawTrace_span]
  · intro i hi hi'
    simp [drawBits]

private theorem drawBits_iff {q : ℝ} (h₀ : 0 ≤ q) (h₁ : q ≤ 1) (m slots : ℕ)
    (hs : m+1 ≤ slots) (mask : Fin m → Bool) (w : Fin slots → ℝ) :
    drawBits q m slots w = mask ↔ (fun i => unitSeed (w i)) ∈
      requestCylinder q (encode (List.ofFn mask)) slots := by
  let tr := encode (List.ofFn mask)
  have hspan : tr.span = m := by simp [tr]
  have hreq := (length_requests tr).trans (hspan ▸ hs)
  have htr : drawBits q m slots w = mask ↔ drawTrace q (tapeAt w) 0 m = tr := by
    rw [← List.ofFn_inj, make_drawBits]
    constructor
    · intro h; exact (encode_bits _).symm.trans (congrArg encode h)
    · intro h; simp [h, tr]
  have hbridge := drawTrace_iff h₀ h₁ _ (tapeAt_mem w) 0 tr
  rw [hspan] at hbridge
  rw [htr, hbridge]
  change Agrees q (tapeAt w) 0 tr ↔ (fun i => unitSeed (w i)) ∈ requestCylinder q tr slots
  constructor
  · intro h i _
    by_cases hi : i.val < (requests tr).length
    · have hh := h ⟨i.val, hi⟩
      simpa [requestCell, hi, tapeAt, i.isLt] using hh
    · simp only [requestCell, hi, ↓reduceDIte, mem_univ]
  · intro h i
    have hi : i.val < slots := i.isLt.trans_le hreq
    have hh := h ⟨i.val,hi⟩ (mem_univ _)
    simpa [requestCell, tapeAt, hi, i.isLt] using hh

theorem measurable_drawBits {q : ℝ} (h₀ : 0 ≤ q) (h₁ : q ≤ 1) (m slots : ℕ)
    (hs : m+1 ≤ slots) : Measurable (drawBits q m slots) := by
  apply measurable_to_countable'
  intro mask
  have he : drawBits q m slots ⁻¹' {mask} = (fun w i => unitSeed (w i)) ⁻¹'
      requestCylinder q (encode (List.ofFn mask)) slots := by
    ext w; exact drawBits_iff h₀ h₁ m slots hs mask w
  rw [he]
  have hmap : Measurable (fun (w : Fin slots → ℝ) i => unitSeed (w i)) :=
    Measurable.of_eval fun i => measurable_unitSeed.comp (measurable_pi_apply i)
  exact hmap (measurable_requestCylinder h₀ h₁ _ _)

private theorem unitSeed_preserving : MeasurePreserving unitSeed (intervalLaw 0 1) (intervalLaw 0 1) := by
  refine ⟨measurable_unitSeed, ?_⟩
  have ha : ∀ᵐ w ∂intervalLaw 0 1, w ∈ Ioc (0:ℝ) 1 := by
    have hu : intervalLaw 0 1 = volume.restrict (Ioc (0:ℝ) 1) := by
      simp [intervalLaw, ProbabilityTheory.cond, Real.volume_Ioc]
    rw [hu]
    exact ae_restrict_mem measurableSet_Ioc
  rw [Measure.map_congr (f := unitSeed) (g := id) (ha.mono fun x hx => by simp [unitSeed,hx]),
    Measure.map_id]

theorem drawBits_atom {q : ℝ} (h₀ : 0 ≤ q) (h₁ : q ≤ 1) (m slots : ℕ)
    (hs : m+1 ≤ slots) (mask : Fin m → Bool) :
    (Measure.pi fun _ : Fin slots => intervalLaw 0 1) {w | drawBits q m slots w = mask} =
      ∏ i, if mask i then ENNReal.ofReal (1-q) else ENNReal.ofReal q := by
  have he : {w | drawBits q m slots w = mask} = (fun w i => unitSeed (w i)) ⁻¹'
      requestCylinder q (encode (List.ofFn mask)) slots := by
    ext w; exact drawBits_iff h₀ h₁ m slots hs mask w
  rw [he, (measurePreserving_pi _ _ (fun _ : Fin slots => unitSeed_preserving)).measure_preimage
    (measurable_requestCylinder h₀ h₁ _ _).nullMeasurableSet,
    requestCylinder_mass h₀ h₁ _ _ (by simpa using hs), mass_encode_ofFn]

/-- The result on finite fresh input streams used by the paid implementation.
No randomness beyond the independently sampled gap coordinates is read. -/
theorem stream_drawBits {q : ℝ} (h₀ : 0 ≤ q) (h₁ : q ≤ 1) (old : List ℕ) (m slots budget pos : ℕ)
    (w : Fin slots → ℝ) :
    (streamBand old (fun j u => inverse q (tapeAt w j) u) budget pos m 0).1 =
      emitFunded old (encode (List.ofFn (drawBits q m slots w))) pos budget := by
  rw [make_drawBits, encode_bits]
  let tr := drawTrace q (tapeAt w) 0 m
  have hspan : tr.span = m := drawTrace_span _ _ _ _
  have hag : Agrees q (tapeAt w) 0 tr := (drawTrace_iff h₀ h₁ _ (tapeAt_mem w) 0 tr).mp (by rw [hspan])
  have h := replay_requests q (tapeAt w) old tr budget pos 0 hag
  rw [hspan] at h
  exact h

/-- Pushforward law in the finite mask space. Here `q` is a single
row's survival probability; the Bernoulli mass on `true` is `1-q`. -/
theorem drawBits_law {q : ℝ} (h₀ : 0 ≤ q) (h₁ : q ≤ 1) (m slots : ℕ)
    (hs : m+1 ≤ slots) :
    (Measure.pi fun _ : Fin slots => intervalLaw 0 1).map (drawBits q m slots) =
      Measure.pi fun _ : Fin m => ProbabilityTheory.bernoulliMeasure true false
        (⟨1-q, sub_nonneg.mpr h₁, by linarith⟩ : unitInterval) := by
  let p : unitInterval := ⟨1-q, sub_nonneg.mpr h₁, by linarith⟩
  change _ = Measure.pi (fun _ : Fin m => ProbabilityTheory.bernoulliMeasure true false p)
  apply Measure.ext_of_singleton
  intro mask
  rw [Measure.map_apply (measurable_drawBits h₀ h₁ m slots hs) (measurableSet_singleton _),
    Measure.pi_singleton]
  change (Measure.pi fun _ : Fin slots => intervalLaw 0 1) {w | drawBits q m slots w = mask} = _
  rw [drawBits_atom h₀ h₁ m slots hs]
  apply Finset.prod_congr rfl
  intro i _
  cases hb : mask i
  · rw [ProbabilityTheory.bernoulliMeasure_apply_of_notMem_of_mem p (measurableSet_singleton _)
      (by simp) (by simp)]
    change ENNReal.ofReal q = (unitInterval.toNNReal (unitInterval.symm p) : ℝ≥0∞)
    rw [← ENNReal.ofReal_coe_nnreal, unitInterval.coe_toNNReal, unitInterval.coe_symm_eq]
    congr 1
    dsimp [p]
    ring
  · rw [ProbabilityTheory.bernoulliMeasure_apply_of_mem_of_notMem p (measurableSet_singleton _)
      (by simp) (by simp)]
    rw [← ENNReal.ofReal_coe_nnreal, unitInterval.coe_toNNReal]
    rfl

end KVReads.SharedMarks.ChargedBits
