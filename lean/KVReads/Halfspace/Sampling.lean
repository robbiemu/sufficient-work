module

public import KVReads.Halfspace.Geometry.Cost
public import KVReads.Halfspace.Sampling.Work

/-!
# Bounded sampling for the geometric writer

The full-sample law, finite-bit implementation and exhaustive fallback are
checked in `Sampling.Existence`, `Sampling.Round` and `Sampling.Run`. Here
the instrumented execution uses the price of the actual candidate header
and its pair test at each reached attempt. Its complete receipt agrees
with the one passed to the recursive writer.

The node is given a sorted row-ID table. The enclosing writer pays for
forming that table, any preliminary small attempts, and publishing the
accepted sample. N is the live prefix length, B its current width bound.
-/

@[expose] public section

namespace KVReads.Halfspace.Sampling

open scoped BigOperators
open Geometry (Key PairCheck publish drawKeys costConstant costExponent)

variable {n d s N B : ℕ} (K : Fin n → Key d) (rows : Finset (Fin n))

/-- Actual source addresses at all candidate slots fit a live-prefix word. -/
theorem sample_ids_fit (h : ∀ i ∈ rows, i.val < N) (ω : Draw rows.card s) (j : Fin s) :
    ((rows.orderIsoOfFin rfl) (ω j)).val.val ≤ 2^counterWidth N :=
  (h _ ((rows.orderIsoOfFin rfl) (ω j)).property).le.trans (source_fits N)

/-- The charge for a proposed ID tuple includes every geometric check of
the corresponding original keys. There is no acceptance precondition. -/
def checkWork (ω : Draw rows.card s) : ℕ :=
  Geometry.writerPrice K rows (drawKeys (nodeKeys K rows) ω)

theorem checkWork_le (hm : 0 < rows.card) (hd : d ≤ 128) (hsize : rows.card ≤ 2^B)
    (hk : ∀ i ∈ rows, ∀ j, (K i j).natAbs ≤ 2^B)
    (hs : s ≤ sampleSize) (ω : Draw rows.card s) :
    checkWork K rows ω ≤ rows.card * (costConstant * (B+1)^costExponent) := by
  refine Geometry.writerPrice_le K rows _ hd (List.length_ofFn.le.trans hs) hm hsize hk ?_
  intro k h
  obtain ⟨j, rfl⟩ := List.mem_ofFn.mp h
  exact hk _ ((rows.orderIsoOfFin rfl) (ω j)).property

def measuredDraw (hm : 0 < rows.card) (N : ℕ) (t : Tape rows.card sampleSize) :
    Receipt rows.card sampleSize × ℕ :=
  Meter.execute N hm (test K rows) (checkWork K rows) t

/-- Every tape has the same output and fallback count under instrumentation.
The fee charged in the checked plan covers the complete metered execution. -/
theorem measured_draw_spec (hm : 0 < rows.card) (hd : d ≤ 128)
    (hN : rows.card ≤ N) (hsize : N ≤ 2^B)
    (hk : ∀ i ∈ rows, ∀ j, (K i j).natAbs ≤ 2^B) (t : Tape rows.card sampleSize) :
    let price := rows.card * (samplerRate N + costConstant * (B+1)^costExponent)
    (measuredDraw K rows hm N t).1 = drawReceipt K rows hm t ∧
    (measuredDraw K rows hm N t).2 ≤ drawBill K rows hm price price t :=
  Meter.execute_spec hm hN le_rfl (test K rows) (checkWork K rows)
    (checkWork_le K rows hm hd (hN.trans hsize) hk le_rfl) t

/-- One checked node. The geometric guarantee and deterministic work cap
hold on every tape. Only the sharper work estimate averages over fair bits. -/
theorem checked_sampling (hm : 0 < rows.card) (hd : d ≤ 128)
    (hN : rows.card ≤ N) (hsize : N ≤ 2^B)
    (hk : ∀ i ∈ rows, ∀ j, (K i j).natAbs ≤ 2^B) :
    let g := costConstant * (B+1)^costExponent
    let p := rows.card * (samplerRate N + g)
    let output := drawWithBill K rows hm hd p p
    (∀ t, (output t).1.length ≤ 2^27 ∧
      (∀ k ∈ (output t).1, ∃ i ∈ rows, K i = k) ∧
      PairCheck K rows (publish (output t).1) ∧
      (measuredDraw K rows hm N t).2 ≤ (output t).2 ∧
      (output t).2 ≤ bitBudget rows.card sampleSize + roundCap rows.card sampleSize * p +
        rows.card^sampleSize * p) ∧
    (𝔼 t, ((output t).2 : ℝ)) ≤ ((writerRate N g * rows.card : ℕ) : ℝ) := by
  intro g p output
  have hbill : (𝔼 t, ((output t).2 : ℝ)) ≤ ((writerRate N g * rows.card : ℕ) : ℝ) := by
    simp only [output, drawWithBill_eq]
    exact expected_priced_draw_of_bound K rows hm hd g hN
  refine ⟨fun t => ?_, hbill⟩
  rw [show output t = (draw K rows hm hd t, drawBill K rows hm p p t) from
    drawWithBill_eq K rows hm hd p p t]
  dsimp only
  obtain ⟨hlen, hcheck⟩ := draw_spec K rows hm hd t
  exact ⟨hlen, draw_keys K rows hm hd t, hcheck,
    (measured_draw_spec K rows hm hd hN hsize hk t).2, drawBill_le K rows hm p p t⟩

end KVReads.Halfspace.Sampling
