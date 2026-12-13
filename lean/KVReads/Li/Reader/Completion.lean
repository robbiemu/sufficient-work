module

public import KVReads.Li.Reader.Debits
public import KVReads.Li.Reader.Result
public import KVReads.Li.Reader.Recall

/-! # One completed call

The plan is computed before looking at any streams. The sampled sets,
the word arrays and the charges below belong to that single execution.
No premise asks a caller for the maxima, the marks, or a cost bound. -/

@[expose] public section

open MeasureTheory
open scoped ENNReal

namespace KVReads.Li

open SharedMarks.ChargedWords (rms values emitRat)

variable {b B m H : ℕ} [NeZero B] [NeZero m]

structure Completed (db : Cache b B m) (Q : Queries H) (R : Window B m) (V : Values B m)
    (f : Policy H) (z : Seeds B m) (out : Receipt B m H) : Prop where
  returns : result db Q R V f z = some out
  stable : ∃ first, ∀ fuel ≥ first, query db Q R V f (streams z) fuel = some out
  planned : out.plan = prepare db Q f
  matched : Matched (scores (source db) Q) out.plan.summary out.plan.grid z out.samples
  issued : out.answers = issue (scores (source db) Q) out.plan.summary out.plan.grid R V
    (tariffBits B m H b f.bits) out.samples
  exact : ExactLists (scores (source db) Q) R out.plan.grid
    (complete (caps out.plan.summary out.plan.grid m) z) out.ids
  access : Access db Q R V f z out.samples
  charged : Debits db Q R f z out

variable {db : Cache b B m} {Q : Queries H} {R : Window B m} {V : Values B m}
  {f : Policy H} {z : Seeds B m} {out : Receipt B m H}

theorem Completed.zero_missed (hr : Completed db Q R V f z out) (h : Fin H) :
    missed (scores (source db) Q) R out.plan.grid
      (complete (caps out.plan.summary out.plan.grid m) z) out.ids h = 0 :=
  hr.exact.zero_missed h

theorem Completed.words (hr : Completed db Q R V f z out)
    (hp : Ready db Q f (prepare db Q f)) (h : Fin H) :
    out.words h = Accuracy.emit (addresses R) (out.ids h) (out.plan.threshold h)
      (approximant (scores (source db) Q) out.plan.summary h) V := by
  have hv : Grid.Valid out.plan.grid := hr.planned.symm ▸ hp.valid
  rw [Receipt.words, Receipt.ids, hr.issued, issued_lists]
  exact issued_words _ _ hv R V _ _ h

/-- At zero original RMS, both policies return the canonical positive zero
in every coordinate. This holds even on an exceptional stream if it
produces a receipt, regardless of the proposed rows and denominator. -/
theorem Ready.zero_words (hp : Ready db Q f (prepare db Q f)) (h : Fin H)
    (hz : rms (weights (scores (source db) Q) h) (values V) = 0)
    {x : Streams B m} {fuel : ℕ} (hr : query db Q R V f x fuel = some out) :
    ∀ i, (out.words h i).bits.toNat = 0 := by
  unfold query at hr
  obtain ⟨r, _, rfl⟩ := Option.map_eq_some_iff.mp hr
  let s := scores (source db) Q
  have hv (a : Address B m) (j : Fin 128) : (V a j).toRat = 0 := by
    have he : ((V a j).toRat : ℝ) = 0 :=
      congrArg (fun v : EuclideanSpace ℝ (Fin 128) => v j)
        (Accuracy.values_zero (weight_pos s h) (values V) hz a)
    exact_mod_cast he
  intro i
  change ((Halfspace.lookup (issue s (prepare db Q f).summary
    (prepare db Q f).grid R V (tariffBits B m H b f.bits) r) h).words i).bits.toNat = 0
  rw [issued_words _ _ hp.valid]
  simp only [Accuracy.emit, emitRat, Accuracy.sparseMean, hv, mul_zero,
    Finset.sum_const_zero, add_zero, zero_div]
  decide +kernel

theorem Completed.bounds (hr : Completed db Q R V f z out) :
    queryLines db Q R V f z ≤ queryWork db Q R V f z ∧
      queryWork db Q R V f z ≤ Cost.upper db Q R f (prepare db Q f) z := by
  rw [queryLines, queryWork, incurred_eq hr.returns, incurred_eq hr.returns, ← hr.planned]
  exact ⟨Nat.cast_le.mpr hr.charged.transfers, hr.charged.work⟩

theorem completion [NeZero H]
    (hk : ∀ a, Index.Fits b (source db a)) (hq : ∀ h, Index.Fits b (Q h))
    (hp : Ready db Q f (prepare db Q f))
    (ho : Cost.OraclePaid (source db) Q (prepare db Q f).summary b f)
    (R : Window B m) (V : Values B m) :
    ∀ᵐ z ∂law B m, ∃ out, Completed db Q R V f z out := by
  let p := prepare db Q f
  let s := scores (source db) Q
  let w := tariffBits B m H b f.bits
  have bought := retrieval hp.sound hp.valid (precision_le B m H b f.bits)
  filter_upwards [hp.coupled, bought] with z hz h
  obtain ⟨hc, k, r, stable, matched, fee⟩ := h
  let out := finish s R V w p r
  have done (fuel) (hf : fuel ≥ k) : query db Q R V f (streams z) fuel = some out := by
    exact Option.map_eq_some_iff.mpr ⟨r, stable fuel hf, rfl⟩
  refine ⟨out, result_iff.mpr ⟨k,done k le_rfl⟩, ⟨k,done⟩, rfl, matched, rfl, ?_,
    access hp hz matched (stable k le_rfl) R V, debits hk hq hp ho hc matched fee R V⟩
  have he : out.ids = hits R r := issued_lists s p.summary p.grid R V w r
  rw [he]
  exact matched.exact R

end KVReads.Li
