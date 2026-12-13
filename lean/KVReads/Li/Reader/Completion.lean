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
