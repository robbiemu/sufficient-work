module

public import KVReads.Li.Reader.Access
public import KVReads.Li.Cost.Oracle
public import KVReads.Li.Cost.Expectation

/-! # Charging the completed observation

Each successful observation has the same block receipts as the first
one. Substitute the cost of the actual enclosure program in the list
of reached attempts, then bound the remaining arithmetic and transfers. -/

@[expose] public section

open scoped ENNReal

namespace KVReads.Li

open Halfspace (lookup)

variable {B m H b : ℕ}

/-- Debits tied to a particular successful block of the collection. -/
def BlockPaid (s : Scores B m H) (p : Plan B m H) (w : ℕ) (x : Streams B m)
    (r : Reports B m H) (fuel : ℕ) (j : Fin B) : Prop :=
  let c := caps p.summary p.grid m j
  let box := Grid.boxes s p.summary p.grid j
  let bits := Marks.tally c box (x j) (fun i _ => Marks.prefixReads c (x j) i) 0 fuel
  let metered := Marks.tally c box (x j) (fun i _ =>
    Cost.Oracle.meteredWork s p.summary p.grid w j (x j) i) 0 fuel
  Marks.run c w degree box (x j) fuel = some (lookup r j) ∧
    bits ≤ (lookup r j).fee ∧ metered ≤ (lookup r j).fee

structure Debits (db : Cache b B m) (Q : Queries H) (R : Window B m) (f : Policy H)
    (z : Seeds B m) (out : Receipt B m H) : Prop where
  covered : Covered (scores (source db) Q) out.plan.summary out.plan.grid
    (tariffBits B m H b f.bits) (streams z)
  blocks : ∀ fuel,
    observe (scores (source db) Q) out.plan.summary out.plan.grid
      (tariffBits B m H b f.bits) (streams z) fuel = some out.samples →
    ∀ j, BlockPaid (scores (source db) Q) out.plan (tariffBits B m H b f.bits)
      (streams z) out.samples fuel j
  evaluations : let w := tariffBits B m H b f.bits
    Cost.weightWork (scores (source db) Q) R w out ≤ Cost.evaluationCount R out.answers * w^degree
  transfers : Cost.lines db Q R f out ≤ Cost.work db Q R f out
  work : (Cost.work db Q R f out:ℝ≥0∞) ≤ Cost.upper db Q R f out.plan z

variable [NeZero B] [NeZero m] {db : Cache b B m} {Q : Queries H}
  {f : Policy H} {z : Seeds B m} {p : Plan B m H} {r : Reports B m H}

theorem debits (hk : ∀ a, Index.Fits b (source db a)) (hq : ∀ h, Index.Fits b (Q h))
    (hp : Ready db Q f p) (ho : Cost.OraclePaid (source db) Q p.summary b f)
    (hc : Covered (scores (source db) Q) p.summary p.grid
      (tariffBits B m H b f.bits) (streams z))
    (hr : Matched (scores (source db) Q) p.summary p.grid z r)
    (he : (samplingFee r:ℝ≥0∞) ≤ discovery (scores (source db) Q) p.summary p.grid
      (tariffBits B m H b f.bits) z) (R : Window B m) (V : Values B m) :
    let out := finish (scores (source db) Q) R V (tariffBits B m H b f.bits) p r
    Debits db Q R f z out := by
  intro out
  refine ⟨hc, fun fuel h j => ?_, Cost.weights_paid (r := out) hk hq hp R,
    Cost.transfer (r := out) hp.bought R f, Cost.dominates hp hr he R V⟩
  have done := observe_block h j
  have bill := (hc j).receipt fuel _ done
  refine ⟨done, bill.1.trans bill.2, ?_⟩
  have meter := ho.receipt j (streams z j)
  rw [← hp.chosen] at meter
  exact meter (hc j) fuel _ done

end KVReads.Li
