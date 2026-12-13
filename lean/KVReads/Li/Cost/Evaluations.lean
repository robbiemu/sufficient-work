module

public import KVReads.Li.Cost.Selection

/-! # Every fixed-precision call to the exponential

Charge the live prepass on its actual block peaks. At issuance a
coordinate may ask again for the coefficient in each integer component.
This accounting permits all 256 such evaluations per addressed row. -/

@[expose] public section

namespace KVReads.Li.Cost

open Finset
open Halfspace (precision)

variable {B m H b : ℕ}

def weightWork (s : Scores B m H) (R : Window B m) (w : ℕ) (r : Receipt B m H) :=
  let p := precision (B*m)
  let t := r.plan.summary.shift
  let cost (h : Fin H) (a : Address B m) := evaluate w p (t h - s h a)
  (∑ j, ∑ h, evaluate w p (t h - peaks r.plan.searches j h)) +
    256 * ∑ h, ((∑ a ∈ addresses R, cost h a) + ∑ a ∈ r.ids h, cost h a)

private theorem sum_fees {ι : Type*} {f : ι → ℕ} {C : ℕ} (hf : ∀ i, f i ≤ C)
    (I : Finset ι) : ∑ i ∈ I, f i ≤ I.card * C := by
  simpa only [sum_const, smul_eq_mul] using (sum_le_sum (s := I) fun i _ => hf i)

theorem weights_paid [NeZero B] [NeZero m] {db : Cache b B m} {Q : Queries H}
    {r : Receipt B m H} {f : Policy H} (hk : ∀ a, Index.Fits b (source db a))
    (hq : ∀ h, Index.Fits b (Q h)) (hp : Ready db Q f r.plan) (R : Window B m) :
    let w := tariffBits B m H b f.bits
    weightWork (scores (source db) Q) R w r ≤ evaluationCount R r.answers * w^degree := by
  let w := tariffBits B m H b f.bits
  let t := r.plan.summary.shift
  have he := evaluation_paid hk hq hp.sound f.bits
  have hpeak (j : Fin B) (h : Fin H) :
      evaluate w (precision (B*m)) (t h - peaks r.plan.searches j h) ≤ w^degree := by
    obtain ⟨i,hi⟩ := hp.bought.correct.attained j h
    rw [← hi]
    exact he h (j,i)
  have h₁ : (∑ j, ∑ h, evaluate w (precision (B*m)) (t h - peaks r.plan.searches j h)) ≤
      B * H * w^degree := by
    simpa [sum_const, mul_assoc] using sum_fees (fun j => sum_fees (hpeak j) univ) univ
  dsimp only [weightWork, evaluationCount, outputVisits]
  rw [add_mul, mul_assoc 256, sum_mul]
  refine Nat.add_le_add h₁ (Nat.mul_le_mul_left _ (sum_le_sum fun h _ => ?_))
  rw [add_mul]
  exact Nat.add_le_add (sum_fees (he h) _) (sum_fees (he h) _)

end KVReads.Li.Cost
