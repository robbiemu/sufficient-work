module

public import KVReads.Li.Accuracy.Emitter
public import KVReads.SharedMarks.ChargedPayloadWork

/-!
# Sparse integer reductions

At common denominator `Q = T k`, the inputs are the scaled numerators
`A i = k Aₚ(δᵢ)` and the threshold numerator `s`. Each listed row contributes
a pair of integers. The second component uses the BF16 unit 2⁻¹³³.
-/

@[expose] public section

namespace KVReads.Li.Accuracy

open KVReads.Moments.Parity (FiniteBF16)
open KVReads.SharedMarks.ChargedWords (Word roundRat)
open KVReads.SharedMarks.ChargedScores (units units_exact)
open KVReads.SharedMarks.ChargedPayloadWork (roundRatio roundRatio_word)

variable {ι : Type*}

/-- A single pair sum, independent of the enumeration of the supplied set. -/
def accumulate (rows : Finset ι) (w : ι → ℕ) (v : ι → FiniteBF16) : ℕ × ℤ :=
  ∑ i ∈ rows, let t := w i; (t, (t : ℤ) * units (v i))

/-- Round by integer comparisons, using the ratio 0/1 for an empty denominator. -/
def finish (p : ℕ × ℤ) : Word × ℕ :=
  if p.1 = 0 then roundRatio 0 1 else roundRatio p.2 (p.1 * 2^133)

/-- The bit allowance for the reductions is uniform over their order.
`b` bounds the already supplied integer weights and threshold by `2^b`. -/
def integerRun (R hit : Finset ι) (b s : ℕ) (A : ι → ℕ)
    (v : ι → Fin 128 → FiniteBF16) (j : Fin 128) : Word × ℕ :=
  let r := accumulate R A (fun i => v i j)
  let h := accumulate hit (fun i => max (A i) s) (fun i => v i j)
  let out := finish (r + h)
  let n := R.card + hit.card
  (out.1, (14 * n + 8) * (n.size + b + 564)^2 + out.2)

private theorem accumulate_congr (rows : Finset ι) {w w' : ι → ℕ} {v v' : ι → FiniteBF16}
    (hw : ∀ i ∈ rows, w i = w' i) (hv : ∀ i ∈ rows, v i = v' i) :
    accumulate rows w v = accumulate rows w' v' :=
  Finset.sum_congr rfl fun i hi => by rw [hw i hi, hv i hi]

/-- Both the word and its bill depend only on the scaled weights and this
value coordinate at the two supplied sets of addresses. -/
theorem integerRun_congr (R hit : Finset ι) (b s : ℕ) {A A' : ι → ℕ}
    {v v' : ι → Fin 128 → FiniteBF16} (j : Fin 128)
    (ha : ∀ i, i ∈ R ∨ i ∈ hit → A i = A' i)
    (hv : ∀ i, i ∈ R ∨ i ∈ hit → v i j = v' i j) :
    integerRun R hit b s A v j = integerRun R hit b s A' v' j := by
  have hr := accumulate_congr R (v := fun i => v i j) (v' := fun i => v' i j)
    (fun i hi => ha i (.inl hi)) (fun i hi => hv i (.inl hi))
  have hh := accumulate_congr hit (w := fun i => max (A i) s) (w' := fun i => max (A' i) s)
    (v := fun i => v i j) (v' := fun i => v' i j)
    (fun i hi => by rw [ha i (.inr hi)]) (fun i hi => hv i (.inr hi))
  simp only [integerRun, hr, hh]

theorem accumulate_total (rows : Finset ι) (w : ι → ℕ) (v : ι → FiniteBF16) :
    (accumulate rows w v).1 = ∑ i ∈ rows, w i := by
  simp [accumulate, Prod.fst_sum]

theorem accumulate_numerator (rows : Finset ι) (w : ι → ℕ) (v : ι → FiniteBF16) :
    (accumulate rows w v).2 = ∑ i ∈ rows, (w i : ℤ) * units (v i) := by
  simp [accumulate, Prod.snd_sum]

/-- Both integer sums represent the corresponding exact rational sums.
The same equalities apply at every partial sum of any traversal. -/
theorem accumulate_scaled (rows : Finset ι) (Q : ℕ) (w : ι → ℕ) (v : ι → FiniteBF16) :
    (∑ i ∈ rows, (w i : ℚ) / Q) = ((accumulate rows w v).1 : ℚ) / Q ∧
    (∑ i ∈ rows, (w i : ℚ) / Q * (v i).toRat) =
      ((accumulate rows w v).2 : ℚ) / (Q * 2^133 : ℚ) := by
  rw [accumulate_total, accumulate_numerator, Nat.cast_sum, Int.cast_sum,
    Finset.sum_div, Finset.sum_div]
  refine ⟨rfl, Finset.sum_congr rfl fun i _ => ?_⟩
  rw [units_exact, Int.cast_mul, Int.cast_natCast, div_mul_div_comm]

theorem finish_word (p : ℕ × ℤ) :
    (finish p).1 = roundRat ((p.2 : ℚ) / (p.1 * 2^133 : ℚ)) := by
  unfold finish
  split
  · next h => rw [roundRatio_word 0 zero_lt_one]; simp [h]
  · next h =>
    have ht : 0 < p.1 := Nat.pos_of_ne_zero h
    rw [roundRatio_word _ (by positivity)]
    push_cast
    rfl

private theorem cancel_scale (x y : ℚ) {Q : ℕ} (hQ : 0 < Q) :
    x / (Q * 2^133 : ℚ) / (y / Q) = x / (y * 2^133) := by
  by_cases hy : y = 0
  · simp [hy]
  have hq : (Q : ℚ) ≠ 0 := by exact_mod_cast hQ.ne'
  field_simp

/-- The same integer output word for every scale, including zero total
mass. No enumeration of the full row type is needed. -/
theorem integerRun_word (R hit : Finset ι) (b s : ℕ) (A : ι → ℕ)
    (v : ι → Fin 128 → FiniteBF16) (j : Fin 128) {Q : ℕ} (hQ : 0 < Q) :
    (integerRun R hit b s A v j).1 =
      emit R hit ((s : ℚ) / Q) (fun i => (A i : ℚ) / Q) v j := by
  let x := fun i => v i j
  let u := fun i => max (A i) s
  obtain ⟨hr, nr⟩ := accumulate_scaled R Q A x
  obtain ⟨hh, nh⟩ := accumulate_scaled hit Q u x
  have hu (i : ι) : max ((A i : ℚ) / Q) ((s : ℚ) / Q) = (u i : ℚ) / Q := by
    rw [max_div_div_right (by positivity)]
    simp [u]
  change (finish (accumulate R A x + accumulate hit u x)).1 = roundRat (sparseMean _ _ _ _ _ _)
  rw [finish_word]
  apply congrArg roundRat
  simp only [sparseMean, hu, Prod.fst_add, Prod.snd_add, Nat.cast_add, Int.cast_add]
  rw [nr, nh, hr, hh, ← add_div, ← add_div, cancel_scale _ _ hQ]

end KVReads.Li.Accuracy
