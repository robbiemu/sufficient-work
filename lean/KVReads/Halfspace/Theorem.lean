module

public import KVReads.Halfspace.Maintenance

/-!
# Certified attention from integer halfspace sums

The two theorems below start with the actual arrays. `construct` performs
the chronological appends, including every carry. Its published state is
queried with `nativeAttention` or `attention`. `Certified` binds each
head's numerical result, ordered trace and charge to that same run.
-/

@[expose] public section

namespace KVReads.Halfspace

open Moments.Parity (FiniteBF16)
open SharedMarks.ChargedWords (values)
open Filter Asymptotics

variable {n H : ℕ}

/-- Even allowing an adversary to choose the whole batch after publication,
the set of tapes on which a failing batch exists is empty. -/
structure EveryQuery {Tape Query : Type} (claim : Tape → Query → Prop) : Prop where
  all : ∀ s Q, claim s Q
  failure : Sampling.chance (fun s => ∃ Q, ¬ claim s Q) = 0

private theorem no_failures {Tape Query : Type} {claim : Tape → Query → Prop}
    (ok : ∀ s Q, claim s Q) : EveryQuery claim := by
  refine ⟨ok, (Sampling.chance_congr ?_).trans Sampling.chance_false⟩
  exact fun s => iff_false_intro fun ⟨Q, h⟩ => h (ok s Q)

/-- Native 128-coordinate finite BF16. The fixed 529-bit dot bound
requires precisely 530 maximum probes before the adaptive bin probes. -/
theorem native_attention (keys vals : Fin n → Fin 128 → FiniteBF16) (hn : 0 < n) (H : ℕ) :
    Maintained (rows keys) (rows vals) le_rfl 261 ∧
    EveryQuery (fun s (Q : Fin H → Fin 128 → FiniteBF16) =>
      let db := (construct (rows keys) (rows vals) le_rfl s).publish
      Certified db.forest (fun h => toUnits (Q h)) (fun _ => 529)
        (fun h => nativeWeights keys (Q h)) (values vals) 261 (nativeAttention db Q)) := by
  refine ⟨maintained _ _ le_rfl hn (native_keyWidth keys)
    (fun i j => native_units_bound (vals i j)), no_failures ?_⟩
  exact fun s Q => certified_native _ (construct_published _ _ le_rfl s) hn Q

/-- The same result with arbitrary signed integer key and query coordinates
in units of `2^-133`. Only values retain the finite BF16 restriction.
Maintenance depends on the key width alone and query work on both widths. -/
theorem lattice_attention (K : Fin n → Fin 128 → ℤ)
    (vals : Fin n → Fin 128 → FiniteBF16) (hn : 0 < n) (H : ℕ) :
    Maintained K (rows vals) le_rfl (keyWidth K) ∧
    EveryQuery (fun s (Q : Fin H → Fin 128 → ℤ) =>
      let db := (construct K (rows vals) le_rfl s).publish
      Certified db.forest Q (searchBits db Q) (fun h => latticeWeights K (Q h))
        (values vals) (bitLength K Q) (attention db Q)) := by
  have hv (i j) : (rows vals i j).natAbs ≤ 255*2^253 := native_units_bound (vals i j)
  refine ⟨maintained _ _ le_rfl hn le_rfl hv, no_failures ?_⟩
  intro s Q
  rw [← unitValues_units vals]
  exact certified_attention _ (construct_published _ _ le_rfl s) hn le_rfl hv Q

/-- A single sublinear function works for all keys, values, publication
tapes and queries on the stated width schedule. Its append counterpart is
an expected amortized upper bound for each fixed input history. -/
theorem uniform_lattice (H : ℕ) {B : ℕ → ℕ} (hb : Polylog B) :
    (fun n => callLimit H n (B n)) =o[atTop] (fun n : ℕ => (n:ℝ)) ∧
    (∃ a : ℝ, (fun n => appendLimit n (B n)) =O[atTop] fun n => (Real.log (n:ℝ))^a) ∧
    ∀ (n : ℕ) (_ : 0 < n) (K : Fin n → Fin 128 → ℤ)
      (vals : Fin n → Fin 128 → FiniteBF16) (s : Tree.Tapes n) (Q : Fin H → Fin 128 → ℤ),
      bitLength K Q ≤ B n →
      let db := (construct K (rows vals) le_rfl s).publish
      expectedWork K (rows vals) le_rfl / n ≤ appendLimit n (B n) ∧
      (callWork db.forest Q (searchBits db Q) (attention db Q) : ℝ) ≤ callLimit H n (B n) := by
  refine ⟨call_sublinear H hb, append_polylog hb, ?_⟩
  intro n hn K vals s Q h
  have hk : keyWidth K ≤ B n := (le_max_left _ _).trans ((le_max_right _ _).trans h)
  have hw := maintained K (rows vals) le_rfl hn hk (fun i j => native_units_bound (vals i j))
  exact ⟨hw.amortized, ((lattice_attention K vals hn H).2.all s Q).bill.trans
    (callLimit_mono h H n)⟩

/-- The native specialization has a constant width schedule. -/
theorem native_growth (H : ℕ) :
    (fun n => callLimit H n 261) =o[atTop] (fun n : ℕ => (n:ℝ)) ∧
    ∃ a : ℝ, (fun n => appendLimit n 261) =O[atTop] fun n => (Real.log (n:ℝ))^a :=
  ⟨call_sublinear H (polylog_fixed 261), append_polylog (polylog_fixed 261)⟩

end KVReads.Halfspace
