module

public import KVReads.Li.Marks

/-!
# Measurability of finite executions

Fix the cap and the rational box program. All attempts up to a given
fuel bound factor through one finite table of binary prefixes, even
when the supplied seeds lie outside the unit interval. Thus every
subset of the possible observations has a measurable preimage.
The table in this proof is never allocated by the bit reader.
-/

@[expose] public section

open MeasureTheory Set

namespace KVReads.Li.Marks

open SharedMarks ChargedBits ChargedRefinement

instance report_countable (m H : ℕ) : Countable (Report m H) :=
  Function.Injective.countable (f := fun a : Report m H => (a.ids,a.proposals)) (by
    rintro ⟨_,_⟩ ⟨_,_⟩ h
    simpa using h)

instance receipt_countable (m H : ℕ) : Countable (Receipt m H) :=
  Function.Injective.countable (f := fun a : Receipt m H => (a.toReport,a.fee)) (by
    rintro ⟨_,_⟩ ⟨_,_⟩ h
    simpa using h)

variable {m H b : ℕ}

/-- Every available gap word and local word, up to a fixed width. -/
abbrev PrefixTable (m b : ℕ) :=
  (Fin (m+1) → Fin b → Bool) × (Fin m → Fin b → Bool)

def prefixes (b : ℕ) (x : Bits m) : PrefixTable m b :=
  (fun j k => x.gap j k.val, fun i k => x.mark i k.val)

def extendWord (u : Fin b → Bool) (k : ℕ) : Bool :=
  if h : k < b then u ⟨k,h⟩ else false

def extend (w : PrefixTable m b) : Bits m :=
  ⟨fun j => extendWord (w.1 j), fun i => extendWord (w.2 i)⟩

private theorem extend_read (u : ℕ → Bool) {a : ℕ} (ha : a ≤ b) :
    readPrefix (extendWord (fun k : Fin b => u k.val)) a = readPrefix u a := by
  induction a with
  | zero => rfl
  | succ a ih =>
    rw [readPrefix, readPrefix, ih (by omega)]
    simp [extendWord, show a < b from ha]

private theorem extend_attempt (c : ℚ) (box : Boxes m H) (x : Bits m)
    (r : ℕ) (h : precision m r ≤ b) :
    attempt c box (extend (prefixes b x)) r = attempt c box x r := by
  have hg : draw c (precision m r) (extend (prefixes b x)) = draw c (precision m r) x := by
    funext j s
    simp only [draw, extend, prefixes, extend_read _ h]
  have hl : row box (precision m r) (extend (prefixes b x)) = row box (precision m r) x := by
    funext i
    simp only [row, extend, prefixes, extend_read _ h]
  simp only [attempt, gaps, hg, hl]

/-- Replacing every suffix beyond the observation's maximum possible
precision by zeros preserves the result and charge of every branch. -/
theorem observe_prefixes (c : ℚ) (p d : ℕ) (box : Boxes m H) (x : Bits m)
    (r fuel : ℕ) (h : precision m (r+fuel) ≤ b) :
    observe c p d box (extend (prefixes b x)) r fuel = observe c p d box x r fuel := by
  induction fuel generalizing r with
  | zero => rfl
  | succ fuel ih =>
    have hp : precision m r ≤ b := by unfold precision at *; omega
    have ht : precision m (r+1+fuel) ≤ b := by rwa [show r+1+fuel = r+(fuel+1) by omega]
    rw [observe, observe, extend_attempt c box x r hp, ih (r+1) ht]

private theorem bit_measurable (k : ℕ) : Measurable (fun w : ℝ => uniformBit w k) := by
  have hp (b : ℕ) : Measurable (prefixWord b) := by unfold prefixWord; fun_prop
  exact (Measurable.of_discrete (f := fun x : ℤ × ℤ => decide (x.2 = 2*x.1+1))).comp
    ((hp k).prodMk (hp (k+1)))

theorem prefixes_measurable (m b : ℕ) :
    Measurable (fun z : Seed m => prefixes b (digits z)) := by
  unfold prefixes
  apply Measurable.prodMk
  · apply measurable_pi_iff.2
    intro j
    apply measurable_pi_iff.2
    intro k
    exact (bit_measurable k.val).comp (gap_preserving j).measurable
  · apply measurable_pi_iff.2
    intro i
    apply measurable_pi_iff.2
    intro k
    exact (bit_measurable k.val).comp (local_preserving i).measurable

/-- This includes the exact charged observation on fuel exhaustion. -/
theorem observe_preimage (c : ℚ) (p d : ℕ) (box : Boxes m H) (r fuel : ℕ)
    (S : Set (Option (Report m H) × ℕ)) :
    MeasurableSet ((fun z : Seed m => observe c p d box (digits z) r fuel) ⁻¹' S) := by
  let w := precision m (r+fuel)
  let T := {t : PrefixTable m w | observe c p d box (extend t) r fuel ∈ S}
  have he : (fun z : Seed m => observe c p d box (digits z) r fuel) ⁻¹' S =
      (fun z : Seed m => prefixes w (digits z)) ⁻¹' T := by
    ext z
    change observe c p d box (digits z) r fuel ∈ S ↔
      observe c p d box (extend (prefixes w (digits z))) r fuel ∈ S
    rw [observe_prefixes c p d box (digits z) r fuel (le_refl w)]
  rw [he]
  exact prefixes_measurable m w (MeasurableSet.of_discrete (s := T))

/-- All finite-run events, without any validity, coupling, or support
hypothesis. This covers arbitrary predicates on IDs and charged fees. -/
theorem run_preimage (c : ℚ) (p d : ℕ) (box : Boxes m H) (fuel : ℕ)
    (S : Set (Option (Receipt m H))) :
    MeasurableSet ((fun z : Seed m => run c p d box (digits z) fuel) ⁻¹' S) :=
  observe_preimage c p d box 0 fuel {a | (a.1.map fun t => (⟨t,a.2⟩ : Receipt m H)) ∈ S}

end KVReads.Li.Marks
