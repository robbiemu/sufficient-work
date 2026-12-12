module

public import KVReads.Halfspace.Sampling.Meter
public import KVReads.Halfspace.Sampling.Widths

/-!
# Bit charges for the executed sampler

The model uses indexed finite arrays. One word operation costs
`wordPrice N` on the live prefix. It covers a read, write, index update,
branch or arithmetic on words bounded by `counterWidth N`. A more precise
schoolbook price uses the actual operands of a comparison or division.
The input tape costs one bit per generated bit, even at untouched positions.
The sorted row-ID table is prepared by the enclosing writer. Here each
lookup pays for a walk from the start of that table.

The supplied test charge covers key reads, publication and the pair check.
Both failed and successful complete candidates incur this charge.
-/

@[expose] public section

namespace KVReads.Halfspace.Sampling.Meter

open SharedMarks.ChargedExp (schoolbook)

variable {N m s geoRate : ℕ}

/-- The group is read at its actual bit width and compared with m.
Budget eight word operations for addressing, extracting, tagging and
advancing the bounded loop. -/
def cellStep (N m : ℕ) (x : BitVec (Nat.clog 2 m)) : Option (Fin m) × ℕ :=
  (cell m x, Nat.clog 2 m + schoolbook x.toNat m + 8 * wordPrice N)

theorem cellStep_spec (hN : m ≤ N) (x : BitVec (Nat.clog 2 m)) :
    (cellStep N m x).1 = cell m x ∧ (cellStep N m x).2 ≤ 10 * wordPrice N := by
  refine ⟨rfl, ?_⟩
  have hc := sampler_arithmetic_le hN (group_fits hN x)
  have hw := group_length_le hN
  unfold cellStep
  dsimp
  omega

/-- One slot pays the tested groups and eight more word operations for its
output, loop setup and control. -/
def rowStep (N m : ℕ) (t : RowTape m) : Option (Fin m) × ℕ :=
  let r := first (cellStep N m) t
  (r.1, 8 * wordPrice N + r.2)

theorem rowStep_spec (hN : m ≤ N) (t : RowTape m) :
    (rowStep N m t).1 = row m t ∧ (rowStep N m t).2 ≤ 288 * wordPrice N := by
  obtain ⟨he, hc⟩ := first_spec _ _ (cellStep_spec hN) t
  refine ⟨he, ?_⟩
  simp only [rowStep]
  omega

/-- Walk over the sorted source IDs, with up to four word operations per
position including address advancement and the final ID read. -/
def lookupWork (N : ℕ) (ω : Draw m s) : ℕ :=
  ∑ i, 4 * ((ω i).val + 1) * wordPrice N

theorem lookupWork_le (N : ℕ) (ω : Draw m s) :
    lookupWork N ω ≤ s * (4 * m * wordPrice N) := by
  calc
    _ ≤ ∑ _i : Fin s, 4 * m * wordPrice N := Finset.sum_le_sum fun i _ =>
      Nat.mul_le_mul_right _ (Nat.mul_le_mul_left 4 (ω i).isLt)
    _ = _ := by simp

/-- Each branch reserves 32 additional word operations for the round
or counter loop, including setup, test dispatch and receipt updates. -/
private theorem price_le (hm : 0 < m) (hs : s ≤ sampleSize)
    {base ids geometry : ℕ} (hb : base ≤ s * (288 * wordPrice N))
    (hi : ids ≤ s * (4 * m * wordPrice N)) (hg : geometry ≤ m * geoRate) :
    32 * wordPrice N + base + ids + geometry ≤ m * (samplerRate N + geoRate) := by
  have hc : 32 + s*288 + s*4 ≤ 512 * (sampleSize+1) := by omega
  calc
    _ ≤ m * (32 * wordPrice N + s * (288 * wordPrice N)) +
        s * (4 * m * wordPrice N) + m * geoRate :=
      Nat.add_le_add (Nat.add_le_add ((Nat.add_le_add_left hb _).trans
        (Nat.le_mul_of_pos_left _ hm)) hi) hg
    _ = m * ((32 + s*288 + s*4) * wordPrice N + geoRate) := by ring
    _ ≤ _ := Nat.mul_le_mul_left _ (Nat.add_le_add_right (Nat.mul_le_mul_right _ hc) _)

def roundStep (N : ℕ) (check : Draw m s → Bool) (charge : Draw m s → ℕ)
    (t : RoundTape m s) : Option (Draw m s) × ℕ :=
  let c := batch (rowStep N m) t
  let base := 32 * wordPrice N + c.2
  match c.1 with
  | none => (none, base)
  | some ω => ((some ω).filter check, base + lookupWork N ω + charge ω)

theorem roundStep_spec (hm : 0 < m) (hN : m ≤ N) (hs : s ≤ sampleSize)
    (check : Draw m s → Bool) (charge : Draw m s → ℕ) (hg : ∀ ω, charge ω ≤ m * geoRate)
    (t : RoundTape m s) :
    (roundStep N check charge t).1 = attempt check t ∧
    (roundStep N check charge t).2 ≤ m * (samplerRate N + geoRate) := by
  obtain ⟨he, hc⟩ := batch_spec _ _ (rowStep_spec hN) t
  change (batch (rowStep N m) t).1 = candidate t at he
  cases h : candidate t with
  | none =>
    simp only [roundStep, he, h, attempt, Option.filter_none, true_and]
    simpa only [Nat.add_zero] using
      price_le (N := N) (geoRate := geoRate) hm hs hc (Nat.zero_le _) (Nat.zero_le _)
  | some ω =>
    simp only [roundStep, he, h, attempt, true_and]
    exact price_le hm hs hc (lookupWork_le _ _) (hg _)

/-- Counter decoding uses exactly these successive quotients. -/
theorem tuple_digit (hm : 0 < m) (i : ℕ) (j : Fin s) :
    (tuple hm s i j).val = (i / m^j.val) % m := by
  induction s generalizing i with
  | zero => exact Fin.elim0 j
  | succ s ih =>
    refine Fin.cases ?_ (fun k => ?_) j
    · simp [tuple]
    · simp only [tuple, Fin.cons_succ, ih, Fin.val_succ, Nat.div_div_eq_div_mul, pow_succ']

/-- Even though the counter limit can be shared, pay its s schoolbook
multiplications with every tuple. Each digit uses both quotient and
remainder on the current counter, plus eight control and storage operations. -/
def tupleWork (N m s i : ℕ) : ℕ :=
  ∑ j : Fin s, (schoolbook (m^j.val) m + 2 * schoolbook (i / m^j.val) m + 8 * wordPrice N)

theorem tupleWork_le (hm : 0 < m) (hN : m ≤ N) (hs : s ≤ sampleSize)
    {i : ℕ} (hi : i < m^s) :
    tupleWork N m s i ≤ s * (288 * wordPrice N) := by
  have hmax := counter_fits hN hs
  calc
    _ ≤ ∑ _j : Fin s, 11 * wordPrice N := by
      refine Finset.sum_le_sum fun j _ => ?_
      have hp := sampler_arithmetic_le hN ((Nat.pow_le_pow_right hm j.isLt.le).trans hmax)
      have hq := sampler_arithmetic_le hN ((Nat.div_le_self i (m^j.val)).trans (hi.le.trans hmax))
      omega
    _ ≤ _ := by
      rw [Finset.sum_const, Finset.card_univ, Fintype.card_fin, smul_eq_mul]
      exact Nat.mul_le_mul_left _ (Nat.mul_le_mul_right _ (by decide))

def tupleStep (N : ℕ) (hm : 0 < m) (check : Draw m s → Bool) (charge : Draw m s → ℕ)
    (i : ℕ) : Option (Draw m s) × ℕ :=
  let digits := unpack hm s i
  let ω := fun j : Fin s => digits[j]
  (if check ω then some ω else none,
    32 * wordPrice N + tupleWork N m s i + lookupWork N ω + charge ω)

theorem tupleStep_spec (hm : 0 < m) (hN : m ≤ N) (hs : s ≤ sampleSize)
    (check : Draw m s → Bool) (charge : Draw m s → ℕ) (hg : ∀ ω, charge ω ≤ m * geoRate)
    (i : ℕ) (hi : i < m^s) :
    (tupleStep N hm check charge i).1 = tryTuple hm check i ∧
    (tupleStep N hm check charge i).2 ≤ m * (samplerRate N + geoRate) := by
  refine ⟨rfl, ?_⟩
  simp only [tupleStep, unpack_eq]
  exact price_le hm hs (tupleWork_le hm hN hs hi) (lookupWork_le N (tuple hm s i))
    (hg (tuple hm s i))

/-- The instrumented execution follows the actual early exits. Bit
generation is charged in full before the first comparison. -/
def execute (N : ℕ) (hm : 0 < m) (check : Draw m s → Bool) (charge : Draw m s → ℕ)
    (t : Tape m s) : Receipt m s × ℕ :=
  let r := first (roundStep N check charge) t
  let base := bitBudget m s + r.2
  match r.1 with
  | some ω => (⟨ω, false, 0⟩, base)
  | none =>
    let z := scan (tupleStep N hm check charge) (m^s)
    match z.1 with
    | some (i, ω) => (⟨ω, true, m^s-i⟩, base + z.2)
    | none => (⟨fun _ => ⟨0, hm⟩, true, m^s⟩, base + z.2)

/-- The fixed reservation covers all reached operations and every candidate
charge, and metering leaves the complete receipt unchanged. -/
theorem execute_spec (hm : 0 < m) (hN : m ≤ N) (hs : s ≤ sampleSize)
    (check : Draw m s → Bool) (charge : Draw m s → ℕ) (hg : ∀ ω, charge ω ≤ m * geoRate)
    (t : Tape m s) :
    let price := m * (samplerRate N + geoRate)
    (execute N hm check charge t).1 = run hm check t ∧
      (execute N hm check charge t).2 ≤ bill price price (run hm check t) := by
  obtain ⟨hr, hp⟩ := first_spec _ _ (roundStep_spec hm hN hs check charge hg) t
  have hb := Nat.add_le_add_left hp (bitBudget m s)
  cases h : firstResult (attempt check) t with
  | some ω =>
    dsimp only [execute, run]
    rw [trials_eq, hr, h]
    exact ⟨rfl, hb.trans (Nat.le_add_right _ _)⟩
  | none =>
    dsimp only [execute, run]
    rw [trials_eq, hr, h]
    dsimp only
    obtain ⟨hz, hc⟩ := scan_spec _ _ (tupleStep_spec hm hN hs check charge hg)
    cases he : seek (tryTuple hm check) (m^s) with
    | some p =>
      rcases p with ⟨i, ω⟩
      rw [he, tests] at hc
      rw [hz, he]
      exact ⟨rfl, Nat.add_le_add hb hc⟩
    | none =>
      rw [he, tests] at hc
      rw [hz, he]
      exact ⟨rfl, Nat.add_le_add hb hc⟩

end KVReads.Halfspace.Sampling.Meter
