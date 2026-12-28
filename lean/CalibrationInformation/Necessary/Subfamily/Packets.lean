module

public import CalibrationInformation.Necessary.Subfamily.Books

/-! Both services encode the original raw batches. A finite code with
distinguishable representatives gives a sharp cap for fixed-width, prefix-free
and pointwise zero-error readers. The random-tape argument uses only finitely
many correctness events. -/

@[expose] public section

namespace CalibrationInformation.Necessary.Subfamily

open Filter

universe u

variable {g k : ℕ} {Answer : Type}

structure Problem (g k : ℕ) (Answer : Type) where
  input : Point g → Batches k
  allows : Point g → ℚ → Answer → Prop

namespace Problem

variable (p : Problem g k Answer)

def Fixed (bits : ℕ) : Prop :=
  ∃ (put : Batches k → Fin (2^bits)) (read : Fin (2^bits) → ℚ → Answer),
    ∀ x B, p.allows x B (read (put (p.input x)) B)

def Prefix (bits : ℕ) : Prop :=
  ∃ (put : Batches k → List Bool) (read : List Bool → ℚ → Answer),
    (∀ x B, p.allows x B (read (put (p.input x)) B)) ∧
    (∀ x, (put (p.input x)).length ≤ bits) ∧ InformationTheory.IsPrefixFree (Set.range (put ∘ p.input))

def ZeroError (bits : ℕ) {Ω : Type*} (good : Filter Ω) : Prop :=
  ∃ (put : Ω → Batches k → List Bool) (read : Ω → List Bool → ℚ → Answer),
    (∀ x B, ∀ᶠ ω in good, p.allows x B (read ω (put ω (p.input x)) B)) ∧
    (∀ x, ∀ᶠ ω in good, (put ω (p.input x)).length ≤ bits) ∧
    ∀ᶠ ω in good, InformationTheory.IsPrefixFree (Set.range (put ω ∘ p.input))

structure ExactWidth (width : ℕ) : Prop where
  fixed : ∀ bits, p.Fixed bits ↔ width ≤ bits
  prefixFree : ∀ bits, p.Prefix bits ↔ width ≤ bits
  zeroError : ∀ {Ω : Type u} (good : Filter Ω) [good.NeBot] (bits : ℕ), p.ZeroError bits good ↔ width ≤ bits

/-- The reader accepts a finite stored field. Different field values have
physical representatives with disjoint replies at some query from one finite set. -/
structure Code (Field : Type) where
  put : Batches k → Field
  read : Field → ℚ → Answer
  correct : ∀ x B, p.allows x B (read (put (p.input x)) B)
  sample : Field → Point g
  separating : ∃ q : Finset ℚ, ∀ i j : Field, i ≠ j → ∃ B ∈ q, ∀ a,
    ¬(p.allows (sample i) B a ∧ p.allows (sample j) B a)

variable {p} {Field : Type} [Fintype Field]

private theorem fixed_of_card [Nonempty Field] (c : p.Code Field) {bits : ℕ}
    (hc : Fintype.card Field ≤ 2^bits) : p.Fixed bits := by
  have size : Fintype.card Field ≤ Fintype.card (Fin (2^bits)) := by simpa only [Fintype.card_fin]
  obtain ⟨e⟩ := Function.Embedding.nonempty_of_card_le size
  refine ⟨e ∘ c.put, c.read ∘ Function.invFun e, fun x B ↦ ?_⟩
  simpa only [Function.comp_apply, Function.leftInverse_invFun e.injective (c.put (p.input x))] using c.correct x B

private theorem prefix_of_fixed {bits : ℕ} (h : p.Fixed bits) : p.Prefix bits := by
  classical
  obtain ⟨put,read,ok⟩ := h
  let e : Fin (2^bits) ≃ List.Vector Bool bits := Fintype.equivOfCardEq (by simp)
  let word (i) := (e i).toList
  have len (i) : (word i).length = bits := (e i).property
  have inj : Function.Injective word := fun _ _ eq ↦ e.injective (Subtype.ext eq)
  refine ⟨word ∘ put, read ∘ Function.invFun word, ?_, fun x ↦ (len _).le, ?_⟩
  · intro x B
    simpa only [Function.comp_apply, Function.leftInverse_invFun inj (put (p.input x))] using ok x B
  · rintro _ ⟨x,rfl⟩ _ ⟨y,rfl⟩ hpre
    exact hpre.eq_of_length ((len _).trans (len _).symm)

private theorem zeroError_of_prefix {bits : ℕ} (h : p.Prefix bits) {Ω : Type*} (good : Filter Ω) :
    p.ZeroError bits good := by
  obtain ⟨put,read,ok,cap,free⟩ := h
  exact ⟨fun _ ↦ put, fun _ ↦ read, fun x B ↦ Eventually.of_forall fun _ ↦ ok x B,
    fun x ↦ Eventually.of_forall fun _ ↦ cap x, Eventually.of_forall fun _ ↦ free⟩

private theorem zeroError_card_le (c : p.Code Field) {bits : ℕ} {Ω : Type*} {good : Filter Ω}
    [good.NeBot] (h : p.ZeroError bits good) : Fintype.card Field ≤ 2^bits := by
  obtain ⟨put,read,correct,cap,free⟩ := h
  obtain ⟨q,sep⟩ := c.separating
  have ok : ∀ᶠ ω in good, ∀ i, ∀ B ∈ q,
      p.allows (c.sample i) B (read ω (put ω (p.input (c.sample i))) B) :=
    eventually_all.mpr fun i ↦ (eventually_all_finset q).mpr fun B _ ↦ correct _ B
  have short : ∀ᶠ ω in good, ∀ i, (put ω (p.input (c.sample i))).length ≤ bits :=
    eventually_all.mpr fun _ ↦ cap _
  obtain ⟨ω, okω, shortω, freeω⟩ := (ok.and (short.and free)).exists
  let packet (i) := put ω (p.input (c.sample i))
  have inj : Function.Injective packet := by
    intro i j eq
    by_contra hne
    obtain ⟨B,hB,disjoint⟩ := sep i j hne
    have hj := okω j B hB
    change put ω (p.input (c.sample i)) = put ω (p.input (c.sample j)) at eq
    rw [← eq] at hj
    exact disjoint _ ⟨okω i B hB, hj⟩
  apply card_le_of_prefixFree_cap bits packet inj shortω
  exact freeω.anti (by rintro _ ⟨i,rfl⟩; exact ⟨c.sample i,rfl⟩)

theorem Code.exactWidth [Nonempty Field] (c : p.Code Field) (width : ℕ)
    (fits : ∀ bits, Fintype.card Field ≤ 2^bits ↔ width ≤ bits) : p.ExactWidth width := by
  have lower {bits} (hp : p.Prefix bits) : width ≤ bits :=
    (fits bits).mp (zeroError_card_le c (zeroError_of_prefix hp (⊤ : Filter Unit)))
  have upper {bits} (h : width ≤ bits) : p.Fixed bits := fixed_of_card c ((fits bits).mpr h)
  exact ⟨fun _ ↦ ⟨fun h ↦ lower (prefix_of_fixed h), upper⟩,
    fun _ ↦ ⟨lower, fun h ↦ prefix_of_fixed (upper h)⟩,
    fun good _ bits ↦ ⟨fun h ↦ (fits bits).mp (zeroError_card_le c h),
      fun h ↦ zeroError_of_prefix (prefix_of_fixed (upper h)) good⟩⟩

end Problem

end CalibrationInformation.Necessary.Subfamily
