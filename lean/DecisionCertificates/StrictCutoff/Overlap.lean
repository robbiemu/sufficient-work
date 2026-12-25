module

public import DecisionCertificates.StrictCutoff.Signs

/-!
The compact second request in drafts/tc-online-reuse.md. K marks cached
candidate IDs and J marks queried IDs. The two tails are masked separately.
All sums here are exact in the given ring, including sums of stored entries.
No accuracy or reproducibility claim about the numerical kernel is used.
-/

@[expose] public section

namespace DecisionCertificates.StrictCutoff.Overlap

open Std Lean.Grind Signs

variable {ι α : Type}

section Ring

variable [CommRing α]

def dot (rows : List ι) (p q : ι → α) : α :=
  total rows fun i => p i * q i

private theorem dot_comm (rows : List ι) (p q : ι → α) : dot rows p q = dot rows q p := by
  simp [dot, CommRing.mul_comm]

private theorem dot_congr_left {rows : List ι} {p q : ι → α} (w : ι → α)
    (h : ∀ i ∈ rows, p i = q i) : dot rows p w = dot rows q w := by
  unfold dot total
  exact congrArg List.sum (List.map_congr_left fun i hi => congrArg (· * w i) (h i hi))

def mask (K : ι → Bool) (p : ι → α) (i : ι) : α :=
  if K i then 0 else p i

def inspected (rows : List ι) (p q : ι → α) (K J : ι → Bool) : α :=
  dot (rows.filter J) p q + dot (rows.filter fun i => K i && !J i) p q

def omitted (rows : List ι) (p q : ι → α) (K J : ι → Bool) : α :=
  dot rows (mask K p) (mask J q)

/-- Probing J and then reading K outside J counts their intersection once. -/
theorem split_overlap (rows : List ι) (p q : ι → α) (K J : ι → Bool) :
    dot rows p q = inspected rows p q K J + omitted rows p q K J := by
  induction rows with
  | nil => simp [dot, inspected, omitted, total, AddCommMonoid.zero_add]
  | cons i rows ih =>
    cases hj : J i <;> cases hk : K i <;>
      simp [dot, inspected, omitted, mask, total, hj, hk] at ih ⊢ <;> grind

variable {rows : List ι} {p q : ι → α}
variable [LE α] [IsLinearOrder α]

private theorem mask_nonneg (K : ι → Bool) (hp : ∀ i ∈ rows, 0 ≤ p i) :
    ∀ i ∈ rows, 0 ≤ mask K p i := by
  intro i hi
  unfold mask
  split
  · exact le_refl _
  · exact hp i hi

section Peak

variable [Max α] [LawfulOrderSup α]

/-- Zero is the peak of an empty or fully masked nonnegative tail. -/
def peak : List ι → (ι → α) → α
  | [], _ => 0
  | i :: rows, p => max (p i) (peak rows p)

private theorem le_peak (p : ι → α) (i : ι) (hi : i ∈ rows) : p i ≤ peak rows p := by
  induction rows with
  | nil => contradiction
  | cons j rows ih =>
    rw [peak]
    rcases List.mem_cons.mp hi with rfl | h
    · exact left_le_max
    · exact le_trans (ih h) right_le_max

end Peak

variable [LT α] [LawfulOrderLT α] [OrderedRing α]

private theorem total_nonneg (hp : ∀ i ∈ rows, 0 ≤ p i) : 0 ≤ total rows p := by
  induction rows with
  | nil => exact le_refl _
  | cons i rows ih =>
    have a := hp i List.mem_cons_self
    have b := ih fun j hj => hp j (List.mem_cons_of_mem i hj)
    change 0 ≤ p i + total rows p
    grind

private theorem dot_nonneg (hp : ∀ i ∈ rows, 0 ≤ p i) (hq : ∀ i ∈ rows, 0 ≤ q i) :
    0 ≤ dot rows p q :=
  total_nonneg fun i hi => OrderedRing.mul_nonneg (hp i hi) (hq i hi)

private theorem dot_le_left {b : α} (hb : ∀ i ∈ rows, p i ≤ b) (hq : ∀ i ∈ rows, 0 ≤ q i) :
    dot rows p q ≤ b * total rows q := by
  induction rows with
  | nil => simp [dot, total, Semiring.mul_zero]
  | cons i rows ih =>
    have h := OrderedRing.mul_le_mul_of_nonneg_right
      (hb i List.mem_cons_self) (hq i List.mem_cons_self)
    have tail := ih (fun j hj => hb j (List.mem_cons_of_mem i hj))
      (fun j hj => hq j (List.mem_cons_of_mem i hj))
    change p i * q i + dot rows p q ≤ b * (q i + total rows q)
    rw [Semiring.left_distrib]
    exact OrderedAdd.add_le_add h tail

variable [Max α] [LawfulOrderSup α] [Min α] [LawfulOrderInf α]

def tailBound (rows : List ι) (p q : ι → α) (K J : ι → Bool) : α :=
  let u := mask K p
  let w := mask J q
  min (peak rows u * total rows w) (total rows u * peak rows w)

/-- No ordering or top-k membership hypothesis on either mask is required. -/
theorem tail_bounds (hp : ∀ i ∈ rows, 0 ≤ p i) (hq : ∀ i ∈ rows, 0 ≤ q i)
    (K J : ι → Bool) :
    0 ≤ omitted rows p q K J ∧ omitted rows p q K J ≤ tailBound rows p q K J := by
  have hu := mask_nonneg K hp
  have hw := mask_nonneg J hq
  refine ⟨dot_nonneg hu hw, le_min_iff.mpr ⟨dot_le_left (le_peak _) hw, ?_⟩⟩
  unfold omitted
  rw [dot_comm, CommRing.mul_comm]
  exact dot_le_left (le_peak _) hu

end Ring

section Labels

variable [CommRing α] [DecidableEq ι]

def offLabel (y : ι) (p : ι → α) (i : ι) : α :=
  if y = i then 0 else p i

/- u and w are the off-label vectors. Their totals are P and Q. -/
def labelTerm (rows : List ι) (u w : ι → α) (y t : ι) : α :=
  if y = t then total rows u * total rows w else 0

def positive (rows : List ι) (u w : ι → α) (y t : ι) : α :=
  dot rows u w + labelTerm rows u w y t

def negative (rows : List ι) (u w : ι → α) (y t : ι) : α :=
  u t * total rows w + w y * total rows u

def known (rows : List ι) (u w : ι → α) (y t : ι) (K J : ι → Bool) : α :=
  inspected rows u w K J + labelTerm rows u w y t

variable {rows : List ι} {p u w : ι → α} {y t : ι}
variable [LE α] [IsLinearOrder α]

theorem offLabel_nonneg (y : ι) (hp : ∀ i ∈ rows, 0 ≤ p i) :
    ∀ i ∈ rows, 0 ≤ offLabel y p i := by
  intro i hi
  unfold offLabel
  split
  · exact le_refl _
  · exact hp i hi

variable [LT α] [LawfulOrderLT α] [OrderedRing α]
variable [Max α] [LawfulOrderSup α] [Min α] [LawfulOrderInf α]

/-- The reader knows a and b if the probed IDs include t and the query
provides w y. The inequalities hold for any masks, even if access to u t
would require a further probe. No normalization hypothesis is needed. -/
theorem compact_bounds (hy : y ∈ rows) (ht : t ∈ rows)
    (hu : ∀ i ∈ rows, 0 ≤ u i) (hw : ∀ i ∈ rows, 0 ≤ w i) (K J : ι → Bool) :
    let a := known rows u w y t K J
    let b := negative rows u w y t
    let A := positive rows u w y t
    0 ≤ a ∧ 0 ≤ b ∧ a ≤ A ∧ A ≤ a + tailBound rows u w K J := by
  have hP := total_nonneg hu
  have hQ := total_nonneg hw
  have selected (F : ι → Bool) : 0 ≤ dot (rows.filter F) u w :=
    dot_nonneg (fun i hi => hu i (List.mem_filter.mp hi).1)
      (fun i hi => hw i (List.mem_filter.mp hi).1)
  have label : 0 ≤ labelTerm rows u w y t := by
    unfold labelTerm
    split
    · exact OrderedRing.mul_nonneg hP hQ
    · exact le_refl _
  have first := selected J
  have second := selected (fun i => K i && !J i)
  have cross₁ := OrderedRing.mul_nonneg (hu t ht) hQ
  have cross₂ := OrderedRing.mul_nonneg (hw y hy) hP
  obtain ⟨lo, hi⟩ := tail_bounds hu hw K J
  dsimp only [known, positive, negative]
  rw [split_overlap rows u w K J]
  unfold inspected
  grind

end Labels

section Reader

/-- Lookup is constrained only on K. The storage layout is unspecified. -/
structure Summary (ι α : Type) where
  lookup : ι → α
  off : α
  tailPeak : α
  tailSum : α

variable [CommRing α] [Max α]

structure Summary.Valid (s : Summary ι α) (rows : List ι) (u : ι → α) (K : ι → Bool) : Prop where
  cached : ∀ i ∈ rows, K i = true → s.lookup i = u i
  off_eq : s.off = total rows u
  peak_eq : s.tailPeak = peak rows (mask K u)
  sum_eq : s.tailSum = total rows (mask K u)

variable [Min α] [DecidableEq ι]

/-- The candidate inputs are a summary and values probed on J. The query
supplies the entire off-label vector w. Output order is a, b, tail bound. -/
def read (rows : List ι) (s : Summary ι α) (probe w : ι → α) (y t : ι) (K J : ι → Bool) :
    α × α × α :=
  let Q := total rows w
  let rest := mask J w
  let a := dot (rows.filter J) probe w +
    dot (rows.filter fun i => K i && !J i) s.lookup w + (if y = t then s.off * Q else 0)
  let b := probe t * Q + w y * s.off
  (a, b, min (s.tailPeak * total rows rest) (s.tailSum * peak rows rest))

/-- The gather must reproduce the same entries throughout J. Checking
equality on K ∩ J alone does not discharge this obligation. -/
theorem read_eq {rows : List ι} {s : Summary ι α} {u probe : ι → α} {K J : ι → Bool}
    {t : ι} (saved : s.Valid rows u K) (gather : ∀ i ∈ rows, J i = true → probe i = u i)
    (ht : t ∈ rows) (queried : J t = true) (w : ι → α) (y : ι) :
    read rows s probe w y t K J =
      (known rows u w y t K J, negative rows u w y t, tailBound rows u w K J) := by
  have fresh : dot (rows.filter J) probe w = dot (rows.filter J) u w := by
    apply dot_congr_left
    intro i hi
    obtain ⟨mem, seen⟩ := List.mem_filter.mp hi
    exact gather i mem seen
  let rest := fun i => K i && !J i
  have stored : dot (rows.filter rest) s.lookup w = dot (rows.filter rest) u w := by
    apply dot_congr_left
    intro i hi
    obtain ⟨mem, seen⟩ := List.mem_filter.mp hi
    exact saved.cached i mem (Bool.and_eq_true_iff.mp seen).1
  unfold read
  rw [fresh, stored, gather t ht queried, saved.off_eq, saved.peak_eq, saved.sum_eq]
  rfl

end Reader

section Gradient

variable [Field α] {rows : List ι}

def normalize (rows : List ι) (M : ι → α) (i : ι) : α :=
  M i / total rows M

theorem normalized {M : ι → α} (hZ : total rows M ≠ 0) :
    total rows (normalize rows M) = 1 := by
  have scale (l : List ι) : total l (normalize rows M) = total l M * (total rows M)⁻¹ := by
    induction l with
    | nil => simp [total, Semiring.zero_mul]
    | cons i l ih =>
      change M i / total rows M + total l (normalize rows M) = (M i + total l M) * _
      rw [ih, Field.div_eq_mul_inv, Semiring.right_distrib]
  rw [scale, Field.mul_inv_cancel hZ]

theorem normalize_nonneg [LE α] [LT α] [IsLinearOrder α] [LawfulOrderLT α] [OrderedRing α]
    {M : ι → α} (hM : ∀ i ∈ rows, 0 ≤ M i) (hZ : total rows M ≠ 0) :
    ∀ i ∈ rows, 0 ≤ normalize rows M i := by
  intro i hi
  have positive := lt_of_le_of_ne (total_nonneg hM) (Ne.symm hZ)
  apply not_lt.mp
  intro neg
  have bad := OrderedRing.mul_neg_of_neg_of_pos neg positive
  rw [normalize, Field.div_mul_cancel hZ] at bad
  exact not_lt_of_ge (hM i hi) bad

variable [DecidableEq ι]

def score (rows : List ι) (p q : ι → α) (y t : ι) (H : α) : α :=
  H * dot rows (fun i => p i - oneHot y i) (fun i => q i - oneHot t i)

variable {p q : ι → α} {y t : ι}

private theorem isolate (distinct : rows.Nodup) (hy : y ∈ rows) (f : ι → α) :
    total rows f = total rows (offLabel y f) + f y := by
  suffices total rows f = total rows (offLabel y f) + (if y ∈ rows then f y else 0) by
    rwa [ite_eq_left hy] at this
  clear hy
  induction rows with
  | nil => simp [total, AddCommMonoid.zero_add]
  | cons i rows ih =>
    obtain ⟨fresh, rest⟩ := List.nodup_cons.mp distinct
    have tail := ih rest
    simp only [total, offLabel, List.map_cons, List.sum_cons, List.mem_cons] at tail ⊢
    grind

/-- The own-label residual equals the negative sum of all other entries. -/
private theorem shift_label (distinct : rows.Nodup) (hy : y ∈ rows)
    (hp : total rows p = 1) (r : ι → α) :
    dot rows (fun i => p i - oneHot y i) r =
      dot rows (offLabel y p) r - total rows (offLabel y p) * r y := by
  have mass := isolate distinct hy p
  have rest : offLabel y (fun i => (p i - oneHot y i) * r i) =
      (fun i => offLabel y p i * r i) := by
    funext i
    unfold offLabel oneHot
    split <;> grind
  unfold dot
  rw [isolate distinct hy (fun i => (p i - oneHot y i) * r i), rest]
  simp only [oneHot, ↓reduceIte]
  grind

/-- The exact normalized score is H(A − B) for both label cases, including
H = 0. Nonnegativity is needed only for the subsequent overlap bound. -/
theorem gradient_identity (distinct : rows.Nodup) (hy : y ∈ rows) (ht : t ∈ rows)
    (hp : total rows p = 1) (hq : total rows q = 1) (H : α) :
    score rows p q y t H =
      H * (positive rows (offLabel y p) (offLabel t q) y t -
        negative rows (offLabel y p) (offLabel t q) y t) := by
  have mass := isolate distinct ht q
  unfold score positive negative labelTerm
  rw [shift_label distinct hy hp, dot_comm, shift_label distinct ht hq, dot_comm]
  by_cases h : y = t
  · subst t
    have hz : offLabel y q y = 0 := by simp [offLabel]
    simp only [oneHot, ↓reduceIte]
    grind
  · have hz : offLabel t q y = q y := by simp [offLabel, Ne.symm h]
    simp only [oneHot, h, Ne.symm h, ↓reduceIte]
    grind

/-- The same decomposition for the normalized mass score in Signs. -/
theorem mass_identity {P R ω : ι → α} (distinct : rows.Nodup) (hy : y ∈ rows)
    (ht : t ∈ rows) (hZ : total rows (fun i => P i * ω i) ≠ 0)
    (hV : total rows R ≠ 0) (H : α) :
    let u := offLabel y (normalize rows fun i => P i * ω i)
    let w := offLabel t (normalize rows R)
    gradientScore rows P R ω y t H = H * (positive rows u w y t - negative rows u w y t) :=
  gradient_identity distinct hy ht (normalized hZ) (normalized hV) H

/-- Exact arithmetic at the interface of the compact reader. The bounds
apply before multiplying by H, whose sign is unrestricted. -/
theorem gradient_reader [LE α] [LT α] [IsLinearOrder α] [LawfulOrderLT α] [OrderedRing α]
    [Max α] [LawfulOrderSup α] [Min α] [LawfulOrderInf α]
    {s : Summary ι α} {probe : ι → α} {K J : ι → Bool}
    (distinct : rows.Nodup) (hy : y ∈ rows) (ht : t ∈ rows)
    (hp : total rows p = 1) (hq : total rows q = 1)
    (np : ∀ i ∈ rows, 0 ≤ p i) (nq : ∀ i ∈ rows, 0 ≤ q i)
    (saved : s.Valid rows (offLabel y p) K)
    (gather : ∀ i ∈ rows, J i = true → probe i = offLabel y p i)
    (queried : J t = true) (H : α) :
    let parts := read rows s probe (offLabel t q) y t K J
    let A := positive rows (offLabel y p) (offLabel t q) y t
    0 ≤ parts.1 ∧ 0 ≤ parts.2.1 ∧ parts.1 ≤ A ∧ A ≤ parts.1 + parts.2.2 ∧
      score rows p q y t H = H * (A - parts.2.1) := by
  dsimp only
  rw [read_eq saved gather ht queried]
  obtain ⟨ha, hb, lo, hi⟩ := compact_bounds hy ht
    (offLabel_nonneg y np) (offLabel_nonneg t nq) K J
  exact ⟨ha, hb, lo, hi, gradient_identity distinct hy ht hp hq H⟩

end Gradient

/-- For k = 2, swapping two unretained masses preserves the whole summary.
The two probes agree at the shared ID 2. Using the second probe for the
first candidate would give a positive lower bound for a negative score.
The final equality checks equal labels and negative H. -/
theorem stale_probe :
    let rows := [0, 1, 2, 3, 4, 5]
    let mass := fun (xs : List Rat) (i : Nat) => xs[i]?.getD 0 / 12
    let p := mass [1, 2, 4, 3, 1, 1]
    let p' := mass [1, 1, 4, 3, 1, 2]
    let q := mass [1, 1, 5, 1, 3, 1]
    let u := offLabel 0 p
    let u' := offLabel 0 p'
    let w := offLabel 1 q
    let K := fun i => i == 2 || i == 3
    let J := fun i => i == 1 || i == 2 || i == 4
    let s : Summary Nat Rat := ⟨mass [0, 0, 4, 3, 0, 0], 11/12, 2/12, 4/12⟩
    let fresh := read rows s u w 0 1 K J
    let stale := read rows s u' w 0 1 K J
    s.Valid rows u K ∧ s.Valid rows u' K ∧
    total rows p = 1 ∧ total rows p' = 1 ∧ total rows q = 1 ∧
    (∀ i ∈ rows, K i = true → J i = true → u i = u' i) ∧
    fresh = (26/144, 33/144, 4/144) ∧ omitted rows u w K J = 1/144 ∧
    fresh.1 + fresh.2.2 < fresh.2.1 ∧ score rows p q 0 1 1 = -6/144 ∧
    stale = (26/144, 22/144, 4/144) ∧ stale.2.1 < stale.1 ∧
    score rows p' q 0 1 1 = 6/144 ∧ score rows p q 0 0 (-1) = -150/144 := by
  dsimp only
  refine ⟨⟨?_, ?_, ?_, ?_⟩, ⟨?_, ?_, ?_, ?_⟩, ?_⟩ <;> decide +kernel

end DecisionCertificates.StrictCutoff.Overlap
