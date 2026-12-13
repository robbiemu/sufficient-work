module

public import KVReads.Li.Reader.Locality
public import KVReads.Li.Reader.Stable

/-! # The query with the integer directory held fixed

Separating the original-data callbacks from the directory lets us
express a precise skip guarantee. The directory may still read encoded
keys, and changing a key at publication can change the directory. -/

@[expose] public section

open scoped ENNReal

namespace KVReads.Li

open Finset
open Halfspace (lookup)

variable {b B m H : ℕ} [NeZero B] [NeZero m] {db : Cache b B m}
  {Q : Queries H} {R : Window B m} {V : Values B m} {f : Policy H}
  {z : Seeds B m} {r : Reports B m H}

/-- Keep only the integer batches in the given purchases, then call
the original score and value functions on demand. -/
def afterSearch (b : ℕ) (batches : Purchases B m H) (s : Scores B m H)
    (R : Window B m) (V : Values B m) (f : Policy H) (x : Streams B m) (fuel : ℕ) :=
  let r := rescore b batches s
  let v := summarize m (peaks r)
  let p : Plan B m H := ⟨r, v, levelArray m v f⟩
  let w := tariffBits B m H b f.bits
  (observe s v p.grid w x fuel).map (finish s R V w p)

theorem afterSearch_eq (db : Cache b B m) (Q : Queries H) (R : Window B m)
    (V : Values B m) (f : Policy H) (x : Streams B m) (fuel : ℕ) :
    afterSearch b (purchase db Q) (scores (source db) Q) R V f x fuel =
      query db Q R V f x fuel := by
  rw [afterSearch, rescore_eq]
  rfl

/-- An original value outside the window is needed only for a reported
hit. A key can also be needed to re-score a winner or test a proposal. -/
structure Access (db : Cache b B m) (Q : Queries H) (R : Window B m) (V : Values B m)
    (f : Policy H) (z : Seeds B m) (r : Reports B m H) : Prop where
  unchanged : ∀ (s' : Scores B m H) (V' : Values B m),
    (∀ h a, a ∈ keyRows (prepare db Q f) R r → scores (source db) Q h a = s' h a) →
    (∀ a ∈ valueRows R r, V a = V' a) → ∀ fuel,
    afterSearch b (purchase db Q) s' R V' f (streams z) fuel =
      query db Q R V f (streams z) fuel
  empty : ∀ j, (lookup r j).proposals = ∅ → ∀ attempt,
    let p := prepare db Q f
    Marks.delivered (caps p.summary p.grid m j) (streams z j) attempt = 0
  count : proposalCount (prepare db Q f) z = (proposed r:ℝ≥0∞)
  keys : (keyRows (prepare db Q f) R r).card ≤ B * H + (addresses R).card + proposed r
  values : valueRows R r ⊆ addresses R ∪ proposals r

private theorem map_agrees {α β : Type} {x : Option α} {g g' : α → β}
    (h : ∀ a, x = some a → g a = g' a) : x.map g = x.map g' := by
  cases x with
  | none => rfl
  | some a => exact congrArg some (h a rfl)

variable [NeZero H]

theorem access (hp : Ready db Q f (prepare db Q f)) (hz : Coupled (prepare db Q f) z)
    (hr : Matched (scores (source db) Q) (prepare db Q f).summary (prepare db Q f).grid z r)
    {k : ℕ} (seen : observe (scores (source db) Q) (prepare db Q f).summary
      (prepare db Q f).grid (tariffBits B m H b f.bits) (streams z) k = some r)
    (R : Window B m) (V : Values B m) : Access db Q R V f z r := by
  refine ⟨?_, empty_block hp.sound hp.valid hz hr, hr.count, keyRows_le .., hr.values R⟩
  intro s' V' hs hv fuel
  have hw := precision_le B m H b f.bits
  have same := rescore_local db Q (s := s') (fun h a ha =>
    hs h a (mem_union_left _ (mem_union_left _ ha)))
  have sampled := observe_local hp.sound hp.valid hw hz hr
    (fun h a ha => hs h a (mem_union_right _ ha)) fuel
  have output := issue_local (prepare db Q f).summary (prepare db Q f).grid
    (tariffBits B m H b f.bits) (fun h a ha => hs h a (ha.elim
      (fun hw => mem_union_left _ (mem_union_right _ hw))
      (fun hh => mem_union_right _ (hr.subset R h hh)))) hv
  rw [afterSearch, same]
  let p := prepare db Q f
  let s := scores (source db) Q
  let w := tariffBits B m H b f.bits
  change (observe s' p.summary p.grid w (streams z) fuel).map (finish s' R V' w p) =
    (observe s p.summary p.grid w (streams z) fuel).map (finish s R V w p)
  change observe s p.summary p.grid w (streams z) fuel =
    observe s' p.summary p.grid w (streams z) fuel at sampled
  rw [← sampled]
  refine map_agrees fun a he => ?_
  have eq : a = r := unique_reports he seen
  subst a
  exact congrArg (Receipt.mk p r) output.symm

end KVReads.Li
