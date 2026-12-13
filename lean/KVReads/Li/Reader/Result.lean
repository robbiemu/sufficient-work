module

public import KVReads.Li.Reader.Stable
public import KVReads.Li.Cost.Ledger

/-! # The actual return value of the bit reader

This is a specification of the unbounded execution of query, independent
of a chosen fuel limit. No receipt is selected on divergence. Both cost
functions assign infinite cost in that case. -/

@[expose] public section

open MeasureTheory
open scoped ENNReal

namespace KVReads.Li

variable {b B m H : ℕ} [NeZero B] [NeZero m]

noncomputable section

def result (db : Cache b B m) (Q : Queries H) (R : Window B m) (V : Values B m)
    (f : Policy H) (z : Seeds B m) : Option (Receipt B m H) := by
  classical
  exact if h : ∃ r, ∃ fuel, query db Q R V f (streams z) fuel = some r then some h.choose else none

def incurred (db : Cache b B m) (Q : Queries H) (R : Window B m) (V : Values B m)
    (f : Policy H) (g : Receipt B m H → ℕ) (z : Seeds B m) : ℝ≥0∞ :=
  match result db Q R V f z with
  | none => ⊤
  | some r => g r

def queryWork (db : Cache b B m) (Q : Queries H) (R : Window B m) (V : Values B m)
    (f : Policy H) := incurred db Q R V f (Cost.work db Q R f)

def queryLines (db : Cache b B m) (Q : Queries H) (R : Window B m) (V : Values B m)
    (f : Policy H) := incurred db Q R V f (Cost.lines db Q R f)

/-- A divergent call would also count as a failure. -/
def failure (db : Cache b B m) (Q : Queries H) (R : Window B m) (V : Values B m) :
    Set (Seeds B m) :=
  {z | ¬∃ out, result db Q R V .paid z = some out ∧ Accurate (scores (source db) Q) V out.answers}

variable {db : Cache b B m} {Q : Queries H} {R : Window B m} {V : Values B m}
  {f : Policy H} {x : Streams B m} {z : Seeds B m} {r r' : Receipt B m H}

theorem query_unique {fuel k : ℕ} (hr : query db Q R V f x fuel = some r)
    (hr' : query db Q R V f x k = some r') : r = r' := by
  unfold query at hr hr'
  obtain ⟨a, ha, rfl⟩ := Option.map_eq_some_iff.mp hr
  obtain ⟨a', ha', rfl⟩ := Option.map_eq_some_iff.mp hr'
  rw [unique_reports ha ha']

theorem result_iff : result db Q R V f z = some r ↔
    ∃ fuel, query db Q R V f (streams z) fuel = some r := by
  unfold result
  split
  · rename_i h
    obtain ⟨k,hk⟩ := h.choose_spec
    exact ⟨fun he => ⟨k, hk.trans he⟩, fun ⟨_,hf⟩ => congrArg some (query_unique hk hf)⟩
  · rename_i h
    exact iff_of_false (by simp) (fun he => h ⟨r,he⟩)

theorem incurred_eq (hr : result db Q R V f z = some r) (g : Receipt B m H → ℕ) :
    incurred db Q R V f g z = (g r:ℝ≥0∞) := by rw [incurred, hr]

end
end KVReads.Li
