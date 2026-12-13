module

public import KVReads.Li.Reader.Publication
public import KVReads.Li.Reader.Retrieval
public import KVReads.Li.Reader.Safety

/-! # A query of the published index

The plan below is selected and stored before the streams are consulted.
The two policies share one program. The integer searches, sample lists,
word vectors and arithmetic charges remain available in the receipt. -/

@[expose] public section

namespace KVReads.Li

open Halfspace (lookup precision)

structure Plan (B m H : ℕ) where
  searches : Purchases B m H
  summary : Summary B H
  levels : Vector Level H

structure Receipt (B m H : ℕ) where
  plan : Plan B m H
  samples : Reports B m H
  answers : Answers B m H

variable {b B m H : ℕ}

def Plan.grid (p : Plan B m H) := lookup p.levels

def Plan.threshold (p : Plan B m H) (h : Fin H) :=
  (p.grid h).threshold (precision (B*m))

def Receipt.ids (r : Receipt B m H) := reported r.answers

def Receipt.words (r : Receipt B m H) (h : Fin H) := (lookup r.answers h).words

variable [NeZero B] [NeZero m]

def prepare (db : Cache b B m) (Q : Queries H) (f : Policy H) : Plan B m H :=
  let r := purchase db Q
  let v := summarize m (peaks r)
  ⟨r, v, levelArray m v f⟩

/-- The issuing function has no further source of randomness. -/
def finish (s : Scores B m H) (R : Window B m) (V : Values B m) (w : ℕ)
    (p : Plan B m H) (r : Reports B m H) : Receipt B m H :=
  ⟨p, r, issue s p.summary p.grid R V w r⟩

/-- The argument fuel bounds the number of attempts observed per block.
A larger observation keeps every block's first successful attempt.
All inputs here are finite arrays or addressed streams of bits. -/
def query (db : Cache b B m) (Q : Queries H) (R : Window B m) (V : Values B m)
    (f : Policy H) (x : Streams B m) (fuel : ℕ) : Option (Receipt B m H) :=
  let p := prepare db Q f
  let s := scores (source db) Q
  let w := tariffBits B m H b f.bits
  (observe s p.summary p.grid w x fuel).map (finish s R V w p)

structure Ready (db : Cache b B m) (Q : Queries H) (f : Policy H) (p : Plan B m H) : Prop where
  bought : Purchased db Q p.searches
  derived : p.summary = summarize m (peaks p.searches)
  sound : Sound (scores (source db) Q) p.summary
  chosen : p.grid = freeze m p.summary f
  valid : Grid.Valid p.grid

variable {db : Cache b B m} {Q : Queries H} {f : Policy H} {p : Plan B m H}

theorem ready (hk : ∀ a, Index.Fits b (source db a)) (hq : ∀ h, Index.Fits b (Q h))
    (hf : f.Valid) : Ready db Q f (prepare db Q f) := by
  have bought := purchased hk hq
  have sound := bought.correct.sound
  exact ⟨bought, rfl, sound, rfl, freeze_valid sound hf⟩

theorem Ready.requested {t : Fin H → ℚ} (h : Ready db Q (.supplied t) p)
    (ht : ∀ i, 0 < t i) (i : Fin H) : p.threshold i = t i := by
  rw [Plan.threshold, h.chosen]
  exact supplied_value _ _ ht i

theorem Ready.paid (h : Ready db Q .paid p) : p.grid = paidLevel p.summary :=
  h.chosen.trans (freeze_paid ..)

theorem Ready.range (h : Ready db Q .paid p) (i : Fin H) :
    let D := mass (scores (source db) Q) i
    D / (m * (sampleBudget H:ℝ)) ≤ (p.threshold i:ℝ) ∧
      (p.threshold i:ℝ) ≤ 2*D / sampleBudget H := by
  rw [Plan.threshold, h.paid]
  exact h.sound.paid_range i

theorem Ready.budget [NeZero H] (h : Ready db Q .paid p) :
    (∑ j, (caps p.summary p.grid m j:ℝ)) ≤ 1 + H * (sampleBudget H:ℝ) := by
  rw [h.paid]
  exact Grid.budget h.sound

end KVReads.Li
