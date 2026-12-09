module

public import KVReads.SharedMarks.ChargedFixedTariffs

/-! Installed fixed-format bounds shared by every visited state and completion. -/

@[expose] public section

namespace KVReads.SharedMarks.ChargedFixedTariffs

open KVReads.Moments.Parity (FiniteBF16)
open ChargedPayloadWork

abbrev HeaderRun := (ChargedExp.Interval × ChargedExp.Interval) × ℕ

structure Installed (P : Structure) where
  raw : List HeaderRun
  length_eq : raw.length = P.heads
  result : (NatRatio × ℕ × ℕ) × ℕ

def Installed.atHead {P : Structure} (v : Installed P) (h : Fin P.heads) : ChargedExp.Interval × ChargedExp.Interval :=
  (v.raw[h.val]'(v.length_eq.symm ▸ h.isLt)).1

def install (P : Structure) (n : ℕ) (q : Fin P.heads → ChargedScores.Key P.keyDim)
    (ref lo hi : ChargedScores.Key P.keyDim) : Installed P :=
  let runs := List.ofFn fun h => paidHeaderRun (q h) ref lo hi
  let R := ratioScan (runs.map fun t => ratioFields t.1.1 t.1.2)
  let K := targetRun R.1 P.β
  ⟨runs,by simp [runs], ((R.1,K.1,4*K.1+3*n.size),
    (runs.map Prod.snd).sum+R.2+K.2+40*(base P+ChargedGrid.addressWidth n)^2)⟩

theorem install_result (P : Structure) (n : ℕ) (q : Fin P.heads → ChargedScores.Key P.keyDim)
    (ref lo hi : ChargedScores.Key P.keyDim) :
    (install P n q ref lo hi).result=setupRun P n q ref lo hi := rfl

theorem install_atHead (P : Structure) (n : ℕ) (q : Fin P.heads → ChargedScores.Key P.keyDim)
    (ref lo hi : ChargedScores.Key P.keyDim) (h : Fin P.heads) :
    (install P n q ref lo hi).atHead h = (paidHeaderRun (q h) ref lo hi).1 := by
  simp [install,Installed.atHead]

def highInterval {d : ℕ} (q ref lo hi : ChargedScores.Key d) : ChargedExp.Interval :=
  let C := ChargedScores.fixedCap d
  ChargedExp.enclosure (ChargedScores.shiftedDot q (ChargedScores.highKey q lo hi) ref) d C (2*C+1)

theorem paid_high {d : ℕ} (q ref lo hi : ChargedScores.Key d) :
    (paidHeaderRun q ref lo hi).1.2 = highInterval q ref lo hi := by
  have hq (x : FiniteBF16) : ChargedScores.units x<0 ↔ x.toRat<0 := by
    rw [ChargedScores.units_exact,div_lt_iff₀ (by positivity),zero_mul]; exact_mod_cast Iff.rfl
  have he : (fun j => if ChargedScores.units (q j)<0 then lo j else hi j) = ChargedScores.highKey q lo hi := by
    funext j; simp only [ChargedScores.highKey,hq]
  simp only [paidHeaderRun,he,(dotRun_spec ..).1,ChargedExp.enclosureRun_value,highInterval]

def storedGate (P : Structure) (upper : ChargedExp.Interval) (n K level count : ℕ) :=
  headerGateRun P.α P.β upper n K P.levels level count

def storedCoordinate {ι : Type*} (P : Structure) (upper : ChargedExp.Interval) (n K level : ℕ)
    (hits : List ι) (v : Option ι → Fin P.coordinates → FiniteBF16) (j : Fin P.coordinates) :=
  let p := sparseCodes upper n K P.levels level
  sparseRun p.1 p.2 hits v j

def storedHead {ι : Type*} (P : Structure) (upper : ChargedExp.Interval) (n K level : ℕ)
    (hits : List ι) (v : Option ι → Fin P.coordinates → FiniteBF16) :=
  assembleHead P.coordinates (storedGate P upper n K level hits.length) (storedCoordinate P upper n K level hits v)

theorem storedHead_eq {ι : Type*} (P : Structure) (n K level : ℕ)
    (q ref lo hi : ChargedScores.Key P.keyDim) (hits : List ι) (v : Option ι → Fin P.coordinates → FiniteBF16) :
    storedHead P (paidHeaderRun q ref lo hi).1.2 n K level hits v = headRun P q ref lo hi n K level hits v := by
  rw [paid_high]; rfl

/-- The last level skips the early gate. A head that has already frozen skips
both arithmetic primitives; a check that does not issue skips all value coordinates. -/
def actualHeadCost {ι : Type*} (P : Structure) (upper : ChargedExp.Interval) (n K level : ℕ)
    (hits : List ι) (v : Option ι → Fin P.coordinates → FiniteBF16) (checked final issued : Bool) : ℕ :=
  if checked then (if final then 0 else (storedGate P upper n K level hits.length).2) +
    (if issued then ∑ j, (storedCoordinate P upper n K level hits v j).2 else 0) else 0

theorem actualHeadCost_le {ι : Type*} (P : Structure) (upper : ChargedExp.Interval) (n K level : ℕ)
    (hits : List ι) (v : Option ι → Fin P.coordinates → FiniteBF16) (checked final issued : Bool) :
    actualHeadCost P upper n K level hits v checked final issued ≤ (storedHead P upper n K level hits v).2 := by
  cases checked <;> cases final <;> cases issued <;> simp [actualHeadCost,storedHead,assembleHead]

end KVReads.SharedMarks.ChargedFixedTariffs
