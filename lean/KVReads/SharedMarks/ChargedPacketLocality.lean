module

public import KVReads.SharedMarks.ChargedPacketControl

/-! Agreement on the purchased reference row and hit rows preserves both
the packed FP32 result and its integer-arithmetic charge. -/

@[expose] public section

namespace KVReads.SharedMarks.ChargedPacketReader

open KVReads.Moments.Parity (FiniteBF16)
open ChargedBF16Call ChargedReader ChargedFixedTariffs ChargedPayloadWork

variable {ι : Type*} {H V n d k : ℕ} {δ : ℚ}

theorem reduce_congr_value (w : ι → ℕ) (v v' : ι → FiniteBF16) (xs : List ι)
    (h : ∀ i ∈ xs, v i=v' i) : reduce w v xs=reduce w v' xs := by
  induction xs with
  | nil => rfl
  | cons i xs ih =>
    have h0 := h i (by simp)
    have ht := ih (fun j hj => h j (by simp [hj]))
    simp only [reduce,h0,ht]

theorem storedCoordinate_congr_value (P : Structure) (u : ChargedExp.Interval) (N K level : ℕ)
    (xs : List ι) (v w : Option ι → Fin P.coordinates → FiniteBF16)
    (h0 : v none=w none) (hp : ∀ i∈xs, v (some i)=w (some i)) :
    storedCoordinate P u N K level xs v=storedCoordinate P u N K level xs w := by
  funext c
  have h (a : Option ι) (ha : a∈hitRows xs) : v a c=w a c := by
    cases a with
    | none => exact congrFun h0 c
    | some i => exact congrFun (hp i (by simpa [hitRows] using ha)) c
  simp only [storedCoordinate,sparseRun,coordinateRun,reduce_congr_value _ _ _ _ h]

theorem paidHead_congr_value (P : Structure) (u : ChargedExp.Interval) (K : ℕ) (active final : Bool)
    (level : ℕ) (paid : List ℕ) (test : Fin n → Bool)
    (v w : Option (Fin n) → Fin P.coordinates → FiniteBF16)
    (h0 : v none=w none) (hp : active=true → ∀ i ∈ (paidListRun n paid test).1, v (some i)=w (some i)) :
    paidHead u P K active final level paid test v=paidHead u P K active final level paid test w := by
  cases active with
  | false => simp [paidHead]
  | true =>
    have eq := storedCoordinate_congr_value P u (n+1) K level (paidListRun n paid test).1 v w h0 (hp rfl)
    simp only [paidHead,ite_true]
    rw [eq]

theorem coreFrame_congr_value (bank : Installed (shape H V d k δ))
    (v w : Option (Fin n) → Fin V → FiniteBF16)
    (test : Fin H → Fin n → Bool) (st : State (Fin H) n) (j : Fin (k+1)) (paid : List ℕ)
    (h0 : v none=w none)
    (hp : ∀ h∈st.active, ∀ i∈(paidListRun n paid (test h)).1, v (some i)=w (some i)) :
    coreFrame bank v test st j paid=coreFrame bank w test st j paid := by
  let P := shape H V d k δ
  let head (v' : Option (Fin n) → Fin V → FiniteBF16) (h : Fin H) := paidHead (bank.atHead h).2 P bank.result.1.2.1
    (decide (h∈st.active)) (decide (j=Fin.last k)) j.val paid (test h) v'
  have eq : head v=head w := by
    funext h
    exact paidHead_congr_value _ _ _ _ _ _ _ _ _ _ h0 (fun ha => hp h (of_decide_eq_true ha))
  unfold coreFrame
  rw [show (fun h => paidHead (bank.atHead h).2 (shape H V d k δ) bank.result.1.2.1
    (decide (h∈st.active)) (decide (j=Fin.last k)) j.val paid (test h) v)=head w from eq]

end KVReads.SharedMarks.ChargedPacketReader
