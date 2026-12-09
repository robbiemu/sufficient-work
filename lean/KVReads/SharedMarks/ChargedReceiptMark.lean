module

public import KVReads.SharedMarks.ChargedVisitMarkLedger
public import KVReads.SharedMarks.ChargedPacketReader

/-! Mark and shifted-dot charges in the printable all-head receipt. -/

@[expose] public section

open scoped ENNReal

namespace KVReads.SharedMarks.ChargedPacketReader

open ChargedBits ChargedPayloadCache ChargedBF16Call ChargedReader ChargedFixedTariffs ChargedSeedCall

variable {H V n d k : ℕ} {δ : ℚ}

theorem sum_paidFrames (charge : PurchasedFrame H V n → ℕ) (vs : List (CallVisit H V n d k)) :
    ((vs.filterMap (fun v => v.outcome.elim (fun _ => none) some)).map charge).sum =
      (vs.map (fun v => v.outcome.elim (fun _ => 0) charge)).sum := by
  induction vs with
  | nil => rfl
  | cons v vs ih =>
    cases h : v.outcome <;> simp [h,ih]

theorem receipt_markWork (r : Receipt H V n d k) : r.markWork = markCharges r.visits :=
  sum_paidFrames _ _

theorem receipt_scoreWork (r : Receipt H V n d k) : r.scoreWork =
    (r.visits.map fun v => v.outcome.elim (fun _ => 0) PurchasedFrame.scoreWork).sum :=
  sum_paidFrames _ _

theorem receipt_markWork_eq [NeZero H] (input : Input H V n d) (δ : ℚ) (k : ℕ)
    (bank : Installed (shape H V d k δ)) (hp : parameters bank = input.prepare δ)
    (order : List (Fin H)) (z : Seeds (input.prepare δ) n k) (R : ℕ) (r : Receipt H V n d k)
    (hist : Followed (onlineCachedPacket input bank order (seedLocalBits (input.prepare δ) k z) R)
      (cachedInitial input k) [] r.visits)
    (hv : r.visits.map (eraseVisit (fun st => st.1.core) (fun f => f.frame.reply)) = liveVisits input δ k z)
    (nodup : ∀ v ∈ liveVisits input δ k z, ∀ f, v.outcome = .inr f → v.paid.Nodup) :
    (r.markWork : ℝ≥0∞) = liveMarkBill input δ k order z := by
  rw [receipt_markWork]
  refine followed_markBill_eq input δ k bank hp order z R _ hist ?_ ?_
  · intro v hm f hf
    let er := eraseVisit (Level := Fin (k+1)) (fun st : CachedState H n d V k => st.1.core)
      (fun f : PurchasedFrame H V n => f.frame.reply)
    have he : er v ∈ liveVisits input δ k z := hv ▸ List.mem_map.mpr ⟨v,hm,rfl⟩
    exact nodup (er v) he f.frame.reply (by simp [er,eraseVisit,hf])
  · rw [paidMarkTrace_replay,hv,liveVisits_replay]

end KVReads.SharedMarks.ChargedPacketReader
