module

public import KVReads.SharedMarks.ChargedPerRowLedger

/-! A row's local prefix is initialized exactly at its first paid band and
then passed between actual controller states. These per-row fees add up to
the frame marks observed by the funded run. -/

@[expose] public section

open scoped ENNReal

namespace KVReads.SharedMarks.ChargedPacketReader

open ChargedPayloadCache ChargedSeedCall ChargedReader ChargedBF16Call ChargedFixedTariffs ChargedDiscovery ChargedBits

variable {H V n d k : ℕ} {δ : ℚ}

abbrev PacketVisit (H V n d k : ℕ) :=
  Visit (Fin (k+1)) (CachedState H n d V k) (PurchasedFrame H V n)

def paidMarkTrace : List (PacketVisit H V n d k) → Run (Fin (k+1)) (Reply (Fin H) (Fin V) n)
  | [] => .finished
  | v::vs => match v.outcome with
    | .inl trigger => .overrun v.level v.old v.bought trigger
    | .inr f => .completed v.level v.paid f.frame.reply (paidMarkTrace vs)

theorem paidMarkTrace_replay (vs : List (PacketVisit H V n d k)) :
    paidMarkTrace vs = replayVisits (vs.map (eraseVisit (fun st => st.1.core) (fun f => f.frame.reply))) := by
  induction vs with
  | nil => rfl
  | cons v vs ih =>
    cases h : v.outcome <;> simp [paidMarkTrace,replayVisits,eraseVisit,h,ih,Visit.paid]

def rowCharges (i : Fin n) (vs : List (PacketVisit H V n d k)) : ℕ :=
  (vs.map (fun v => v.outcome.elim (fun _ => 0) (fun f => atRow i f.frame.markFees))).sum

def markCharges (vs : List (PacketVisit H V n d k)) : ℕ :=
  (vs.map (fun v => v.outcome.elim (fun _ => 0) (fun f => f.frame.markFee))).sum

def ValidRow (i : Fin n) (s : CachedState H n d V k) (old : List ℕ)
    (run : Run (Fin (k+1)) (Reply (Fin H) (Fin V) n)) (h : RowHandle k) : Prop :=
  (s.1.handles i=some h ∧ i.val ∈ old) ∨
    (s.1.handles i=none ∧ ∀ l, firstPaid i.val run=some l → h=RowHandle.install l)

def VisitsNodup (vs : List (PacketVisit H V n d k)) : Prop :=
  ∀ v ∈ vs, ∀ f, v.outcome = .inr f → v.paid.Nodup

private theorem valid_before (i : Fin n) (s : CachedState H n d V k) (old paid : List ℕ)
    (j : Fin (k+1)) (f : PurchasedFrame H V n) (tail : List (PacketVisit H V n d k))
    (h : RowHandle k) (hr : ValidRow i s old (.completed j paid f.frame.reply (paidMarkTrace tail)) h)
    (hi : i ∈ retained n paid) : (s.1.handles i).getD (RowHandle.install j) = h := by
  rcases hr with ⟨hs,_⟩|⟨hs,hj⟩
  · simp [hs]
  · rw [hs,Option.getD_none]
    exact (hj j (by simp [firstPaid,(mem_retained paid i).1 hi])).symm

theorem followed_rowCharges (input : Input H V n d) (bank : Installed (shape H V d k δ))
    (order : List (Fin H)) (bits : Fin (k+1) → Fin n → ℕ → Bool) (R : ℕ) (i : Fin n)
    {s old vs} (history : Followed (onlineCachedPacket input bank order bits R) s old vs)
    (hs : s.2.Valid input) (hn : VisitsNodup vs) (h : RowHandle k) (ready : ValidRow i s old (paidMarkTrace vs) h) :
    ∃ xs after, rowVisitFees input (parameters bank) order i bits R (paidMarkTrace vs) h =
      some (xs,after,rowCharges i vs) := by
  induction history generalizing h with
  | done => exact ⟨[],h,rfl⟩
  | overrun => exact ⟨[],h,rfl⟩
  | halt j s old ranks bought f step =>
    let v : PacketVisit H V n d k := ⟨j,s,old,ranks,bought,.inr f⟩
    have hnodup : v.paid.Nodup := hn v (by simp [v]) f rfl
    obtain ⟨yes,no⟩ := cachedRow_step input bank order bits R s hs j v.paid hnodup step i
    by_cases hi : i ∈ retained n v.paid
    · obtain ⟨xs,after,hx,_⟩ := yes hi
      rw [valid_before i s old v.paid j f [] h ready hi] at hx
      refine ⟨xs,after,?_⟩
      change rowVisitFees _ _ _ _ _ _ (.completed j v.paid f.frame.reply .finished) h = some _
      simp only [rowVisitFees,ite_eq_left hi]
      simpa [rowCharges] using hx
    · exact ⟨[],h,by
        change rowVisitFees _ _ _ _ _ _ (.completed j v.paid f.frame.reply .finished) h = some _
        rw [rowVisitFees,ite_eq_right hi]
        simp [rowVisitFees,rowCharges,(no hi).1]⟩
  | more j s old ranks bought f next tail step rest ih =>
    let v : PacketVisit H V n d k := ⟨j,s,old,ranks,bought,.inr f⟩
    have hnodup : v.paid.Nodup := hn v (by simp [v]) f rfl
    have htail : VisitsNodup tail := fun x hx => hn x (List.mem_cons_of_mem v hx)
    have hv := onlineCachedPacket_valid input bank order bits R s hs j v.paid step
    obtain ⟨yes,no⟩ := cachedRow_step input bank order bits R s hs j v.paid hnodup step i
    by_cases hi : i ∈ retained n v.paid
    · obtain ⟨batch,carry,hb,hcarry⟩ := yes hi
      rw [valid_before i s old v.paid j f tail h ready hi] at hb
      obtain ⟨xs,after,he⟩ := ih hv htail carry (.inl ⟨hcarry next rfl,(mem_retained _ _).1 hi⟩)
      refine ⟨batch++xs,after,?_⟩
      change rowVisitFees _ _ _ _ _ _ (.completed j v.paid f.frame.reply (paidMarkTrace tail)) h = some _
      simp only [rowVisitFees,ite_eq_left hi]
      rw [hb]
      dsimp only [bind,Option.bind]
      rw [he]
      rfl
    · obtain ⟨hfee,hcarry⟩ := no hi
      have hnmem : i.val ∉ v.paid := fun hm => hi ((mem_retained _ _).2 hm)
      have hold : i.val ∉ old := fun hm => hnmem (List.mem_merge.mpr (.inl hm))
      have hready : ValidRow i next v.paid (paidMarkTrace tail) h := by
        rcases ready with ⟨_,hm⟩|⟨_,birth⟩
        · exact (hold hm).elim
        · refine .inr ⟨hcarry next rfl,fun l hl => birth l ?_⟩
          change (if i.val ∈ v.paid then some j else firstPaid i.val (paidMarkTrace tail)) = some l
          rwa [ite_eq_right hnmem]
      obtain ⟨xs,after,he⟩ := ih hv htail h hready
      refine ⟨xs,after,?_⟩
      change rowVisitFees _ _ _ _ _ _ (.completed j v.paid f.frame.reply (paidMarkTrace tail)) h = some _
      rw [rowVisitFees,ite_eq_right hi]
      simpa [rowCharges,hfee] using he

theorem sum_atRow (fees : List (Fin n × ℕ)) : ∑ i, atRow i fees = (fees.map Prod.snd).sum := by
  induction fees with
  | nil => simp [atRow]
  | cons a tail ih =>
    rcases a with ⟨j,fee⟩
    simp [atRow,Finset.sum_add_distrib,ih]

theorem sum_rowCharges (vs : List (PacketVisit H V n d k)) : ∑ i, rowCharges i vs = markCharges vs := by
  induction vs with
  | nil => simp [rowCharges,markCharges]
  | cons v vs ih =>
    change (∑ i, (v.outcome.elim (fun _ => 0) (fun f => atRow i f.frame.markFees) + rowCharges i vs)) =
      v.outcome.elim (fun _ => 0) (fun f => f.frame.markFee) + markCharges vs
    rw [Finset.sum_add_distrib,ih]
    cases h : v.outcome with
    | inl r => simp
    | inr f => simp [Frame.markFee,sum_atRow]

private theorem rowVisitFees_never (input : Input H V n d) (p : Parameters (Fin H)) (order : List (Fin H))
    (i : Fin n) (bits : Fin (k+1) → Fin n → ℕ → Bool) (R : ℕ)
    (run : Run (Fin (k+1)) (Reply (Fin H) (Fin V) n)) (h : RowHandle k) (hn : firstPaid i.val run = none) :
    rowVisitFees input p order i bits R run h = some ([],h,0) := by
  induction run with
  | finished | overrun => rfl
  | completed j paid reply tail ih =>
    by_cases hm : i.val ∈ paid
    · simp [firstPaid,hm] at hn
    · exact (ite_eq_right (mt (mem_retained _ _).mp hm)).trans (ih (by simpa [firstPaid,hm] using hn))

/-- The total mark bill is exactly the sum returned by the paid online service
in the actual funded run, including the zero contributions after a cap stop. -/
theorem followed_markBill_eq [NeZero H] (input : Input H V n d) (δ : ℚ) (k : ℕ)
    (bank : Installed (shape H V d k δ)) (hp : parameters bank = input.prepare δ)
    (order : List (Fin H)) (z : Seeds (input.prepare δ) n k) (R : ℕ)
    (vs : List (PacketVisit H V n d k))
    (history : Followed (onlineCachedPacket input bank order (seedLocalBits (input.prepare δ) k z) R)
      (cachedInitial input k) [] vs)
    (hn : VisitsNodup vs) (ht : paidMarkTrace vs = liveTrace input δ k z) :
    (markCharges vs : ℝ≥0∞) = liveMarkBill input δ k order z := by
  let bits := seedLocalBits (input.prepare δ) k z
  have hv : (cachedInitial input k).2.Valid input := boot_valid _
  have run (i : Fin n) (birth : Fin (k+1))
      (ha : ∀ b, firstPaid i.val (paidMarkTrace vs) = some b → birth = b) :
      ∃ xs after, rowVisitFees input (input.prepare δ) order i bits R (liveTrace input δ k z) (RowHandle.install birth)
        = some (xs,after,rowCharges i vs) := by
    have ready : ValidRow i (cachedInitial input k) [] (paidMarkTrace vs) (RowHandle.install birth) :=
      .inr ⟨rfl,fun b hb => congrArg RowHandle.install (ha b hb)⟩
    simpa only [hp,ht] using followed_rowCharges input bank order bits R i history hv hn (RowHandle.install birth) ready
  unfold liveMarkBill
  rw [← sum_rowCharges, Nat.cast_sum, Finset.sum_comm]
  refine Finset.sum_congr rfl fun i _ => ?_
  cases hb : firstPaid i.val (liveTrace input δ k z) with
  | none =>
    obtain ⟨xs,after,hx⟩ := run i 0 (by simp [ht,hb])
    rw [rowVisitFees_never input _ order i bits R _ _ hb] at hx
    have he : 0 = rowCharges i vs := congrArg (fun r : List Bool × RowHandle k × ℕ => r.2.2) (Option.some.inj hx)
    simp [← he]
  | some birth =>
    obtain ⟨xs,after,hx⟩ := run i birth (fun b he => Option.some.inj (by simpa only [ht,hb] using he))
    have he := liveMarkRowBill_eq_visit input δ k order z birth i R hx
    simp [he]

end KVReads.SharedMarks.ChargedPacketReader

