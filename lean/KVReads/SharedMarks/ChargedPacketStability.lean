module

public import KVReads.SharedMarks.ChargedPacketReader
public import KVReads.SharedMarks.ChargedPacketLocalFuel

/-! Successful funded runs retain the same visits and integer receipts when
their gap and local mark services receive more bits. -/

@[expose] public section

namespace KVReads.SharedMarks.ChargedPacketReader

open ChargedBits ChargedSeedCall ChargedDiscovery ChargedReader ChargedPayloadCache ChargedFixedTariffs

variable {L S R : Type}

theorem tryMeteredBand_more (l : L) (old : List ℕ)
    (d e : ℕ → ℕ → Option (ℕ × ℕ)) (hd : ∀ j m x, d j m=some x → e j m=some x)
    (b pos m j : ℕ) (v : MeteredBand L) (hv : tryMeteredBand l old d b pos m j=some v) :
    tryMeteredBand l old e b pos m j=some v := by
  induction b generalizing pos m j v with
  | zero =>
    rw [tryMeteredBand] at hv ⊢
    by_cases hm : m=0
    · simpa only [hm,ite_true] using hv
    cases hx : d j m with
    | none => simp [hm,hx] at hv
    | some x =>
      rw [(hd j m x hx).trans hx.symm]
      simpa only [hm,ite_false] using hv
  | succ b ih =>
    rw [tryMeteredBand] at hv ⊢
    by_cases hm : m=0
    · simpa only [hm,ite_true] using hv
    cases hx : d j m with
    | none => simp [hm,hx] at hv
    | some x =>
      rcases x with ⟨gap,fee⟩
      have he := hd j m _ hx
      by_cases hg : gap<m
      · simp only [hm,ite_false,hx,bind,Option.bind,hg,ite_true] at hv
        simp only [hm,ite_false,he,bind,Option.bind,hg,ite_true]
        cases ht : tryMeteredBand l old d b (pos+gap+1) (m-(gap+1)) (j+1) with
        | none => simp [ht] at hv
        | some t =>
          rw [ih _ _ _ _ ht]
          simpa only [ht] using hv
      · simp only [hm,ite_false,hx,bind,Option.bind,hg] at hv
        simpa only [hm,ite_false,he,bind,Option.bind,hg] using hv

theorem tryMeteredRun_more (n cap : ℕ) (draw draw' : L → List ℕ → ℕ → ℕ → Option (ℕ × ℕ))
    (ctl ctl' : S → L → List ℕ → Option (R × Option S))
    (dg : ∀ l old j m x, draw l old j m=some x → draw' l old j m=some x)
    (dc : ∀ st l paid x, ctl st l paid=some x → ctl' st l paid=some x)
    (ls : List L) (st : S) (old : List ℕ) (r : List (Visit L S R) × List (GapAttempt L))
    (hr : tryMeteredRun n cap draw ctl ls st old=some r) :
    tryMeteredRun n cap draw' ctl' ls st old=some r := by
  induction ls generalizing st old r with
  | nil => exact hr
  | cons l ls ih =>
    rw [tryMeteredRun] at hr ⊢
    cases hb : tryMeteredBand l old (draw l old) (cap-old.length) 0 (n-old.length) 0 with
    | none => simp [hb] at hr
    | some band =>
      have hh := tryMeteredBand_more l old (draw l old) (draw' l old) (dg l old)
        (cap-old.length) 0 (n-old.length) 0 band hb
      simp only [hb,bind,Option.bind] at hr
      simp only [hh,bind,Option.bind]
      cases hf : band.funded with
      | dense bought trigger => simpa only [hf] using hr
      | complete bought =>
        simp only [hf] at hr
        let paid := old.merge bought (· ≤ ·)
        cases hc : ctl st l paid with
        | none => dsimp only [paid] at hc; simp [hc] at hr
        | some step =>
          obtain ⟨reply,next⟩ := step
          have hc' := dc st l paid _ hc
          dsimp only [paid] at hc hc'
          simp only [hc] at hr
          simp only [hc']
          cases next with
          | none => exact hr
          | some t =>
            dsimp only at hr ⊢
            cases ht : tryMeteredRun n cap draw ctl ls t paid with
            | none => dsimp only [paid] at ht; simp [ht] at hr
            | some tail =>
              have ht' := ih t paid tail ht
              dsimp only [paid] at ht ht'
              rw [ht']
              simpa only [ht] using hr

variable {H V n d k : ℕ} {δ : ℚ}

/-- Once a call returns, enlarging either observation bound leaves every
packed word, purchased vector, comparison fee and exact rank trace intact. -/
theorem readPrepared_more (input : Input H V n d) (bank : Installed (shape H V d k δ)) (store : Store n d V)
    {gf mf gf' mf' : ℕ} (hg : gf≤gf') (hm : mf≤mf')
    (gb : Fin (k+1) → Fin (n+1) → ℕ → Bool) (mb : Fin (k+1) → Fin n → ℕ → Bool)
    {r} (hr : readPrepared input bank store gf mf gb mb=some r) :
    readPrepared input bank store gf' mf' gb mb=some r := by
  dsimp only [readPrepared] at hr ⊢
  by_cases short : n+1<bank.result.1.2.1
  · simpa only [short,ite_true] using hr
  · rw [ite_eq_right short] at hr ⊢
    obtain ⟨logs,hlogs,rfl⟩ := Option.map_eq_some_iff.mp hr
    exact Option.map_eq_some_iff.mpr ⟨logs,tryMeteredRun_more _ _ _ _ _ _
      (fun l old i m _ hi => meteredDraw_more _ _ _ hg gb l old i m hi)
      (fun st l paid _ hc => onlineCachedPacket_more input bank _ mb hm st l paid hc)
      _ _ _ _ hlogs,rfl⟩

theorem readCall_more (input : Input H V n d) (δ : ℚ) (k : ℕ) {gf mf gf' mf' : ℕ}
    (hg : gf≤gf') (hm : mf≤mf') (gb : Fin (k+1) → Fin (n+1) → ℕ → Bool)
    (mb : Fin (k+1) → Fin n → ℕ → Bool) {r} (hr : readCall input δ k gf mf gb mb=some r) :
    readCall input δ k gf' mf' gb mb=some r := readPrepared_more input _ _ hg hm gb mb hr

/-- Any two successful finite observations of the same infinite tapes have
the identical receipt, even when their two fuel pairs are incomparable. -/
theorem readCall_unique (input : Input H V n d) (δ : ℚ) (k : ℕ) {gf mf gf' mf' : ℕ}
    (gb : Fin (k+1) → Fin (n+1) → ℕ → Bool) (mb : Fin (k+1) → Fin n → ℕ → Bool)
    {r s} (hr : readCall input δ k gf mf gb mb=some r) (hs : readCall input δ k gf' mf' gb mb=some s) : r=s :=
  Option.some.inj <| (readCall_more input δ k (Nat.le_max_left gf gf') (Nat.le_max_left mf mf') gb mb hr).symm.trans
    (readCall_more input δ k (Nat.le_max_right gf gf') (Nat.le_max_right mf mf') gb mb hs)

end KVReads.SharedMarks.ChargedPacketReader
