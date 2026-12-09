module

public import KVReads.SharedMarks.ChargedCachedPacket
public import KVReads.SharedMarks.ChargedMeteredGap

/-! Increasing an external precision bound preserves every completed local
machine return, including its charged operations, arrays and retained cache. -/

@[expose] public section

namespace KVReads.SharedMarks.ChargedMarkWork

open ChargedRefinement ChargedSeedCall

theorem meteredRefine_more {X : Type*} (stage : ℕ → ℤ → Option X × ℕ) (bits : ℕ → Bool)
    {f g : ℕ} (hg : f≤g) (c : PrefixCache) {r} (h : meteredRefine stage bits f c = some r) :
    meteredRefine stage bits g c = some r := by
  induction f generalizing c g r with
  | zero => simp [meteredRefine] at h
  | succ f ih =>
    cases g with
    | zero => omega
    | succ g =>
      rcases hs : stage c.width c.code with ⟨decision,fee⟩
      cases decision with
      | some x => simpa only [meteredRefine,hs] using h
      | none =>
        simp only [meteredRefine,hs,Option.map_eq_some_iff] at h ⊢
        obtain ⟨v,hv,he⟩ := h
        exact ⟨v,ih (by omega) _ hv,he⟩

theorem meteredChecks_more {Q X : Type*} (stage : Q → ℕ → ℤ → Option X × ℕ) (bits : ℕ → Bool)
    {f g : ℕ} (hg : f≤g) (qs : List Q) (c : PrefixCache) {r} (h : meteredChecks stage bits f qs c = some r) :
    meteredChecks stage bits g qs c = some r := by
  induction qs generalizing c r with
  | nil => exact h
  | cons q qs ih =>
    cases hs : meteredRefine (stage q) bits (f+1-c.width) c with
    | none => simp [meteredChecks,hs] at h
    | some first =>
      have hs' := meteredRefine_more _ _ (show f+1-c.width ≤ g+1-c.width by omega) _ hs
      cases ht : meteredChecks stage bits f qs first.2.1 with
      | none => simp [meteredChecks,hs,ht] at h
      | some tail =>
        have ht' := ih first.2.1 ht
        simpa [meteredChecks,hs',ht'] using (by simpa [meteredChecks,hs,ht] using h :
          (first.1::tail.1,tail.2.1,first.2.2+tail.2.2)=r)

end KVReads.SharedMarks.ChargedMarkWork

namespace KVReads.SharedMarks.ChargedBits

open ChargedMarkWork

theorem readMeteredGap_more (q : ℚ) (n m : ℕ) (bits : ℕ → Bool) {f g : ℕ} (hfg : f≤g)
    {r} (h : readMeteredGap q n m bits f = some r) : readMeteredGap q n m bits g = some r := by
  by_cases h0 : m=0 ∨ q=0
  · simpa only [readMeteredGap,ite_eq_left h0] using h
  · by_cases h1 : q=1
    · simpa only [readMeteredGap,ite_eq_right h0,ite_eq_left h1] using h
    · simp only [readMeteredGap,ite_eq_right h0,ite_eq_right h1,Option.map_eq_some_iff] at h ⊢
      obtain ⟨v,hv,he⟩ := h
      exact ⟨v,meteredRefine_more _ _ hfg _ hv,he⟩

theorem meteredDraw_more (n K k : ℕ) {f g : ℕ} (hfg : f≤g)
    (bits : Fin (k+1) → Fin (n+1) → ℕ → Bool) (j : Fin (k+1)) (old : List ℕ) (serial m : ℕ)
    {r} (h : meteredDraw n K k f bits j old serial m = some r) :
    meteredDraw n K k g bits j old serial m = some r := by
  by_cases hs : serial < n+1
  · simp only [meteredDraw,dite_eq_left hs] at h ⊢
    exact readMeteredGap_more _ _ _ _ hfg h
  · simp [meteredDraw,hs] at h

end KVReads.SharedMarks.ChargedBits

namespace KVReads.SharedMarks.ChargedPayloadCache

open ChargedBF16Call ChargedSeedCall ChargedReader ChargedMarkWork

variable {H : Type} [Fintype H] [DecidableEq H] {n d V k : ℕ}

omit [Fintype H] [DecidableEq H] in
theorem scoreVisit_more (input : Data H (Fin V) n d) (p : Parameters H)
    (bits : Fin (k+1) → Fin n → ℕ → Bool) {f g : ℕ} (hfg : f≤g) (state : OnlineState H n k)
    (j : Fin (k+1)) (heads : List H) (i : Fin n) {r} (h : (scoreVisit input p bits f state j heads i).1 = some r) :
    (scoreVisit input p bits g state j heads i).1 = some r := by
  dsimp only [scoreVisit] at h ⊢
  obtain ⟨v,hv,he⟩ := Option.map_eq_some_iff.mp h
  exact Option.map_eq_some_iff.mpr ⟨v,meteredChecks_more _ _ hfg _ _ hv,he⟩

theorem collectPaid_more {α β : Type} (f g : α → Option β × ℕ)
    (hf : ∀ x r, (f x).1 = some r → (g x).1 = some r) (hg : ∀ x, (f x).2 = (g x).2)
    (qs : List α) {r} (h : collectPaid f qs = some r) : collectPaid g qs = some r := by
  induction qs generalizing r with
  | nil => exact h
  | cons x xs ih =>
    cases hs : (f x).1 with
    | none => simp [collectPaid,hs] at h
    | some first =>
      cases ht : collectPaid f xs with
      | none => simp [collectPaid,hs,ht] at h
      | some tail =>
        simp only [collectPaid] at h ⊢
        rw [hf x first hs,ih ht,← hg]
        rwa [hs,ht] at h

omit [Fintype H] in
theorem fundedBand_more (input : Data H (Fin V) n d) (p : Parameters H) (order : List H)
    (bits : Fin (k+1) → Fin n → ℕ → Bool) {f g : ℕ} (hfg : f≤g) (st : OnlineState H n k)
    (old : Store n d V) (j : Fin (k+1)) (paid : List ℕ) {r}
    (h : fundedBand input p order bits f st old j paid = some r) :
    fundedBand input p order bits g st old j paid = some r := by
  dsimp only [fundedBand] at h ⊢
  let heads := order.filter (· ∈ st.core.active)
  let rows := paidFinRows n paid
  let data := inputView input (buyKeys input rows old).1
  cases hs : collectPaid (scoreVisit data p bits f st j heads) rows with
  | none => rw [hs] at h; contradiction
  | some first =>
    have ht := collectPaid_more _ (scoreVisit data p bits g st j heads)
      (fun i _ hi => scoreVisit_more data p bits hfg st j heads i hi) (fun _ => rfl) _ hs
    rw [ht]
    rwa [hs] at h

end KVReads.SharedMarks.ChargedPayloadCache

namespace KVReads.SharedMarks.ChargedPacketReader

open ChargedFixedTariffs ChargedPayloadCache

theorem onlineCachedPacket_more {H V n d k : ℕ} {δ : ℚ} (input : Input H V n d)
    (bank : Installed (shape H V d k δ)) (order : List (Fin H)) (bits : Fin (k+1) → Fin n → ℕ → Bool)
    {f g : ℕ} (hfg : f≤g) (st : CachedState H n d V k) (j : Fin (k+1)) (paid : List ℕ) {r}
    (h : onlineCachedPacket input bank order bits f st j paid = some r) :
    onlineCachedPacket input bank order bits g st j paid = some r := by
  dsimp only [onlineCachedPacket] at h ⊢
  cases hb : fundedBand input (parameters bank) order bits f st.1 st.2 j paid with
  | none => rw [hb] at h; contradiction
  | some pair =>
    rw [fundedBand_more _ _ _ _ hfg _ _ _ _ hb]
    rwa [hb] at h

end KVReads.SharedMarks.ChargedPacketReader

