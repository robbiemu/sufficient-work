module

public import DecisionCertificates.Prefix.Challenge

/-! Strict clearance fixes one decision. Induction then identifies the first
failure on the exact path and justifies restarting from any earlier cut. -/

@[expose] public section

namespace DecisionCertificates.Prefix

/-- Split on the center's cell. Its finite boundaries and the enclosure
place x strictly in that same cell, including either saturated tail. -/
theorem code_eq_of_strictMargin {b : Band} {x : Rat}
    (hx : b.Contains x) (hm : b.StrictMargin) : code x = code b.center := by
  unfold Band.Contains at hx
  unfold Band.StrictMargin at hm
  unfold code at hm ⊢
  repeat' split at hm
  all_goals grind

theorem dense_length (full : Next) (n : Nat) : (dense full n).length = n := by
  induction n <;> simp [dense, *]

theorem take_dense (full : Next) {k n : Nat} (hk : k ≤ n) :
    (dense full n).take k = dense full k := by
  induction n with
  | zero =>
    have : k = 0 := by omega
    subst k
    rfl
  | succ n ih =>
    rcases Nat.lt_or_eq_of_le hk with h | rfl
    · rw [dense, List.take_append_of_le_length (by rw [dense_length]; omega), ih (by omega)]
    · exact List.take_of_length_le (Nat.le_of_eq (dense_length full _))

theorem resume_dense (full : Next) (k n : Nat) :
    resume full (dense full k) n = dense full (k + n) := by
  induction n generalizing k with
  | zero => rfl
  | succ n ih =>
    rw [Nat.add_succ k n, ← Nat.succ_add]
    exact ih (k + 1)

variable {full : Next} {estimate : Sketch} {d k : Nat} {p : Codes}

private theorem certified_dense (hk : k ≤ d) (hp : PassedBefore full estimate k)
    (hf : k < d → 0 < k ∧ ¬ (estimate (dense full k)).StrictMargin) :
    Certified full estimate d (dense full k) := by
  constructor <;> rw [dense_length]
  · exact hk
  · exact hp
  · exact hf

/-- The induction invariant identifies the actual argument to the next
sketch query. Successful tests freeze the same code as the dense step. -/
private theorem screenFrom_certified (hencl : EnclosesFullGram full estimate d)
    (fuel : Nat) (hk : 0 < k) (hd : k + fuel = d) (hp : PassedBefore full estimate k) :
    Certified full estimate d (screenFrom estimate (dense full k) fuel) := by
  induction fuel generalizing k with
  | zero =>
    rw [screenFrom]
    exact certified_dense (by omega) hp (by omega)
  | succ fuel ih =>
    rw [screenFrom]
    by_cases h : (estimate (dense full k)).StrictMargin
    · have heq := code_eq_of_strictMargin (hencl k hk (by omega) hp h) h
      simp only [ite_eq_left h, ← heq]
      refine ih (k := k + 1) (by omega) (by omega) ?_
      intro j hj hjk
      rcases Nat.lt_or_eq_of_le (Nat.le_of_lt_succ hjk) with hlt | rfl
      · exact hp j hj hlt
      · exact h
    · simp only [ite_eq_right h]
      exact certified_dense (by omega) hp (fun _ => ⟨hk, h⟩)

theorem screen_certified {first : Rat} (hfirst : full [] = first)
    (hencl : EnclosesFullGram full estimate d) :
    Certified full estimate d (screen first estimate d) := by
  cases d with
  | zero =>
    exact certified_dense (k := 0) (by omega) (by intro j hj hjk; omega) (by omega)
  | succ n =>
    subst first
    exact screenFrom_certified (k := 1) hencl n (by omega) (by omega)
      (by intro j hj hjk; omega)

/-- Any shorter certified cut also reproduces all the dense codes. -/
theorem Certified.resume_eq_dense (hp : Certified full estimate d p) (hk : k ≤ p.length) :
    resume full (p.take k) (d - k) = dense full d := by
  have htake : p.take k = dense full k :=
    (congrArg (List.take k) hp.agrees).trans (take_dense full hk)
  rw [htake, resume_dense, Nat.add_sub_of_le (Nat.le_trans hk hp.bound)]

theorem Certified.fallback_eq_dense (hp : Certified full estimate d p) (hk : k ≤ p.length) :
    fallback full d k p = dense full d := by
  unfold fallback
  split
  · rename_i h
    exact hp.agrees.trans (congrArg (dense full) h)
  · exact hp.resume_eq_dense hk

theorem solve : Challenge := by
  refine ⟨fun _ _ hx hm => code_eq_of_strictMargin hx hm, ?_⟩
  intro full estimate d first hfirst hencl
  have hp := screen_certified hfirst hencl
  exact ⟨hp, fun _ hk => hp.fallback_eq_dense hk⟩

end DecisionCertificates.Prefix
