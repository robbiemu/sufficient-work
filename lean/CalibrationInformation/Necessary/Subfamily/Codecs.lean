module

public import CalibrationInformation.Necessary.Subfamily.Prefixes
public import CalibrationInformation.Necessary.Subfamily.Packets

/-! The mask setup retains the second book. The priced setup additionally
retains the first offset exactly when the family releases it. -/

@[expose] public section

namespace CalibrationInformation.Necessary.Subfamily

set_option exponentiation.threshold 1200

variable {g k : ℕ}

def firstOffset (released : Bool) (v : Offset) : Offset := if released then v else 0

noncomputable def onBank {Answer : Type} (hk : 6*g+88 ≤ k) (released : Bool)
    (allows : Table (Fin g) → ℚ → Answer → Prop) : Problem g k Answer where
  input p := raw hk p.1 (firstOffset released p.2)
  allows p := allows (table hk p.1 (firstOffset released p.2))

noncomputable abbrev masks (hk : 6*g+88 ≤ k) (released : Bool) := onBank hk released MaskAdmissible
noncomputable abbrev priced (hk : 6*g+88 ≤ k) (released : Bool) := onBank hk released Admissible

noncomputable def maskCode (hg₀ : 0 < g) (hg : g ≤ 128) (hk : 6*g+88 ≤ k) (released : Bool) :
    (masks hk released).Code (Book g) where
  put a := (recover hk a).1
  read x := longest (thresholds hk x)
  correct p B := by
    change MaskAdmissible _ B (longest (thresholds hk (recover hk (raw hk p.1 (firstOffset released p.2))).1) B)
    rw [recover_raw hg₀ hg]
    exact longest_admissible hg₀ hk _ _ _
  sample x := (x,0)
  separating := by
    obtain ⟨q,separate⟩ := mask_finite_queries hg₀ hg hk
    refine ⟨q,fun x y hxy ↦ ?_⟩
    obtain ⟨B,hB,h⟩ := separate x y hxy
    exact ⟨B,hB,h _ _⟩

def firstBits (released : Bool) : ℕ := if released then 1038 else 0
abbrev FirstField (released : Bool) := Fin (2 ^ firstBits released)

def storeFirst : (released : Bool) → Offset → FirstField released
  | true, v => v
  | false, _ => 0

def loadFirst : (released : Bool) → FirstField released → Offset
  | true, v => v
  | false, _ => 0

theorem load_store (r : Bool) (v : Offset) : loadFirst r (storeFirst r v) = firstOffset r v := by
  cases r <;> rfl

theorem store_load (r : Bool) (v : FirstField r) : storeFirst r (loadFirst r v) = v := by
  cases r
  · change (0 : Fin 1) = v
    exact Subsingleton.elim _ _
  · rfl

theorem store_firstOffset (r : Bool) (v : Offset) : storeFirst r (firstOffset r v) = storeFirst r v := by
  cases r <;> rfl

theorem firstOffset_load (r : Bool) (v : FirstField r) : firstOffset r (loadFirst r v) = loadFirst r v := by
  cases r <;> rfl

noncomputable def pricedCode (hg₀ : 0 < g) (hg : g ≤ 128) (hk : 6*g+88 ≤ k) (released : Bool) :
    (priced hk released).Code (Book g × FirstField released) := by
  let sample (p : Book g × FirstField released) := (p.1, loadFirst released p.2)
  let put (a : Batches k) := ((recover hk a).1, storeFirst released (recover hk a).2)
  choose read ok using fun p : Book g × FirstField released ↦
    exists_priced_reader (table hk p.1 (loadFirst released p.2))
  refine ⟨put,read,?_,sample,?_⟩
  · intro p B
    change Admissible (table hk p.1 (firstOffset released p.2)) B (read (put (raw hk p.1 (firstOffset released p.2))) B)
    simp only [put, recover_raw hg₀ hg, store_firstOffset]
    simpa only [load_store] using ok (p.1, storeFirst released p.2) B
  · obtain ⟨q,separate⟩ := (necessary_information hg₀ hg hk).separating
    refine ⟨q,fun a b hab ↦ ?_⟩
    have ne : member a.1 (loadFirst released a.2) ≠ member b.1 (loadFirst released b.2) := by
      intro eq
      apply hab
      simpa only [unpack_member,store_load] using congrArg (fun s ↦ ((unpack s).1, storeFirst released (unpack s).2)) eq
    obtain ⟨B,hB,h⟩ := separate _ _ ne
    refine ⟨B,hB,?_⟩
    change ∀ z, ¬(Admissible (table hk a.1 (firstOffset released (loadFirst released a.2))) B z ∧
      Admissible (table hk b.1 (firstOffset released (loadFirst released b.2))) B z)
    simpa only [firstOffset_load, table] using h

end CalibrationInformation.Necessary.Subfamily
