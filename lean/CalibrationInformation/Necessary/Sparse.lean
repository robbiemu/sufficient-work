module

public import CalibrationInformation.Necessary.Bank
public import CalibrationInformation.Necessary.OffsetSpec
public import CalibrationInformation.Necessary.Tile
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum

/-! Construct all the rows and columns of the sparse family. The A8 scale of
the high columns is proved by their common cap coordinate, even when another
coordinate has an input-dependent, larger raw maximum. -/

@[expose] public section

namespace CalibrationInformation.Necessary.Sparse

variable {g n : ℕ}

def chooseWord (c : Core g) (t : Bool) (i : Fin g) := if t then c.2.2 i else c.2.1 i
def chooseOffset (x : Source g) (t : Bool) := if t then x.2.2 else x.2.1

def activeWeight (i : Fin g) (a : Local) : Site g n → ℚ
  | .inl z => commonWeight a z
  | .inr (.inl q) => if q = (i,a) then localWeight a else 0
  | .inr (.inr _) => 0

def spareWeight (o : OffsetRow) : Site g n → ℚ
  | .inl .anchor => 2 ^ 127
  | .inr (.inr (.inl p)) => o.weight p
  | _ => 0

def rawInput (o : OffsetRow) (x : Source g) (t : Bool) (j : Column) : Site g n → ℚ
  | .inl z => commonInput j z
  | .inr (.inl (i,a)) => localInput t (x.1.1 i).val (chooseWord x.1 t i) a j
  | .inr (.inr (.inl p)) => o.input (chooseOffset x t) j p
  | .inr (.inr (.inr _)) => 0

def publicFields (o : OffsetRow) (t : Bool) (j : Column) : Encoded (Site g n) where
  scale := inputWord j
  letters
    | .inl z => code 127 (halfValue (inputWord j)) (commonInput j z)
    | .inr (.inl (_,a)) => localCode t a j
    | .inr (.inr (.inl p)) => o.publicCode j p
    | .inr (.inr (.inr _)) => 0

def special (i : Fin g) (r : Fin 11) := i.val = 0 ∧ r = 0
instance (i : Fin g) (r : Fin 11) : Decidable (special i r) := inferInstanceAs (Decidable (_ ∧ _))

def bank (o : OffsetRow) (g n : ℕ) : Bank g Row Column (Site g n) where
  weight i
    | .inl r => activeWeight i (activeKind r)
    | .inr r => if special i r then spareWeight o else fun _ ↦ 0
  input := rawInput o

theorem activePeak (i : Fin g) (a : Local) :
    peak (activeWeight (n := n) i a) = rowPeak a := by
  apply peak_eq (activeWeight (n := n) i a) (rowPeak a) _
    (.inl (if a = .T then .high else .anchor)) (peak_attained a)
  intro p
  rcases p with z | q | p
  · exact common_bounded a z
  · by_cases h : q = (i,a)
    · simpa [activeWeight, h] using local_bounded a
    · simpa [activeWeight, h] using (rowPeak_pos a).le
  · simpa [activeWeight] using (rowPeak_pos a).le

theorem sparePeak (o : OffsetRow) : peak (spareWeight (g := g) (n := n) o) = 2 ^ 127 := by
  apply peak_eq _ _ _ (.inl .anchor) (by norm_num [spareWeight])
  intro p
  rcases p with z | q | p | p
  · cases z <;> norm_num [spareWeight]
  · norm_num [spareWeight]
  · exact o.weight_bound p
  · norm_num [spareWeight]

private theorem lowPeak (o : OffsetRow) (x : Source g) (t : Bool) (j : Fin 14) :
    peak (rawInput (n := n) o x t (.inl j)) = u := by
  apply peak_eq _ _ _ (.inl .low) (by norm_num [rawInput, commonInput, u])
  intro p
  rcases p with z | ⟨i,a⟩ | p | p
  · cases z <;> norm_num [rawInput, commonInput, u]
  · exact le_trans (by linarith only [abs_nonneg (localInput t (x.1.1 i).val
      (chooseWord x.1 t i) a (.inl j))] : |localInput t (x.1.1 i).val (chooseWord x.1 t i) a (.inl j)| ≤
      2 * |localInput t (x.1.1 i).val (chooseWord x.1 t i) a (.inl j)|) (low_input_bound ..)
  · exact o.low_bound ..
  · norm_num [rawInput, u]

theorem inputScale (o : OffsetRow) (x : Source g) (t : Bool) (j : Column) :
    scaleWord 127 (peak (rawInput (n := n) o x t j)) = inputWord j := by
  cases j with
  | inl j => rw [lowPeak, low_peak]; rfl
  | inr j =>
    apply high_peak
    have h := abs_le_peak (rawInput (n := n) o x t (.inr j)) (.inl .cap)
    simpa only [rawInput, commonInput, abs_of_nonneg (by norm_num : 0 ≤ (2 : ℚ)^24)] using h

theorem inputFields (o : OffsetRow) (x : Source g) (t : Bool) (j : Column) :
    encode 127 127 (rawInput (n := n) o x t j) = publicFields o t j := by
  apply Encoded.ext
  · simp only [encode, vectorPeak_nonempty, inputScale, publicFields]
  · funext p
    simp only [encode, vectorPeak_nonempty, inputScale]
    rcases p with z | ⟨i,a⟩ | p | p
    · rfl
    · exact localInput_code ..
    · exact o.encoded ..
    · exact code_zero ..

theorem fixed_inputs (o : OffsetRow) : (bank o g n).fixedActivations :=
  fun x y t j ↦ (inputFields o x t j).trans (inputFields o y t j).symm

theorem finite_inputs (o : OffsetRow) (hg : g ≤ 128) : (bank o g n).finiteOperands := by
  constructor
  · intro i r p
    rcases r with r | r
    · rcases p with z | q | p
      · exact weight_common_bf16 _ _
      · change BF16 (if q = _ then _ else _)
        split <;> first | exact weight_local_bf16 _ | exact bf16_zero
      · exact bf16_zero
    · by_cases h : special i r
      · simp only [bank, h, ↓reduceIte]
        rcases p with z | q | p | p
        · cases z <;> first | exact bf16_pow 127 (by decide) (by decide) | exact bf16_zero
        · exact bf16_zero
        · exact o.weight_bf p
        · exact bf16_zero
      · simpa only [bank, h, ↓reduceIte] using bf16_zero
  · intro x t j p
    rcases p with z | ⟨i,a⟩ | p | p
    · exact input_common_bf16 _ _
    · exact localInput_bf16 _ (lt_of_lt_of_le (x.1.1 i).isLt hg) _ _ _
    · exact o.input_bf ..
    · exact bf16_zero

end CalibrationInformation.Necessary.Sparse
