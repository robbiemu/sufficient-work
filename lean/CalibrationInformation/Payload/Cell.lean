module

public import CalibrationInformation.Payload.Magnitude
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum

/-! A product cell, with field magnitudes stated on the integer lattices of the manuscript.
One raw BF16 word has unit 2⁻¹³³. Each decoded word has unit 2⁻²⁴.
The caller supplies the format bounds and the implication of scale saturation. -/

@[expose] public section

namespace CalibrationInformation.Payload

open Finset

/-- One original and two decoded dot products. For large rows the two decoded
weight choices agree at all addresses. The threshold in raw units is 2^(19+133). -/
structure Cell (k : ℕ) where
  weight : Fin k → ℤ
  input : Fin k → ℤ
  w7 : Fin k → ℤ
  w8 : Fin k → ℤ
  x8 : Fin k → ℤ
  rawWeight : ∀ i, Fits 261 (weight i)
  rawInput : ∀ i, Fits 261 (input i)
  decoded7 : ∀ i, Fits 43 (w7 i)
  decoded8 : ∀ i, Fits 43 (w8 i)
  decodedInput : ∀ i, Fits 47 (x8 i)
  saturated : (∃ i, 2 ^ 152 ≤ |weight i|) → w7 = w8

namespace Cell

variable {k L : ℕ} (d : Cell k)

def target : ℤ := ∑ i, d.weight i * d.input i
def q7 : ℤ := ∑ i, d.w7 i * d.x8 i
def q8 : ℤ := ∑ i, d.w8 i * d.x8 i

/-- The divisor-eight baseline is measured in units 2⁻⁵³². -/
def base : ℤ := (d.target - 2 ^ 218 * d.q8) ^ 2

/-- Signed change to /7 in units 2⁻³¹³. Factoring before bounding saves 219 bits. -/
def change : ℤ := (d.q7 - d.q8) * (2 ^ 217 * (d.q7 + d.q8) - d.target)

theorem change_eq : (d.target - 2 ^ 218 * d.q7) ^ 2 =
    d.base + 2 ^ 219 * d.change := by
  unfold base change
  ring

theorem target_fits (hk : k ≤ 2 ^ L) : Fits (L + 522) d.target :=
  Fits.total (w := 261 + 261) _ (by simpa using hk : (univ : Finset (Fin k)).card ≤ 2 ^ L)
    fun i _ ↦ (d.rawWeight i).prod (d.rawInput i)

theorem target_small (hk : k ≤ 2 ^ L) (hne : d.q7 ≠ d.q8) :
    Fits (L + 413) d.target := by
  have small (i : Fin k) : Fits 152 (d.weight i) := by
    apply lt_of_not_ge
    intro h
    apply hne
    rw [q7, q8, d.saturated ⟨i, h⟩]
  exact Fits.total (w := 152 + 261) _ (by simpa using hk : (univ : Finset (Fin k)).card ≤ 2 ^ L)
    fun i _ ↦ (small i).prod (d.rawInput i)

theorem q7_fits (hk : k ≤ 2 ^ L) : Fits (L + 90) d.q7 :=
  Fits.total _ (by simpa using hk : (univ : Finset (Fin k)).card ≤ 2 ^ L)
    fun i _ ↦ (d.decoded7 i).prod (d.decodedInput i)

theorem q8_fits (hk : k ≤ 2 ^ L) : Fits (L + 90) d.q8 :=
  Fits.total _ (by simpa using hk : (univ : Finset (Fin k)).card ≤ 2 ^ L)
    fun i _ ↦ (d.decoded8 i).prod (d.decodedInput i)

theorem base_fits (hk : k ≤ 2 ^ L) : Fits (1046 + 2 * L) d.base := by
  have h := (d.target_fits hk).sub (((d.q8_fits hk).shift 218).widen (by omega))
  rw [base, pow_two, show 1046 + 2 * L = L + 522 + 1 + (L + 522 + 1) by omega]
  exact h.prod h

theorem change_fits (hk : k ≤ 2 ^ L) : Fits (505 + 2 * L) d.change := by
  by_cases h : d.q7 = d.q8
  · rw [change, h, sub_self, zero_mul]
    exact Fits.zero _
  have h₁ := (d.q7_fits hk).sub (d.q8_fits hk)
  have h₂ := (((d.q7_fits hk).add (d.q8_fits hk)).shift 217).widen
    (show 217 + (L + 90 + 1) ≤ L + 413 by omega)
  rw [show 505 + 2 * L = L + 90 + 1 + (L + 413 + 1) by omega]
  exact h₁.prod (h₂.sub (d.target_small hk h))

end Cell

end CalibrationInformation.Payload
