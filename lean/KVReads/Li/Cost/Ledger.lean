module

public import KVReads.Li.Cost.Limit
public import KVReads.Li.Cost.Oracle.Tariff

/-! # A bill on the returned receipts

The block searches and the finite-bit sampler have their own charges.
Outside them, allow a fixed packet for each administrative step and a
larger tariff for a row evaluation, including its directed exponential.
Charge both uses of the coefficient in each of the 128 integer sums.
Even reading the coefficient afresh every time fits this bill. -/

@[expose] public section

namespace KVReads.Li.Cost

open Halfspace (lookup)
open Halfspace.Wire (fixedCost fixedBits margin)

variable {b B m H : ℕ}

/-- The per-block term includes the block pointer, inspecting and recording
each peak, computing the global maximum, summing the upper numerators, grid
encoding and cap rounding, and keeping or concatenating each reply.
Window membership in a local list takes at most m inspections per proposal. -/
def administration (R : Window B m) (r : Reports B m H) : ℕ :=
  64 * (H+1) * (B + (addresses R).card + 1 + m * proposed r)

/-- Number of weight evaluations charged after sampling. -/
def outputVisits (R : Window B m) (a : Answers B m H) : ℕ :=
  256 * ∑ h, ((addresses R).card + (reported a h).card)

def evaluationCount (R : Window B m) (a : Answers B m H) : ℕ :=
  B * H + outputVisits R a

def reductions (a : Answers B m H) := ∑ h, (lookup a h).work

/-- The width argument bounds all of the fixed-precision extra work.
The sampler handles its unbounded retry precisions internally. -/
def outsideWork (w : ℕ) (R : Window B m) (r : Receipt B m H) :=
  administration R r.samples * fixedCost w +
    evaluationCount R r.answers * w^degree +
    reductions r.answers + samplingFee r.samples

/-- A fixed packet uses w + margin lines. Each row evaluation reserves
eight packets. Count each remaining sampling and reduction bit step as
if it required a fresh aligned transfer. -/
def outsideLines (w : ℕ) (R : Window B m) (r : Receipt B m H) :=
  administration R r.samples * (w+margin) +
    evaluationCount R r.answers * (8*(w+margin)) +
    reductions r.answers + samplingFee r.samples

noncomputable def work (db : Cache b B m) (Q : Queries H) (R : Window B m)
    (f : Policy H) (r : Receipt B m H) : ℕ :=
  indexWork db Q r.plan.searches + outsideWork (tariffBits B m H b f.bits) R r

noncomputable def lines (db : Cache b B m) (Q : Queries H) (R : Window B m)
    (f : Policy H) (r : Receipt B m H) : ℕ :=
  indexLines db Q r.plan.searches + outsideLines (tariffBits B m H b f.bits) R r

theorem outside_transfer {w : ℕ} (hw : 4096*1024 ≤ w) (R : Window B m)
    (r : Receipt B m H) : outsideLines w R r ≤ outsideWork w R r := by
  have ha : w + margin ≤ fixedCost w :=
    (Nat.le_mul_of_pos_left _ (by decide : 0 < 1024)).trans (Nat.le_add_right ..)
  have he : 8*(w+margin) ≤ w^degree :=
    (Nat.le_mul_of_pos_left _ (by decide : 0 < 1024)).trans
      ((packet_transfers w).trans (packets_le hw))
  unfold outsideLines outsideWork
  gcongr

theorem transfer {db : Cache b B m} {Q : Queries H} {r : Receipt B m H}
    (hb : Purchased db Q r.plan.searches) (R : Window B m) (f : Policy H) :
    lines db Q R f r ≤ work db Q R f r := by
  exact Nat.add_le_add ((Nat.le_mul_of_pos_left _ (by decide : 0 < 1024)).trans hb.transfers)
    (outside_transfer (minimum_tariff ..) R r)

end KVReads.Li.Cost
