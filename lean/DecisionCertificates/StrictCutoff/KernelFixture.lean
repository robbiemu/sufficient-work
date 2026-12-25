module

public import DecisionCertificates.StrictCutoff.Kernel

/-! A peak times a rounded sum fits the reduction hypothesis. A two-class
witness instantiates the whole challenge under exact arithmetic. -/

@[expose] public section

open Std Lean.Grind OrderedRing
open DecisionCertificates.StrictCutoff
open Guard Mass

namespace DecisionCertificates.StrictCutoff.Guard.Scaled

variable {α : Type} [Field α]

theorem scale (M : α) (t : Dot.Tree α) (f : Nat → α) :
    t.sum (fun j => M * f j) = M*t.sum f ∧
    t.rounded (fun j => M * f j) = M*t.rounded f := by
  induction t with
  | zero => simp [Dot.Tree.sum,Dot.Tree.rounded,Semiring.mul_zero]
  | prod => simp [Dot.Tree.sum,Dot.Tree.rounded,Semiring.mul_assoc]
  | add l r d ihl ihr =>
    rw [Dot.Tree.sum,Dot.Tree.sum,Dot.Tree.rounded,Dot.Tree.rounded,
      ihl.1,ihr.1,ihl.2,ihr.2,←Semiring.left_distrib,←Semiring.left_distrib,Semiring.mul_assoc]
    exact ⟨rfl,rfl⟩

variable [LE α] [LT α] [IsLinearOrder α] [LawfulOrderLT α] [OrderedRing α]
  [Max α] [LawfulOrderSup α]

theorem tail (M : α) (hM : 0 ≤ M) (t : Dot.Tree α) (f : Nat → α)
    (positive : ∀ j, 0 ≤ f j) (valid : t.Valid (u α)) (depth : t.depth ≤ 200003)
    (e : α) (ok : Dot.mag e ≤ u α) :
    Guard.Reduction ((M*t.rounded f)*(1+e)) (M*t.sum f) := by
  have h (j : Nat) : Dot.mag (M * f j) = M * f j := by
    have p := mul_nonneg hM (positive j)
    exact le_antisymm (max_le_iff.mpr ⟨le_refl _, by grind⟩) left_le_max
  refine ⟨.add t .zero e,fun j => M * f j,⟨valid,True.intro,ok⟩,?_,?_,?_,?_⟩
  · rw [Dot.Tree.depth,Dot.Tree.depth]
    omega
  · rw [Dot.Tree.sum,Dot.Tree.sum,Semiring.add_zero,(scale M t f).1]
  · have : Dot.mag ∘ (fun j => M * f j) = (fun j => M * f j) := funext h
    rw [this,Dot.Tree.sum,Dot.Tree.sum,Semiring.add_zero,(scale M t f).1]
  · rw [Dot.Tree.rounded,Dot.Tree.rounded,Semiring.add_zero,(scale M t f).2]

end DecisionCertificates.StrictCutoff.Guard.Scaled

open Std Lean.Grind OrderedRing Field.IsOrdered
open DecisionCertificates.StrictCutoff
open Mass Overlap Signs Inflation Guard

namespace DecisionCertificates.StrictCutoff.Guard.Witness
attribute [local instance] Semiring.natCast
variable {α : Type} [Field α] [LE α] [LT α] [IsLinearOrder α]
  [LawfulOrderLT α] [OrderedRing α] [Max α] [LawfulOrderSup α]

def tree (α : Type) [Field α] : Nat → Dot.Tree α
  | 0 => .zero
  | n+1 => .add (tree α n) (.prod n 0) 0

omit [LE α] [LT α] [IsLinearOrder α] [LawfulOrderLT α] [OrderedRing α] [Max α] [LawfulOrderSup α] in
theorem tree_sum (n : Nat) (f : Nat → α) :
    (tree α n).sum f = Dot.sumTo n f ∧
    (tree α n).rounded f = Dot.sumTo n f := by
  induction n with
  | zero => exact ⟨rfl,rfl⟩
  | succ n ih =>
    rw [tree, Dot.Tree.sum, Dot.Tree.rounded, Dot.Tree.sum, Dot.Tree.rounded, ih.1, ih.2]
    simp only [Semiring.add_zero, Semiring.mul_one]
    exact ⟨rfl, rfl⟩

theorem tree_ok : Dot.Reduction (tree α 16) 16 := by
  have valid (n : Nat) : (tree α n).Valid (1 / (2:α)^53) := by
    have tiny : Dot.mag (0:α) ≤ 1 / 2^53 := max_le_iff.mpr ⟨by grind,by grind⟩
    induction n with
    | zero => exact True.intro
    | succ n ih => exact ⟨ih,tiny,tiny⟩
  have depth (n : Nat) : (tree α n).depth ≤ n+1 := by
    induction n with
    | zero => exact Nat.zero_le _
    | succ n ih =>
      rw [tree, Dot.Tree.depth, Dot.Tree.depth]
      omega
  exact ⟨valid _,le_trans (depth _) (by decide),fun f => (tree_sum _ f).1⟩

omit [LE α] [LT α] [IsLinearOrder α] [LawfulOrderLT α] [OrderedRing α] [Max α] [LawfulOrderSup α] in
theorem sixteen (z : α) : Dot.sumTo 16 (fun _ => z) = 16*z := by
  suffices ∀ n : Nat, Dot.sumTo n (fun _ => z) = (n : α)*z by have := this 16; grind
  intro n
  induction n with
  | zero => change 0 = _; grind
  | succ n ih =>
    change Dot.sumTo n _ + z = _
    rw [ih]
    grind

omit [LE α] [LT α] [IsLinearOrder α] [LawfulOrderLT α] [OrderedRing α] [Max α] [LawfulOrderSup α] in
theorem zero_tile (t : Dot.Tree α) : t.rounded (fun _ => 0) = 0 := by
  induction t with
  | zero => rfl
  | prod => rw [Dot.Tree.rounded,Semiring.zero_mul]
  | add l r _ ihl ihr => rw [Dot.Tree.rounded, ihl, ihr, Semiring.add_zero,Semiring.zero_mul]

def feature (α : Type) [Field α] : Vec α := fun _ => 1/4
def W (α : Type) [Field α] : Bool → Vec α := fun _ _ => 0

def tr (α : Type) [Field α] (y : Bool) : Trace Bool α :=
  { used := feature α
    errors := fun _ => ⟨fun _ => 0, fun _ => 0, fun _ => 0⟩
    unit := 1/2^24, maximum := 0, packing := 0, length := 1, radius := 0
    anchor := 0, low := 0, denominator := 2, rest := 1
    output := ⟨fun i => if y = i then 0 else 1/2,1/2⟩ }

def rows := [false,true]

theorem reduced {x : α} (h : 0 ≤ x) : Guard.Reduction x x := by
  refine ⟨.prod 0 0, fun _ => x, max_le_iff.mpr ⟨le_of_lt u_pos, by have : 0 < u α := u_pos; grind⟩,
    by change 1 ≤ 200004; decide, rfl, ?_, ?_⟩
  · change max x (-x) = x
    exact le_antisymm (max_le_iff.mpr ⟨le_refl _,by grind⟩) left_le_max
  · rw [Dot.Tree.rounded, Semiring.add_zero, Semiring.mul_one]

omit [Max α] [LawfulOrderSup α] in
theorem rounded {x : α} (h : 0 ≤ x) : Rounded id x := by
  unfold Rounded u
  simp only [id_eq]
  grind

omit [Max α] [LawfulOrderSup α] in
theorem square_steps {z : α} (hz : 0 ≤ z) (n : Nat) :
    SquareSteps id z n ∧ 0 ≤ squares id z n := by
  induction n with
  | zero => exact ⟨True.intro,hz⟩
  | succ n ih => exact ⟨⟨ih.1,rounded (mul_nonneg ih.2 ih.2)⟩,mul_nonneg ih.2 ih.2⟩

omit [Max α] [LawfulOrderSup α] in
theorem horner_zero (n k : Nat) :
    HornerSteps id (0:α) k n ∧ horner id (0:α) k n = 1 := by
  induction n generalizing k with
  | zero => exact ⟨True.intro,rfl⟩
  | succ n ih =>
    rw [horner,HornerSteps]
    dsimp only [id]
    simp only [Field.div_eq_mul_inv,Semiring.zero_mul,Semiring.add_zero]
    exact ⟨⟨(ih (k+1)).1,rounded (le_refl 0),rounded (le_refl 0),rounded zero_le_one⟩,True.intro⟩

omit [LE α] [LT α] [IsLinearOrder α] [LawfulOrderLT α] [OrderedRing α] [Max α] [LawfulOrderSup α] in
theorem one_pow (n : Nat) : squares id (1:α) n = 1 := by
  induction n with
  | zero => rfl
  | succ n ih => rw [squares,ih,id_eq,Semiring.mul_one]

omit [LE α] [LT α] [IsLinearOrder α] [LawfulOrderLT α] [OrderedRing α] [Max α] [LawfulOrderSup α] in
theorem logit_zero (y i : Bool) : (tr α y).logit 16 (W α) i = 0 := by
  simp only [Trace.logit, W, Semiring.zero_mul, zero_tile]

omit [Max α] [LawfulOrderSup α] in
theorem raw_one (y i : Bool) : (tr α y).raw id 16 (W α) i = 1 := by
  rw [Trace.raw,logit_zero,mass]
  change squares id (1 / horner id (argument id (0:α) 0) 0 16) 9 = 1
  rw [show argument id (0:α) 0 = 0 by unfold argument; simp only [id_eq]; grind,
      (horner_zero _ _).2,show (1:α)/1 = 1 by grind, one_pow]



theorem eval (y : Bool) : Evaluated id rows 16 (W α) (feature α) y (tr α y) := by
  constructor
  · decide
  · decide
  · change (0:α) ≤ 1/2^24 ∧ 1/(2:α)^24 ≤ 1/2^24
    grind
  · intro i _
    have t : Dot.mag (0:α) ≤ 1/(2:α)^24 := max_le_iff.mpr ⟨by grind,by grind⟩
    exact ⟨fun _ _ => t, fun _ _ => t, fun _ _ => t⟩
  · exact fun _ _ => .inl ⟨le_refl _, fun _ _ => rfl⟩
  · exact .inl ⟨le_refl _,fun _ _ => AddCommGroup.sub_self _⟩
  · refine Or.inr ⟨tree α 16, 1, 1, tree_ok, zero_le_one, ?_, ?_, le_refl _⟩
    · rw [(tree_sum _ _).2]
      change 1^2 = Dot.sumTo 16 (fun _ => ((1:α)/4)^2)
      rw [sixteen]
      grind
    · unfold Dot.Rounded64 Dot.mag
      exact max_le_iff.mpr ⟨by grind,by grind⟩
  · refine ⟨0,2 * ((((16 / 16 + 17 : Nat) : α) * (tr α y).unit)) * 1,
      2 * ((((16 / 16 + 17 : Nat) : α) * (tr α y).unit)) * 1,?_⟩
    simp only [tr,Dot.Rounded64,Dot.mag,max_le_iff]
    grind
  · intro i _
    rw [logit_zero]
    change Guarded id (0:α) 0 0
    refine ⟨le_refl _,le_refl _,le_refl _,?_,rounded (by grind),rfl⟩
    simp only [id_eq]
    grind
  · intro i _
    rw [logit_zero]
    change KernelSteps id (argument id (0:α) 0)
    rw [show argument id (0:α) 0 = 0 by unfold argument; simp only [id_eq]; grind]
    refine ⟨(horner_zero _ _).1,?_,?_⟩
    · rw [(horner_zero _ _).2]
      exact rounded (by grind)
    · rw [(horner_zero _ _).2,id_eq]
      exact (square_steps (by grind) _).1
  · change Guard.Reduction (2:α) _
    simp only [total,rows,List.map_cons,List.map_nil,List.sum_cons,List.sum_nil,raw_one,Semiring.add_zero]
    rw [show (1:α)+1=2 by grind]
    exact reduced (by grind)
  · change Guard.Reduction (1:α) _
    cases y <;> simp [total,rows,offLabel,raw_one,Semiring.add_zero,AddCommMonoid.zero_add] <;>
      exact reduced zero_le_one
  · intro i _
    rw [show (tr α y).denominator = 2 by rfl]
    simp only [offLabel,raw_one]
    split <;> next h =>
      constructor
      · exact rounded (by grind)
      · simp only [tr,h,ite_true,ite_false,id_eq] <;> grind
  · change Rounded id ((1:α)/2) ∧ (1:α)/2 = (1:α)/2
    exact ⟨rounded (by grind),rfl⟩



def reading (α : Type) [Field α] : Reading α :=
  ⟨0,1/2,0,slack α ^ 4,1/2,3/2⟩

def allRows : Bool → Bool := fun _ => true

variable [Min α] [LawfulOrderInf α]
theorem terms : Terms rows (tr α false).output (tr α true).output false true allRows allRows (reading α) := by
  constructor
  · simp [reading,inspected,allRows,rows,total,dot,tr,Semiring.add_zero]
    change Guard.Reduction (0:α) (0*(1/2) + (1/2*0 + 0))
    rw [show (0:α)*(1/2)+(1/2*0+0)=0 by grind]
    exact reduced (le_refl (0:α))
  · change Guard.Reduction ((1:α)/2) ((1:α)/2 * (1/2) + (1/2)*(1/2))
    rw [show (1:α)/2*(1/2)+1/2*(1/2)=1/2 by grind]
    exact reduced (by grind)
  · refine ⟨0,0,?_,?_,?_⟩
    · exact le_antisymm (le_min_iff.mpr ⟨le_refl _,le_refl _⟩) min_le_left
    · simp only [mask,allRows,ite_true,total,rows,List.map_cons,List.map_nil,List.sum_cons,
        List.sum_nil,Semiring.add_zero,Semiring.mul_zero]
      exact reduced (le_refl _)
    · simp only [mask,allRows,ite_true,total,rows,List.map_cons,List.map_nil,List.sum_cons,
        List.sum_nil,Semiring.add_zero,Semiring.zero_mul]
      exact reduced (le_refl _)

omit [Min α] [LawfulOrderInf α] [Max α] [LawfulOrderSup α] in
theorem factor_zero : FactorSteps id (0:α) ∧ factor id (0:α) = slack α := by
  have b : base id (0:α) = 1 := by unfold base; simp only [id_eq]; grind
  constructor
  · refine ⟨by grind,rounded (by grind),rounded (by simp only [id_eq]; grind),?_,?_⟩
    · rw [b]
      exact (square_steps zero_le_one 5).1
    · rw [b,one_pow]
      exact rounded (by unfold slack; grind)
  · rw [factor,b,one_pow,id_eq,Semiring.mul_one]

omit [Min α] [LawfulOrderInf α] [Max α] [LawfulOrderSup α] in
theorem gain : GainSteps id (tr α false).radius (tr α true).radius (reading α).G := by
  change GainSteps id (0:α) 0 (slack α ^ 4)
  refine ⟨factor_zero.1,factor_zero.1,?_,?_,.inl ?_⟩
  · rw [factor_zero.2]
    exact rounded (by unfold slack; grind)
  · rw [pair,factor_zero.2,id_eq]
    exact rounded (by unfold slack; grind)
  · rw [denseGain,pair,factor_zero.2]
    simp only [id_eq]
    grind

omit [Min α] [LawfulOrderInf α] in
theorem feature_ok : Feature 16 (feature α) (feature α) (reading α) := by
  refine ⟨tree α 16,tree α 16,tree_ok,tree_ok,?_⟩
  simp only [feature,reading,(tree_sum _ _).2,Function.comp_def,sixteen]
  rw [show Dot.mag ((1:α)/4 * (1/4)) = 1/4 * (1/4) from
     le_antisymm (max_le_iff.mpr ⟨le_refl _,by grind⟩) left_le_max]
  grind

omit [Min α] [LawfulOrderInf α] [Max α] [LawfulOrderSup α] in
theorem out : Outward (reading α) (-2) (-(1/8)) := by
  refine ⟨0,1,0,0,1/4,-1,-(1/4),?_⟩
  simp only [reading,slack]
  refine ⟨?_,?_,?_,?_,?_,?_,?_,?_⟩
  · grind
  · grind
  · grind
  · grind
  · grind
  · grind
  · grind
  · intro z hz
    rcases hz with rfl | rfl <;> grind



omit [Min α] [LawfulOrderInf α] [Max α] [LawfulOrderSup α] in
theorem target_eq (E : Exp α) :
    target E rows 16 (W α) (feature α) (feature α) false true = -(1/2) := by
  have h (i : Bool) : E.exp (exactLogit 16 (W α) (feature α) i) = 1 := by
    simp only [exactLogit,W,Semiring.zero_mul,sixteen,Semiring.mul_zero,E.zero]
  simp only [target, score, probabilities, dot, normalize, total, rows, List.map_cons,
    List.map_nil,List.sum_cons,List.sum_nil,Semiring.add_zero,h,oneHot]
  simp only [Bool.false_eq_true,Bool.true_eq_false,↓reduceIte,feature,sixteen]
  grind

variable [DecidableLE α] [DecidableLT α]
theorem demonstrated (E : Exp α) :
    let s := target E rows 16 (W α) (feature α) (feature α) false true
    let report : Option (α × α) := some (-2,-(1/8))
    s = -(1/2) ∧ -2 ≤ s ∧ s ≤ -(1/8) ∧
    screen 0 report = some false ∧ screen (-(1/2)) report = none ∧
    resolve (-(1/2)) report (fun _ => false) = decide (-(1/2) < s) := by
  have hs := target_eq E
  have result := Guard.solve E id rows 16 (W α) (feature α) (feature α)
    false true allRows allRows (tr α false) (tr α true) (reading α) (-2) (-(1/8))
    (-(1/2)) (fun _ => false) (by decide) (by decide) (by decide)
    (eval _) (eval _) terms gain feature_ok out (by intro _; rw [hs]; simp [lt_irrefl])
  exact ⟨hs,result.1.1,result.1.2, by simp only [screen]; grind,
    by simp only [screen]; grind,result.2.2⟩

end DecisionCertificates.StrictCutoff.Guard.Witness
