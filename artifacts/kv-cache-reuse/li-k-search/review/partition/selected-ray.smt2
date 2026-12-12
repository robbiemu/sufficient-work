; An open, unbounded coefficient fiber W(a) = (sqrt(a), +infinity) for a >= 0.
; Each check asks for a counterexample over arbitrary real operands.
(set-option :print-success false)
(declare-const a Real)
(declare-const v Real)
(declare-const u Real)
(declare-const s Real)
(declare-const x Real)
(declare-const y Real)
(declare-const p Real)
(declare-const c Real)
(declare-const z Real)
(declare-const A Real)
(declare-const B Real)

; A pure polynomial-sign predicate for A+B*sqrt(a)>0.
(define-fun positive ((a Real) (A Real) (B Real)) Bool
  (or (and (= B 0) (> A 0))
      (and (> B 0) (or (> A 0) (> (* a B B) (* A A))))
      (and (< B 0) (> A 0) (> (* A A) (* a B B)))))
(assert (>= v 0))
(assert (= (* v v) a))

; The image fiber has endpoints v/(1+v), 1. Its selected midpoint s
; inverts to u = 1+2v under the proof's normalization.
(push)
(assert (= (* (+ 1 v) (- (* 2 s) 1)) v))
(assert (= (* s (+ 1 u)) u))
(assert (distinct u (+ 1 (* 2 v))))
(check-sat-using qfnra-nlsat)
(pop)

(assert (= u (+ 1 (* 2 v))))
(push)
(assert (xor (positive a A B) (> (+ A (* B v)) 0)))
(check-sat-using qfnra-nlsat)
(pop)

; The selected cell is the relatively open ray y=0 and x<u.
(push)
(assert (xor (and (= y 0) (< x u))
             (and (= y 0) (positive a (- 1 x) 2))))
(check-sat-using qfnra-nlsat)
(pop)

; Eliminate an actual quantified witness in an open interval.
(push)
(assert (xor (exists ((t Real)) (and (< t u) (> t z))) (> u z)))
(check-sat-using (then qe qfnra-nlsat))
(pop)

; For p != 0, z is the zero of p*x+c. On the ray x<u a positive
; slope has a positive witness iff z<u, and a negative slope always
; has one by unboundedness on the left. A zero slope is constant.
(define-fun pos-side ((a Real) (p Real) (c Real)) Bool
  (or (< p 0) (positive a (+ p c) (* 2 p))))
(define-fun neg-side ((a Real) (p Real) (c Real)) Bool
  (or (> p 0) (positive a (- (+ p c)) (* (- 2) p))))
(assert (or (= p 0) (= (+ (* p z) c) 0)))
(push)
(assert (xor (pos-side a p c)
             (or (< p 0) (and (> p 0) (> u z)) (and (= p 0) (> c 0)))))
(check-sat-using qfnra-nlsat)
(pop)
(push)
(assert (xor (neg-side a p c)
             (or (> p 0) (and (< p 0) (> u z)) (and (= p 0) (< c 0)))))
(check-sat-using qfnra-nlsat)
(pop)
