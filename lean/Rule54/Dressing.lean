import Std

namespace Rule54.Dressing

/-- Contribution of two consecutive two-bit cells to the diagonal circuit. -/
def weight (x y : Nat) : Nat :=
  let o := x / 2
  let e := x % 2
  let p := y / 2
  let f := y % 2
  o*e + e*p + 2*(1-o)*e*(1-p) + 2*(1-e)*p*(1-f)

def leftCode (x : Nat) := if x / 2 = 0 then 0 else x
def rightCode (x : Nat) := if x % 2 = 0 then 0 else x

/-- The previous cell needs only its right endpoint class. -/
theorem rightEndpoint : ∀ x y z : Fin 4, rightCode x.val = rightCode y.val →
    weight x.val z.val = weight y.val z.val := by decide

/-- The next cell needs only its left endpoint class. -/
theorem leftEndpoint : ∀ x y z : Fin 4, leftCode y.val = leftCode z.val →
    weight x.val y.val = weight x.val z.val := by decide

def timeLeft (x : Nat) : Nat := 2*(x/2) + ((x/2 + x%2)%2)
def timeRight (x : Nat) : Nat := 2*((x/2 + x%2)%2) + x%2
def timePotential (x : Nat) : Int := if x = 2 then 1 else if x = 3 then -1 else 0
def allowed (x l r y : Nat) : Bool := (l+r = 0) || (x+y=1)
def gateGrade (x l r y : Nat) : Int :=
  if l+r=0 then 2*((y : Int)-(x : Int)) else 0

def timeCheck (a i : Fin 4) (p' r' : Fin 2) : Bool :=
  let l := a.val/2
  let r := a.val%2
  let p := i.val/2
  let q := i.val%2
  let b := 2*p'.val+q
  let o := 2*l+r'.val
  !(allowed p r q p'.val && allowed r l p'.val r'.val) ||
    (leftCode o = leftCode (timeLeft a.val) &&
     rightCode i.val = rightCode (timeRight b) &&
     (weight o (timeLeft b) : Int)-(weight (timeRight a.val) i.val : Int)
       + timePotential b-timePotential a.val =
       gateGrade p r q p'.val + gateGrade r l p'.val r'.val)

/-- Every allowed two-gate path acquires its physical face exponent. -/
theorem physicalTimeDressing :
    ∀ a i : Fin 4, ∀ p r : Fin 2, timeCheck a i p r = true := by decide

/-- The internal middle cell in a stack contributes a virtual coboundary. -/
theorem fusionPotential (a b c d e f g h : Int) :
    (a-b+c-d)+(e-f+g-h)=a-f+((c+g+e)-(d+h+b)) := by omega

/-- A residue class fixes one Pauli label on each of the three shift cycles.
    Two of the five labels remain free on any chosen window. -/
theorem fiveCellCounting : 9*16^(5-3) = 2304 ∧ 4^(9-3) = 4096 ∧ 2304 < 4096 := by decide

/-- Strict row dominance rules out a nonzero local coefficient with invariant image.
    Both sides have already been multiplied by the shift-trace denominator. -/
theorem primitiveContraction (numerator : Nat) (h : 4096*numerator ≤ 2304*numerator) :
    numerator = 0 := by omega

/-- Inversion of the physical face exchanges the two complementary divisors. -/
theorem inverseDivisors (d p : Int) :
   (d^2*p-d^2+d*p-p^2)-(p-d^2+d*p-p^2)=p*(d^2-1) := by
  simp only [Int.mul_sub, Int.mul_one, Int.mul_comm]
  omega

/-- On the last-control-one block the first update is a permutation. On the
    zero block the first update has rank at most four plus twice the face rank. -/
theorem singularTimeRanks (faceRank zeroRank : Nat) (h : faceRank ≤ 1)
    (upper : zeroRank ≤ 4 + 2*faceRank) : zeroRank < 6+faceRank := by omega

/-- The local mixed exchange on the last-control-one input sector would require
    equal ranks after the spectator-cell multiplicities are inserted. -/
theorem singularMixedObstruction (zeroRank oneRank : Nat) (h : zeroRank < oneRank) :
    16*oneRank ≠ 8*(zeroRank+oneRank) := by omega

/-- The second quartic factor has a fixed sign in the interior stochastic square. -/
theorem stochasticLinearFactor (b c : Int) :
    (1-b-c)^2+(1-b-c)-2*((1-b)*(1-c)) = -(b*(1-b)+c*(1-c)) := by
  simp only [Int.pow_succ, Int.pow_zero, Int.one_mul, Int.mul_one,
     Int.mul_sub, Int.sub_mul, Int.mul_assoc, Int.mul_comm]
  simp only [← Int.mul_assoc]
  omega

/-- On the inverse-chart divisor the stochastic branch factor bounds the determinant. -/
theorem stochasticInverseBranch (d : Int) :
    (d+1)^2-4*d^2=(1-d)*(1+3*d) := by
  simp only [Int.pow_succ, Int.pow_zero, Int.one_mul, Int.mul_one, Int.mul_add,
    Int.mul_sub, Int.sub_mul, Int.mul_assoc, Int.mul_comm]
  simp only [← Int.mul_assoc]
  omega

end Rule54.Dressing
