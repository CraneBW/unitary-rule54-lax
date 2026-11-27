import Std
import Rule54.Finite
import Rule54.Lift
import Rule54.Dressing
import Rule54.Factor

namespace Rule54

/-- The two factors in a letter index one physical output and one input.
    Multiplication takes place in the auxiliary matrix algebra. -/
structure ProductAlgebra (M : Type) where
  unit : M
  mul : M → M → M
  assoc : ∀ a b c, mul (mul a b) c = mul a (mul b c)
  unitL : ∀ a, mul unit a = a
  unitR : ∀ a, mul a unit = a

def row {M S : Type} (p : ProductAlgebra M) (T : S → M) : List S → M
  | [] => p.unit
  | x :: xs => p.mul (T x) (row p T xs)

/-- Train induction, for arbitrary site count and arbitrary words. -/
theorem train {M S : Type} (p : ProductAlgebra M) (T V : S → M) (r : M)
    (localEq : ∀ x, p.mul r (T x) = p.mul (V x) r) (w : List S) :
    p.mul r (row p T w) = p.mul (row p V w) r := by
  induction w with
  | nil => exact (p.unitR r).trans (p.unitL r).symm
  | cons x xs ih =>
    change p.mul r (p.mul (T x) _) = p.mul (p.mul (V x) _) r
    rw [← p.assoc, localEq x, p.assoc, ih, ← p.assoc]

/-- Close the auxiliary line. Both RLL and ALU have precisely these hypotheses
    after taking physical matrix entries. Only the inserted auxiliary matrix
    must move cyclically through the trace. -/
theorem commutingTransfers {M S K : Type} (p : ProductAlgebra M) (T V : S → M)
    (r ri : M) (tr : M → K) (rightInv : p.mul r ri = p.unit)
    (leftInv : p.mul ri r = p.unit)
    (cyclic : ∀ x, tr (p.mul r x) = tr (p.mul x r))
    (localEq : ∀ x, p.mul r (T x) = p.mul (V x) r) (w : List S) :
    tr (row p T w) = tr (row p V w) := by
  have h := train p T V r localEq w
  calc
    tr (row p T w) = tr (p.mul (p.mul (row p T w) ri) r) := by
      rw [p.assoc, leftInv, p.unitR]
    _ = tr (p.mul r (p.mul (row p T w) ri)) := (cyclic _).symm
    _ = tr (p.mul (row p V w) (p.mul r ri)) := by rw [← p.assoc, h, p.assoc]
    _ = tr (row p V w) := by rw [rightInv, p.unitR]

def qsum {A : Type} (xs : List A) (f : A → Int) : Int :=
  xs.foldr (fun x total => f x + total) 0

theorem sumAdd {A : Type} (xs : List A) (f g : A → Int) :
    qsum xs (fun x => f x + g x) = qsum xs f + qsum xs g := by
  induction xs with
  | nil => exact (Int.zero_add 0).symm
  | cons x xs ih =>
    change f x + g x + qsum xs (fun t => f t + g t) = (f x + qsum xs f) + (g x + qsum xs g)
    rw [ih]
    ac_rfl

theorem sumZero {A : Type} (xs : List A) : qsum xs (fun _ => 0) = 0 := by
  induction xs with
  | nil => rfl
  | cons x xs ih => change 0 + qsum xs _ = 0; rw [ih, Int.zero_add]

theorem sumSwap {A B : Type} (xs : List A) (ys : List B) (f : A → B → Int) :
    qsum xs (fun x => qsum ys (f x)) = qsum ys (fun y => qsum xs (fun x => f x y)) := by
  induction xs with
  | nil => exact (sumZero ys).symm
  | cons x xs ih =>
    change qsum ys (f x) + qsum xs _ = qsum ys (fun y => f x y + qsum xs _)
    rw [ih, sumAdd]

theorem sumCongr {A : Type} (xs : List A) {f g : A → Int} (h : ∀ x, f x = g x) :
    qsum xs f = qsum xs g := by
  induction xs with
  | nil => rfl
  | cons x xs ih => change f x + qsum xs f = g x + qsum xs g; rw [h, ih]

/-- Auxiliary matrix cyclicity, with an explicit finite index list. -/
theorem traceCyclic {A : Type} (indices : List A) (r x : A → A → Int) :
    qsum indices (fun i => qsum indices (fun j => r i j * x j i)) =
    qsum indices (fun i => qsum indices (fun j => x i j * r j i)) := by
  rw [sumSwap]
  apply sumCongr
  intro i
  apply sumCongr
  intro j
  exact Int.mul_comm _ _

def bit : Bool → Int | false => 0 | true => 1

/-- Contribution of both incident 11 bonds and the possibly isolated passive 1. -/
def passive (l r : Bool) : Int :=
  bit l + bit r + 2*(1-bit l)*(1-bit r)

theorem flipNeighbors (l r : Bool) : passive (!l) (!r) = passive l r := by
  cases l <;> cases r <;> decide

def active (l x r : Bool) : Int := 2 * (1-bit l) * bit x * (1-bit r)

theorem activeChange (l x y r : Bool) :
    active l y r - active l x r =
      if l || r then 0 else 2*(bit y - bit x) := by
  cases l <;> cases x <;> cases y <;> cases r <;> decide

theorem weightSum {A : Type} (xs : List A) (before after delta : A → Int)
    (law : ∀ x, after x = before x + delta x) :
    (xs.map after).sum = (xs.map before).sum + (xs.map delta).sum := by
  induction xs with
  | nil => rfl
  | cons x xs ih => simp only [List.map_cons, List.sum_cons]; rw [law, ih]; omega

/-- On the open chart b≠0, equality of the off-diagonal product suffices for
    the multiplicative gauge to relate the two pairs. Stated without division. -/
theorem gaugeOrbit (b c b' c' p q : Int) (hb : b ≠ 0)
    (rescale : q*b' = p*b) (prod : b*c = b'*c') : q*c = p*c' := by
  apply Int.eq_of_mul_eq_mul_left hb
  calc
    b*(q*c) = q*(b*c) := by ac_rfl
    _ = q*(b'*c') := congrArg (fun x => q*x) prod
    _ = (q*b')*c' := (Int.mul_assoc _ _ _).symm
    _ = (p*b)*c' := congrArg (fun x => x*c') rescale
    _ = b*(p*c') := by ac_rfl

/-- Recover the three normalized trace invariants over a cancellative field.
    The constants and fourth-power map are explicit to keep the proof independent
    of any particular construction of the complex numbers. -/
theorem momentRecovery {K : Type} [Add K] [Mul K]
    (zero one three four six eight twelve : K) (pow4 : K → K)
    (addLeft : ∀ a b c : K, a+b=a+c → b=c)
    (addRight : ∀ a b c : K, a+c=b+c → a=b)
    (assoc : ∀ a b c : K, a*b*c=a*(b*c))
    (comm : ∀ a b : K, a*b=b*a)
    (cancel : ∀ k u v : K, k ≠ zero → k*u=k*v → u=v)
    (c4 : four ≠ zero) (c8 : eight ≠ zero) (c12 : twelve ≠ zero)
    (x x' h h' z z' : K) (nx : x ≠ zero)
    (m2 : one+four*x=one+four*x')
    (m4 : one+eight*x+eight*h*x+four*x*x=one+eight*x'+eight*h'*x'+four*x'*x')
    (m3 : one+six*x*x+twelve*x*z+three*pow4 h=
      one+six*x'*x'+twelve*x'*z'+three*pow4 h') :
    x=x' ∧ h=h' ∧ z=z' := by
  have dx := cancel four _ _ c4 (addLeft one _ _ m2)
  subst x'
  have h1 := addLeft (one+eight*x) _ _ (addRight _ _ (four*x*x) m4)
  rw [assoc, assoc] at h1
  have h2 := cancel eight _ _ c8 h1
  rw [comm h x, comm h' x] at h2
  have dh := cancel x _ _ nx h2
  subst h'
  have hz := addLeft (one+six*x*x) _ _ (addRight _ _ (three*pow4 h) m3)
  rw [assoc, assoc] at hz
  exact ⟨rfl,rfl,cancel x _ _ nx (cancel twelve _ _ c12 hz)⟩

def fixedG (u : Int) : Int :=
  24863077991521 + 12*u*(-675600977739149 +
    u*(38582010509382956+6546684032227733394*u+793760381994130591683*u*u))

theorem regularBranch : fixedG 0 = 4986289^2 := by decide

def quarticI (a b c d e : Int) := 12*a*e - 3*b*d + c*c
def quarticJ (a b c d e : Int) := 72*a*c*e + 9*b*c*d - 27*a*d*d - 27*b*b*e - 2*c^3
def ppI := quarticI 9525124583929567100196 78560208386732800728 462984126112595472
  (-8107211732869788) 24863077991521
def ppJ := quarticJ 9525124583929567100196 78560208386732800728 462984126112595472
  (-8107211732869788) 24863077991521

theorem fixedDisc : 4*ppI^3 - ppJ^2 =
    27*(2^44*3^8*7^18*11^18*29^12*37^2*332329237*39130016293*1147473323^2) := by decide
theorem fixedNonsingular : 4*ppI^3 - ppJ^2 ≠ 0 := by decide

/-- Clearing the conic chart denominator reduces to this identity, with
    t = beta*w*w. It also holds for singular parameter specializations. -/
theorem conicChart (t : Int) : (1+t)*(1+t)-4*t = (1-t)*(1-t) := by
  simp only [Int.add_mul, Int.mul_add, Int.sub_mul, Int.mul_sub, Int.one_mul, Int.mul_one]
  omega

theorem conicDiscriminant (a b : Int) : (-2*a)*(-2*a) - 4*(a*a-4*b) = 16*b := by
  simp only [Int.mul_sub, Int.mul_assoc, Int.mul_left_comm, Int.mul_comm,
    show (-2 : Int)*(-2) = 4 by decide]
  omega

/-- Each paired old/new bit yields one of the two forced-flip parity identities. -/
theorem forcedPair (x y passiveBit : Bool) (forced : passiveBit = true → y = !x) :
    (bit passiveBit*(bit x+bit y)-bit passiveBit)%2 = 0 := by
  cases x <;> cases y <;> cases passiveBit <;> simp_all [bit]

theorem fixedJInvariant :
    (6912*ppI^3)*737690140547185707504940054813541424529159692323976910995456 =
    (4*ppI^3-ppJ^2)*2670043056017637981710141620604688230603426002617593398599428593 := by decide

/-- The two forced flip parities on the paired cells combine into the
    fourth-root phase difference of a full odd/even period. -/
theorem phaseWeight (o e o' e' h h' k : Int) (parity : h'-h = e+o'+2*k) :
    (o'-e'-2*h')-(o-e-2*h)+(o+e+o'+e') = -4*k := by omega

section
variable {M : Type} (p : ProductAlgebra M)
local infixl:70 " ⋆ " => p.mul

/-- The checked five-spin half-step equation used twice gives the checked
    eight-spin ALU equation. The other two premises are disjoint supports. -/
theorem doubleHalf (b₁ b₂ b₃ b₄ l₁ l₂ l₃ u₁ u₂ u₅ u₆ : M)
    (h₁ : b₃ ⋆ (l₁ ⋆ u₅) = u₁ ⋆ (l₂ ⋆ b₁))
    (h₂ : b₄ ⋆ (l₂ ⋆ u₆) = u₂ ⋆ (l₃ ⋆ b₂))
    (far₁ : b₄ ⋆ u₁ = u₁ ⋆ b₄) (far₂ : b₁ ⋆ u₆ = u₆ ⋆ b₁) :
    (b₄ ⋆ b₃) ⋆ (l₁ ⋆ (u₅ ⋆ u₆)) = (u₁ ⋆ u₂) ⋆ (l₃ ⋆ (b₂ ⋆ b₁)) := by
  calc
    _ = b₄ ⋆ ((b₃ ⋆ (l₁ ⋆ u₅)) ⋆ u₆) := by simp only [p.assoc]
    _ = b₄ ⋆ ((u₁ ⋆ (l₂ ⋆ b₁)) ⋆ u₆) := by rw [h₁]
    _ = (b₄ ⋆ u₁) ⋆ (l₂ ⋆ (b₁ ⋆ u₆)) := by simp only [p.assoc]
    _ = (u₁ ⋆ b₄) ⋆ (l₂ ⋆ (u₆ ⋆ b₁)) := by rw [far₁, far₂]
    _ = u₁ ⋆ ((b₄ ⋆ (l₂ ⋆ u₆)) ⋆ b₁) := by simp only [p.assoc]
    _ = u₁ ⋆ ((u₂ ⋆ (l₃ ⋆ b₂)) ⋆ b₁) := by rw [h₂]
    _ = _ := by simp only [p.assoc]
end

/-- Newton form for an integer polynomial, at consecutive integer nodes. -/
def newton : List Int → Int → Int
  | [], _ => 0
  | c :: cs, x => c + x * newton cs (x-1)

/-- The degree bound used by the exact RLL interpolation certificates. -/
theorem consecutiveRoots (cs : List Int)
    (roots : ∀ i : Nat, i < cs.length → newton cs (i : Int) = 0) (x : Int) :
    newton cs x = 0 := by
  induction cs generalizing x with
  | nil => rfl
  | cons c cs ih =>
    have base := roots 0 (by simp)
    have hc : c = 0 := by simpa [newton] using base
    have inner (i : Nat) (hi : i < cs.length) : newton cs (i : Int) = 0 := by
      have h := roots (i+1) (by simpa using hi)
      simp only [newton, hc, Int.zero_add, Int.natCast_add, Int.natCast_one,
        Int.add_sub_cancel] at h
      have nz : (i : Int)+1 ≠ 0 := by omega
      exact (Int.mul_eq_zero.mp h).resolve_left nz
    simp [newton, hc, ih inner]

/-- A rectangular grid certifies an identity in two independent variables. -/
theorem rectangularRoots (f : Int → Int → Int) (nx ny : Nat)
    (inX : ∀ y, ∃ cs : List Int, cs.length = nx ∧ ∀ x, newton cs x = f x y)
    (inY : ∀ x, ∃ cs : List Int, cs.length = ny ∧ ∀ y, newton cs y = f x y)
    (grid : ∀ i j : Nat, i < nx → j < ny → f i j = 0) (x y : Int) : f x y = 0 := by
  have onLine (j : Nat) (hj : j < ny) : f x j = 0 := by
    obtain ⟨cs, hn, eval⟩ := inX j
    rw [← eval]
    apply consecutiveRoots
    intro i hi
    rw [eval]
    exact grid i j (hn ▸ hi) hj
  obtain ⟨cs, hn, eval⟩ := inY x
  rw [← eval]
  apply consecutiveRoots
  intro j hj
  rw [eval]
  exact onLine j (hn ▸ hj)

/-- Entrywise commutation with every matrix unit forces a scalar matrix.
    The proof uses a specified base index, so no choice of basis index is needed. -/
theorem scalarCentralizer {I K : Type} [DecidableEq I] (base : I) (zero : K)
    (x : I → I → K)
    (units : ∀ i j p q, (if q=j then x i p else zero) =
                        (if i=p then x q j else zero)) :
    ∃ c, ∀ i j, x i j = if i=j then c else zero := by
  refine ⟨x base base, ?_⟩
  intro i j
  by_cases h : i=j
  · subst j
    simpa using units i base i base
  · simpa [h] using units i base j base

/-- The regular tensor on k stacked rows is a queue, emptying its old
    contents when precisely as many cells are inserted. -/
theorem shiftRegister {I : Type} (old incoming : List I)
    (same : incoming.length = old.length) :
    (old++incoming).take incoming.length = old ∧
    (old++incoming).drop incoming.length = incoming := by
  rw [same]
  simp

/-- A simultaneous change of both Ising spins preserves their bond. -/
def spinBond (k : Int) (x y : Bool) : Int := if x=y then 1+k else 1-k

theorem flippedBond (k : Int) (x y : Bool) :
    spinBond k x (!y) = spinBond k (!x) y := by cases x <;> cases y <;> rfl

/-- The nonconstant weights of the two monomial half-step paths. -/
theorem monomialHalf (k : Int) (q r t v m : Bool) :
    spinBond k t m * spinBond k q t * spinBond k r (!v) =
    spinBond k q t * spinBond k (!r) v * spinBond k t m := by
  rw [flippedBond]
  ac_rfl

/-- Diagonal checked exchanges obey braid when spectral ratios compose on
    each ordered pair of auxiliary words. -/
theorem diagonalBraid {K I : Type} (p : ProductAlgebra K)
    (comm : ∀ a b, p.mul a b = p.mul b a) (r t : I → I → K)
    (rr : ∀ x y z, p.mul (r x y) (r y z) = r x z)
    (tt : ∀ x y z, p.mul (t x y) (t y z) = t x z) (x y z : I) :
    p.mul (p.mul (r x y) (t x z)) (r y z) =
    p.mul (p.mul (t y z) (r x z)) (t x y) := by
  calc
    _ = p.mul (p.mul (r x y) (r y z)) (t x z) := by
      rw [p.assoc, comm (t x z) (r y z), ← p.assoc]
    _ = p.mul (r x z) (t x z) := by rw [rr]
    _ = p.mul (r x z) (p.mul (t x y) (t y z)) := by rw [tt]
    _ = p.mul (p.mul (t y z) (r x z)) (t x y) := by
      rw [comm (t x y) (t y z), ← p.assoc, comm (r x z) (t y z)]

/-- The diagonal RCA54 half-step exponent is a current plus a local difference.
    The hypotheses express the bit counts before and after this half-step. -/
theorem triangularDressing (sites freeZero freeOne passive active activeAfter
    bonds bondsAfter isolated grade : Int)
    (occupations : active + activeAfter = sites - freeZero + freeOne)
    (flips : bonds + bondsAfter = 2 * passive)
    (density : grade = bonds + 2 * (freeOne + isolated)) :
    sites - freeZero + 9 * freeOne - 2 * grade =
      (bondsAfter + activeAfter - passive + 4 * freeOne) -
      (bonds + passive - active + 4 * isolated) := by omega

/-- Endomorphisms commuting with a cyclic commutative algebra commute.
    All orbit representatives are supplied constructively by the hypothesis. -/
theorem cyclicCommutant {A V : Type} (act : A → V → V) (v : V)
    (comm : ∀ a b x, act a (act b x) = act b (act a x))
    (cyclic : ∀ x, ∃ a, act a v = x)
    (f g : V → V) (hf : ∀ a x, f (act a x) = act a (f x))
    (hg : ∀ a x, g (act a x) = act a (g x)) (x : V) : f (g x) = g (f x) := by
  obtain ⟨a, ha⟩ := cyclic (f v)
  obtain ⟨b, hb⟩ := cyclic (g v)
  have onBase : f (g v) = g (f v) := by
    calc
      f (g v) = f (act b v) := congrArg f hb.symm
      _ = act b (f v) := hf b v
      _ = act b (act a v) := congrArg (act b) ha.symm
      _ = act a (act b v) := comm b a v
      _ = act a (g v) := congrArg (act a) hb
      _ = g (act a v) := (hg a v).symm
      _ = g (f v) := congrArg g ha
  obtain ⟨c,hc⟩ := cyclic x
  rw [← hc, hg, hf, hf, hg, onBase]

/-- The normalized four-cell contraction formula once a local exchange exists. -/
theorem boundaryRatio {M : Type} (p : ProductAlgebra M) (r a b bi : M)
    (transport : p.mul r b = a) (inverse : p.mul b bi = p.unit) :
    r = p.mul a bi := by
  calc
    r = p.mul r p.unit := (p.unitR r).symm
    _ = p.mul r (p.mul b bi) := congrArg (p.mul r) inverse.symm
    _ = p.mul (p.mul r b) bi := (p.assoc r b bi).symm
    _ = p.mul a bi := congrArg (fun x => p.mul x bi) transport

/-- Adding one interior supercell multiplies the observed matrix element
    by the eigenvalue of its local contraction. -/
theorem chargeRangePower (weight : Nat → Int) (z : Int)
    (base : weight 0 = z) (extend : ∀ n, weight (n+1) = weight n * z) (n : Nat) :
    weight n = z^(n+1) := by
  induction n with
  | zero => exact base.trans (Int.pow_one z).symm
  | succ n ih =>
    exact (extend n).trans ((congrArg (fun a => a*z) ih).trans (Int.pow_succ z (n+1)).symm)

theorem legendreComplement (d p : Int) :
  (d^2+d-2*p)^2-p*(d-1)^2=(d^2-p)*((d+1)^2-4*p) := by
  simp only [Int.pow_succ, Int.pow_zero, Int.one_mul, Int.mul_one, Int.add_mul,
    Int.mul_add, Int.sub_mul, Int.mul_sub, Int.mul_assoc, Int.mul_left_comm, Int.mul_comm]
  simp only [← Int.mul_assoc]
  omega
theorem stochasticBranch (b c : Int) :
  (1-b-c+1)^2-4*((1-b)*(1-c))=(b-c)^2 := by
  simp only [Int.pow_succ, Int.pow_zero, Int.one_mul, Int.mul_one,
    Int.mul_add, Int.sub_mul, Int.mul_sub, Int.mul_assoc, Int.mul_comm]
  simp only [← Int.mul_assoc]
  omega
theorem legendreDiscriminant (x : Int) :
  4*(1-x+x^2)^3-((x+1)*(2*x-1)*(x-2))^2=27*x^2*(1-x)^2 := by
  simp only [Int.pow_succ, Int.pow_zero, Int.one_mul, Int.mul_one, Int.add_mul,
    Int.mul_add, Int.sub_mul, Int.mul_sub, Int.mul_assoc, Int.mul_left_comm, Int.mul_comm]
  simp only [← Int.mul_assoc]
  omega

end Rule54
