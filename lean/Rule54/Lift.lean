import Std

namespace Rule54.Lift

/-- The supported six-spin output words of each input column. -/
def laxSupport : Array (List Nat) := #[
  [0, 2, 4],
  [1, 5, 7],
  [0, 2, 4],
  [3],
  [0, 2, 4, 16, 18, 20, 28],
  [1, 5, 7, 17, 21, 23, 29, 31],
  [6, 22, 24, 26, 30],
  [1, 5, 7, 17, 21, 23, 27, 29, 31],
  [8, 10, 14],
  [9],
  [8, 10, 14],
  [11, 13, 15],
  [12],
  [13, 15],
  [8, 10, 14],
  [11, 13, 15],
  [16, 18, 20],
  [17, 21, 23],
  [16, 18, 20],
  [19],
  [0, 2, 4, 16, 18, 20, 28],
  [1, 5, 7, 17, 21, 23, 29, 31],
  [6, 22, 24, 26, 30],
  [1, 5, 7, 17, 21, 23, 27, 29, 31],
  [6, 22, 24, 26, 30],
  [25],
  [6, 22, 24, 26, 30],
  [1, 5, 7, 17, 21, 23, 27, 29, 31],
  [0, 2, 4, 16, 18, 20, 28],
  [1, 5, 7, 17, 21, 23, 29, 31],
  [6, 22, 24, 26, 30],
  [1, 5, 7, 17, 21, 23, 27, 29, 31],
  [32, 34, 36],
  [33, 37, 39],
  [32, 34, 36],
  [35],
  [32, 34, 36],
  [33, 37, 39],
  [38],
  [33, 37, 39],
  [40, 42, 46],
  [41],
  [40, 42, 46],
  [43, 45, 47],
  [44],
  [45, 47],
  [40, 42, 46],
  [43, 45, 47],
  [48, 50, 52],
  [49, 53, 55],
  [48, 50, 52],
  [51],
  [48, 50, 52, 60],
  [49, 53, 55, 61, 63],
  [54, 56, 58, 62],
  [49, 53, 55, 59, 61, 63],
  [54, 56, 58, 62],
  [57],
  [54, 56, 58, 62],
  [49, 53, 55, 59, 61, 63],
  [48, 50, 52, 60],
  [49, 53, 55, 61, 63],
  [54, 56, 58, 62],
  [49, 53, 55, 59, 61, 63]
]

/-- The five-spin output words and their diagonal-entry grading. -/
def halfColumns : Array (List (Nat × Int)) := #[
  [(0, -2), (2, -1), (8, -1), (10, 0)],
  [(3, -1), (11, 0)],
  [(0, -1), (2, 0), (4, -2), (8, 0), (10, 1)],
  [(1, -1), (5, -2), (7, -3), (9, 0)],
  [(14, 0)],
  [(13, 1), (15, 0)],
  [(12, 0)],
  [(13, 0), (15, -1)],
  [(0, -1), (2, 0), (8, 0), (10, 1)],
  [(3, 0), (11, 1)],
  [(0, 0), (2, 1), (4, -1), (8, 1), (10, 2)],
  [(1, 0), (5, -1), (7, -2), (9, 1)],
  [(6, 0)],
  [(1, 2), (5, 1), (7, 0)],
  [(0, 1), (2, 2), (4, 0), (8, 2), (10, 3)],
  [(1, 1), (5, 0), (7, -1), (9, 2)],
  [(24, -1), (26, 0)],
  [(27, 0)],
  [(24, 0), (26, 1)],
  [(25, 0)],
  [(30, 0)],
  [(29, 1), (31, 0)],
  [(28, 0)],
  [(29, 0), (31, -1)],
  [(16, -1), (18, 0)],
  [(19, 0)],
  [(16, 0), (18, 1), (20, -1)],
  [(17, 0), (21, -1), (23, -2)],
  [(22, 0)],
  [(17, 2), (21, 1), (23, 0)],
  [(16, 1), (18, 2), (20, 0)],
  [(17, 1), (21, 0), (23, -1)]
]

def potential (width word : Nat) : Int :=
  ((List.range width).map fun k =>
    let bit : Int := if word.testBit (width-1-k) then 1 else 0
    let nextBit : Int := if k+1 < width && word.testBit (width-2-k) then 1 else 0
    let sign : Int := if k%2 == 0 then -1 else 1
    sign * (-bit + 2*(Int.ofNat (k+1))*bit*nextBit)).sum

abbrev Column := Nat → List (Nat × Int)

def lax (x : Nat) : List (Nat × Int) :=
  (laxSupport[x]!).map fun y => (y, potential 6 y - potential 6 x)

def half (x : Nat) : List (Nat × Int) := halfColumns[x]!

def gate (x : Nat) : List (Nat × Int) :=
  if x == 0 then [(0,1),(2,0)] else
  if x == 2 then [(0,0),(2,-1)] else [(x ^^^ 2,0)]

/-- The right offset determines the local input bits in the seven-spin word. -/
def apply (offset width : Nat) (column : Column) (state : Nat × Int) :
    List (Nat × Int) :=
  let radix := 2^offset
  let localInput := (state.1 / radix) % 2^width
  (column localInput).map fun (out,degree) =>
    (state.1 - localInput*radix + out*radix, state.2 + degree)

def halfPaths (x : Nat) : List (Nat × Int) :=
  let lhs := (((apply 0 3 gate (x,0)).flatMap (apply 1 6 lax)).flatMap (apply 0 5 half))
  let rhs := (((apply 2 5 half (x,0)).flatMap (apply 0 6 lax)).flatMap (apply 4 3 gate))
  lhs ++ rhs

def agrees (paths : List (Nat × Int)) : Bool :=
  paths.all fun a => paths.all fun b =>
    if a.1 = b.1 then @decide (a.2 = b.2) (Int.decEq _ _) else true

set_option maxRecDepth 100000 in
set_option maxHeartbeats 0 in
/-- Every supported seven-spin contraction path has the same grade as all
    paths with the same two endpoints, across both sides of the half-step. -/
theorem halfPathDegrees : (List.range 128).all (fun x => agrees (halfPaths x)) = true := by
  decide +kernel

/-- Moving an origin in an open interval adds the current times the displacement. -/
def shiftedBonds (offset : Int) (bonds : List (Int × Int)) : Int :=
  (bonds.map fun (site,current) => (site+offset)*current).sum

theorem shiftWeights (offset : Int) (bonds : List (Int × Int)) :
    shiftedBonds offset bonds = shiftedBonds 0 bonds +
      offset * (bonds.map Prod.snd).sum := by
  induction bonds with
  | nil => simp [shiftedBonds]
  | cons head tail ih =>
    rcases head with ⟨site, current⟩
    change (site+offset)*current + shiftedBonds offset tail =
      ((site+0)*current + shiftedBonds 0 tail) + offset*(current+(tail.map Prod.snd).sum)
    rw [ih, Int.add_mul, Int.mul_add, Int.add_zero]
    omega

end Rule54.Lift
