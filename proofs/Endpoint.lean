import Std

/-!
Binary plane calculation for an arbitrary finite list of comparison sites.
A pair is (switch bit, coordinate).  Addition is XOR, multiplication AND.
The hypothesis on a list of slots says that switch bit zero forces its
coordinate to vanish. No graph-theoretic construction is assumed in Lean.
-/
namespace Endpoint

abbrev Slot := Bool × Bool

def det (u v : Slot) := (u.1 && v.2) ^^ (v.1 && u.2)

def sx : List Slot → Bool
  | [] => false
  | a :: t => a.1 ^^ sx t

def sy : List Slot → Bool
  | [] => false
  | a :: t => a.2 ^^ sy t

def linear (u : Slot) : List Slot → Bool
  | [] => false
  | a :: t => det a u ^^ linear u t

def pairs : List Slot → Bool
  | [] => false
  | a :: t => linear a t ^^ pairs t

def valid (l : List Slot) := ∀ a ∈ l, a.1 = false → a.2 = false

def test (b u v : Bool) (l : List Slot) : Bool :=
  (b && det (true, u) (true, v)) ^^ linear (!b, u ^^ (b && v)) l ^^ pairs l

private theorem distrib : ∀ (x y a c r s : Bool),
    (det (a,c) (x,y) ^^ det (r,s) (x,y)) = det (a ^^ r, c ^^ s) (x,y) := by decide

theorem sum_linear (u : Slot) (l : List Slot) :
    linear u l = det (sx l, sy l) u := by
  induction l with
  | nil => cases u with | mk x y => cases x <;> cases y <;> rfl
  | cons a t ih =>
    rw [linear, ih, sx, sy]
    exact distrib u.1 u.2 a.1 a.2 (sx t) (sy t)

private theorem step : ∀ (a c r s : Bool), (a = false → c = false) →
    (det (r,s) (a,c) ^^ ((r && s) ^^ s)) =
      (((a ^^ r) && (c ^^ s)) ^^ (c ^^ s)) := by decide

theorem sum_pairs (l : List Slot) (h : valid l) :
    pairs l = ((sx l && sy l) ^^ sy l) := by
  induction l with
  | nil => rfl
  | cons a t ih =>
    have ht : valid t := fun z hz => h z (List.mem_cons_of_mem _ hz)
    rw [pairs, sum_linear, ih ht, sx, sy]
    exact step a.1 a.2 (sx t) (sy t) (h a (by simp))

private theorem factor : ∀ (b u v r s : Bool),
    ((b && det (true,u) (true,v)) ^^ det (r,s) (!b, u ^^ (b && v)) ^^
      ((r && s) ^^ s)) = ((b ^^ r) && (u ^^ (b && v) ^^ s)) := by decide

theorem endpoint_test (b u v : Bool) (l : List Slot) (h : valid l) :
    test b u v l = ((b ^^ sx l) && (u ^^ (b && v) ^^ sy l)) := by
  rw [test, sum_linear, sum_pairs l h]
  exact factor b u v (sx l) (sy l)

/- Here the second coordinate is λ(Hᵢ), not λ(Aᵢ). The incoming bit
   tells whether the preceding edge has the colour of e. Set z equal
   to the last coordinate, making the terminal difference zero. -/
def first : List Slot → Bool → Bool
  | [], z => z
  | a :: _, _ => a.2

def weighted : List Slot → Bool
  | [] => false
  | a :: t => (a.1 && a.2) ^^ weighted t

def walk (incoming : Bool) : List Slot → Bool → Bool
  | [], _ => false
  | a :: t, z =>
    let outgoing := incoming ^^ a.1
    (outgoing && (a.2 ^^ first t z)) ^^ walk outgoing t z

private theorem walk_step : ∀ (i x y a z r s : Bool),
    (((i ^^ x) && (y ^^ a)) ^^
      (((i ^^ x) && a) ^^ (((i ^^ x) ^^ r) && z) ^^ s)) =
    ((i && y) ^^ ((i ^^ (x ^^ r)) && z) ^^ ((x && y) ^^ s)) := by decide

theorem telescope (l : List Slot) (i z : Bool) :
    walk i l z = ((i && first l z) ^^ ((i ^^ sx l) && z) ^^ weighted l) := by
  induction l generalizing i with
  | nil => cases i <;> cases z <;> rfl
  | cons a t ih =>
    simp only [walk, ih, first, sx, weighted]
    exact walk_step i a.1 a.2 (first t z) z (sx t) (weighted t)

private theorem finish : ∀ (b u v r s t : Bool),
    ((b ^^ r) && (u ^^ (b && v) ^^ s)) =
    ((b ^^ r) && (((true && u) ^^ ((true ^^ r) && v) ^^ t) ^^ (s ^^ t))) := by decide

/-- The error sum is the difference sy A + weighted H. -/
theorem selection (b z : Bool) (A H : List Slot) (h : valid A) (same : sx A = sx H) :
    test b (first H z) z A =
      ((b ^^ sx H) && (walk true H z ^^ (sy A ^^ weighted H))) := by
  rw [endpoint_test _ _ _ _ h, same, telescope]
  exact finish b (first H z) z (sx H) (sy A) (weighted H)

end Endpoint

#print axioms Endpoint.endpoint_test
#print axioms Endpoint.telescope
#print axioms Endpoint.selection
