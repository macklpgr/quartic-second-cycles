import Std

/-!
The two-circuit repeated-slot computation in the last row of the table.
A slot is (s,ν). At a given vertex set H=(1,η), E=(0,δ), B=(δ,β),
where β=Ω(H,E). The remaining slots U,V may be at the same other site,
so Ω(U,V) is left free. k and l are the order bits against that site
or those sites. No axioms for determinants or trails are assumed here.
-/
namespace Collapse
abbrev Slot := Bool × Bool

def wedge (a b : Slot) := (a.1 && b.2) ^^ (b.1 && a.2)
def omega (a b : Slot) (k : Bool) :=
  (a.2 && b.2) ^^ (k && a.1 && b.1)

-- s ∧ ν ∧ Ω, evaluated by splitting the four slots into pairs.
def four (h e u v : Slot) (β k l w : Bool) : Bool :=
  (wedge h e && w) ^^ (wedge h u && omega e v l) ^^
  (wedge h v && omega e u k) ^^ (wedge e u && omega h v l) ^^
  (wedge e v && omega h u k) ^^ (wedge u v && β)

-- s ∧ Ω on the shortened list.
def three (b u v : Slot) (k l w : Bool) : Bool :=
  (b.1 && w) ^^ (u.1 && omega b v l) ^^ (v.1 && omega b u k)

set_option maxHeartbeats 2800000 in
theorem four_to_three : ∀ (η δ β k l w : Bool) (u v : Slot),
  four (true,η) (false,δ) u v β k l w = three (δ,β) u v k l w := by
  have tab : ∀ η δ β k l w a b c d : Bool,
      four (true,η) (false,δ) (a,b) (c,d) β k l w =
      three (δ,β) (a,b) (c,d) k l w := by decide
  intro η δ β k l w u v
  exact tab η δ β k l w u.1 u.2 v.1 v.2

theorem three_to_two : ∀ (η δ β k : Bool) (b : Slot),
  three b (true,η) (false,δ) k k β = wedge b (δ,β) := by
  have tab : ∀ η δ β k p q : Bool,
      three (p,q) (true,η) (false,δ) k k β = wedge (p,q) (δ,β) := by decide
  intro η δ β k b
  exact tab η δ β k b.1 b.2

theorem two_pairs (η δ β η' δ' β' k : Bool) :
    four (true,η) (false,δ) (true,η') (false,δ') β k k β' =
      wedge (δ,β) (δ',β') := by
  rw [four_to_three, three_to_two]

end Collapse
#print axioms Collapse.four_to_three
#print axioms Collapse.three_to_two
#print axioms Collapse.two_pairs
