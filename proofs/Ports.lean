import Std
namespace SixPorts
-- Perfect matchings in the lexicographic order of the paper.
-- Each bit is an edge of K₆, numbered by the pair's lexicographic index.
def bits : Fin 15 → Nat := 
  fun i => match i.val with
  | 0 => 16897
  | 1 => 9217
  | 2 => 6145
  | 3 => 16450
  | 4 => 8322
  | 5 => 4354
  | 6 => 16420
  | 7 => 2180
  | 8 => 1284
  | 9 => 8232
  | 10 => 2120
  | 11 => 776
  | 12 => 4144
  | 13 => 1104
  | 14 => 656
  | _ => 0
def entry (i j : Fin 15) : Nat := if bits i &&& bits j == 0 then 1 else 0
theorem compatibility : ∀ i j : Fin 15, entry i j =
    (entry i 0 * entry 4 j + entry i 1 * entry 3 j +
     entry i 3 * entry 1 j + entry i 4 * entry 0 j) % 2 := by
  set_option maxRecDepth 8000 in
    set_option maxHeartbeats 2000000 in decide
end SixPorts
#print axioms SixPorts.compatibility
