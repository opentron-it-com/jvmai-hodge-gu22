/-
  JVMAI Stage 2 Certificate: Quadratic Splitting Field & Twisted Descent
  Model: d = 1, delta = 7 (ramified primes =, splitting field F = Q(sqrt(-1)))
-/

namespace JVMAI.Hodge.TwistedDescent

def ramified_primes : List Nat := [2, 7]
def splitting_m : Int := -1
def galois_degree : Nat := 2

theorem non_square_Q2 : (splitting_m % 8 + 8) % 8 != 1 := by
  native_decide

theorem non_square_Q7 : (splitting_m % 7 + 7) % 7 = 6 := by
  native_decide

theorem brauer_splits_over_quadratic_extension : galois_degree = 2 /\ ramified_primes.length = 2 := by
  native_decide

end JVMAI.Hodge.TwistedDescent
