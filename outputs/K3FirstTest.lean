import Std

/-!
Exact consequences of the proposed low-charge model. The two hypotheses about
the flux sum and modular transformation are explicit. No geometric or analytic
input is proved here. Run with lean +leanprover/lean4:v4.33.1 K3FirstTest.lean
-/
namespace K3FirstTest

def ell (x₀ x₁ x₂ x₃ : Int) : Int := 872*x₀ - 222*x₁ + 12*x₂ + x₃

-- xᵢ are 32 times unhalved zero-sector coefficients. Each odd flux adds 8
-- in these units. The Sp side carries the factor of 1/2 in the global law.
def oddFluxes : Int := 2^21 - 2^10
def test (x₀ x₁ x₂ x₃ : Int) : Prop :=
  2 * ell x₀ x₁ x₂ (x₃ + 8 * oddFluxes) = 4096 * ell x₀ x₁ x₂ x₃

theorem constraint (x₀ x₁ x₂ x₃ : Int) :
    test x₀ x₁ x₂ x₃ ↔ ell x₀ x₁ x₂ x₃ = 32*256 := by
  unfold test oddFluxes ell
  omega

theorem prediction (x₃ : Int) : test 5 0 240 x₃ ↔ x₃ = 952 := by
  rw [constraint]
  unfold ell
  omega

theorem failure : ¬test 5 0 240 (32 * 2400) := by
  rw [prediction]
  decide

-- Marked plane, two possible complete flags, and the two single lines.
theorem flag_product (m n f g : Int) :
    8*m*n - 4*(f*n + m*g + f*g) + 3*(2*f*g) =
      2 * ((2*m - f)*(2*n - g)) := by
  grind

-- Independent rational arithmetic for the models.
def split (origin nilpotent : Rat) : Rat :=
  -origin / 4 + nilpotent / 2
def hilb3 : Rat := 24 + 24*24 + (24*25*26 : Rat)/6
def k2 : Rat := 24 * (split 1 0 + 3/2)
def k3 : Rat := hilb3 * (split 3 2 + 1/2)

theorem rank_one_check : k2 = 30 := by decide +kernel
theorem strict_low : (k2/4 = 15/2) ∧ (k3 = 2400) := by decide +kernel
theorem point_model : 24 * split 1 (-1) = -18 := by decide +kernel
theorem rank_two_failure : (k3 * 32 ≠ 952) := by decide +kernel
end K3FirstTest

namespace K3FirstTest

-- In units of eighths, the tentative vector-sheaf count cannot vanish for
-- any integer assigned to the one remaining commuting-chart vertex.
theorem vector_charge_one_nonzero (nu : Int) :
    243 - 8*75 - 4*81 + 12*nu ≠ 0 := by omega

theorem vector_charge_one :
    (243 - 8*75 - 4*81 + 12*(-3) : Int) = -717 := by decide

-- This implication leaves the four local integer weights arbitrary.
theorem obstruction (a b c d : Int) :
    3200*(-a + 2*b + 0*c + 2*d) ≠ 119 := by omega
end K3FirstTest
