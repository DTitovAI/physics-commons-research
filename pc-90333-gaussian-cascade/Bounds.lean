import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith

namespace Cascade

-- Telescoping identity for the n-scaled Jacobi matrix.
theorem cube_return (j n : Int) :
    (2*j-1)^3 + (j^2-n^2)*(6*j-1) + ((j-1)^2-n^2)*(6*j-5) =
    5*(j^4-(j-1)^4) + (1-6*n^2)*(j^2-(j-1)^2) := by ring

theorem cube_sum (n : Int) :
    5*n^4 + (1-6*n^2)*n^2 = -n^2*(n^2-1) := by ring

theorem residue_power (n k : Int) :
    (n-k)*(2*n-(n-k)) - n^2 = -k^2 := by ring

theorem lost_factors (k : Int) : (k+1)^2 - k^2 = (2*k+1) := by ring

variable {K : Type*} [Field K]
theorem two_gaussians (x y b : K) :
    b*((x+y)^2 - (x-y)^2) = 4*b*x*y := by ring

theorem center (p m n g b : K) :
    n*g*p + b*p^2 = n*(g+2*b*m)*p + b*(p-n*m)^2 - n^2*b*m^2 := by ring

end Cascade
