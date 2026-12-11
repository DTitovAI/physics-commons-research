import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace PlanarSite

/-- The edge and face inequalities for the planar minor imply the stated cut bound. -/
theorem planarCut (a x y z deficit hubs inner cross : ℝ)
    (partition : a = y + z)
    (degreeSum : 7*a - deficit ≤ 2*inner + cross)
    (minorEdges : inner + cross ≤ 3*a + x + 4*hubs)
    (faceLengths : inner ≤ 3*a - y + 3*hubs)
    (interiorDegree : 7*z - deficit ≤ 3*z + 3*(z+y)) :
    5*a/4 - 5*deficit/4 - 7*hubs ≤ x := by
  linarith

/-- A constraint on the number of triangles through a site gives expansion. -/
theorem triangleExpansion (s b t u q : ℝ)
    (u_nonneg : 0 ≤ u) (edgeSum : 7*s ≤ 4*s + 2*b + t + u/2)
    (incidences : 3*t + 2*u ≤ q*s) :
    3*s/2 - q*s/6 ≤ b := by
  linarith

/-- A linearly sparse set of escaping components is sufficient for expansion above one. -/
theorem sparseEscape (a x d k κ K : ℝ)
    (cut : 5*a/4 - 5*d/4 - 7*k ≤ x) (escape : k ≤ κ*a + K) :
    (5/4 - 7*κ)*a - (5*d/4+7*K) ≤ x := by
  linarith

/-- Determinant of the two-type mean matrix, with the identity subtracted as in det(I-M). -/
theorem octahedronDet (p : ℝ) :
    (1-(4*p*(1-p)-p*(1-p)^3))*(1-2*p^2) - 2*p^2*(4*p*(1-p)) =
      1-4*p+2*p^2+p*(1-p)^3*(1-2*p^2) := by ring

end PlanarSite
