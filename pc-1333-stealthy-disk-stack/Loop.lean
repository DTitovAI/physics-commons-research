import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/- Auxiliary identities used in the exact TE transfer and defect calculation. -/
namespace DiskStack
theorem bracket (h s c : ℝ) :
    h*(c*s^2)-c*(h*(s^2-1))=h*c := by ring

theorem grazing (s d f : ℝ) :
    (1-d*f)*(1-s^2-d*f*s^2)=1-s^2-d*f+(d*f)^2*s^2 := by ring

theorem ellipse (x y z w : ℝ) (h : x*w-y*z=1) :
    (x-1)*(w-1)-y*z=2-(x+w) := by nlinarith

theorem flux (x y z w : ℝ) (h : x*w-y*z=1) :
    (x+w)^2+(y-z)^2=x^2+y^2+z^2+w^2+2 := by nlinarith

theorem conservation (x y z w : ℝ) (h : x*w-y*z=1) :
    (x+w)^2+(y-z)^2-((x-w)^2+(y+z)^2)=4 := by nlinarith
end DiskStack
