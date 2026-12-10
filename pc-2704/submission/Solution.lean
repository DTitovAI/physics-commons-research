import Mathlib.Analysis.SpecificLimits.Basic
import Mathlib.Tactic.Linarith

/- Auxiliary formal checks for the written PC-2704 proof. -/
namespace PC2704

/-- Strict margins for physical truncation, coarsening, and the final buffer. -/
theorem chooseScales {d p eta : ℝ} (hd : 0 < d) (heta : 0 < eta)
    (hroom : eta < p - 2 * d) :
    ∃ a nu q b : ℝ, 0 < a ∧ a < 1 ∧ d + eta < a * (p - d) ∧
      d < nu ∧ nu < p - d ∧ 1 < q ∧ q * d < nu ∧ q * a < b ∧ b < 1 := by
  have hpd : 0 < p - d := by linarith
  have hcut : (d + eta) / (p - d) < 1 := (div_lt_iff₀ hpd).2 (by linarith)
  obtain ⟨a, ha0, ha1⟩ := exists_between hcut
  have ha : 0 < a := lt_trans (div_pos (add_pos hd heta) hpd) ha0
  have hwidth := (div_lt_iff₀ hpd).1 ha0
  have hgap : d < p - d := by linarith
  obtain ⟨nu, hn0, hn1⟩ := exists_between hgap
  have hratio : (1 : ℝ) < min (nu / d) (1 / a) := by
    apply lt_min
    · exact (lt_div_iff₀ hd).2 (by linarith)
    · exact (lt_div_iff₀ ha).2 (by linarith)
  obtain ⟨q, hq0, hq1⟩ := exists_between hratio
  have hqd := (lt_div_iff₀ hd).1 (lt_of_lt_of_le hq1 (min_le_left _ _))
  have hqa := (lt_div_iff₀ ha).1 (lt_of_lt_of_le hq1 (min_le_right _ _))
  obtain ⟨b, hb0, hb1⟩ := exists_between hqa
  exact ⟨a, nu, q, b, ha, ha1, hwidth, hn0, hn1, hq0, hqd, hb0, hb1⟩

/-- Parameters needed when integrating the physical-time commutator bound. -/
theorem filterParameters {d nu upper : ℝ} (hd : 0 < d) (hn : d < nu)
    (hu : nu < upper) : ∃ u sigma : ℝ, nu < u ∧ u < upper ∧
      (d + 1) / (u + 1) < sigma ∧ nu < sigma * u ∧ sigma < 1 := by
  obtain ⟨u, hnu, hupper⟩ := exists_between hu
  have hpos : 0 < u := lt_trans hd (lt_trans hn hnu)
  have hmax : max ((d + 1) / (u + 1)) (nu / u) < 1 := by
    apply max_lt
    · exact (div_lt_iff₀ (by linarith : 0 < u + 1)).2 (by linarith)
    · exact (div_lt_iff₀ hpos).2 (by linarith)
  obtain ⟨s, hlo, hhi⟩ := exists_between hmax
  exact ⟨u, s, hnu, hupper, lt_of_le_of_lt (le_max_left _ _) hlo,
    (div_lt_iff₀ hpos).1 (lt_of_le_of_lt (le_max_right _ _) hlo), hhi⟩

/-- Once min-max gives endpoint displacements, transferring the width costs 2e. -/
theorem widthTransfer {lo hi cutLo cutHi e : ℝ}
    (hlo : |lo - cutLo| ≤ e) (hhi : |hi - cutHi| ≤ e) :
    |(hi - lo) - (cutHi - cutLo)| ≤ 2 * e := by
  rcases abs_le.mp hlo with ⟨hlo1, hlo2⟩
  rcases abs_le.mp hhi with ⟨hhi1, hhi2⟩
  exact abs_le.mpr ⟨by linarith, by linarith⟩

/-- The coarse enlargement from the induction fits inside the physical buffer. -/
theorem blockBuffer {r m j : ℝ} (hm : 0 ≤ m) (hlarge : 24 * m ≤ r)
    (hblocks : 8 * m * j ≤ r) : r / 3 + 2 * m * (j + 1) ≤ r := by
  nlinarith

#print axioms chooseScales
#print axioms filterParameters
#print axioms widthTransfer
#print axioms blockBuffer

end PC2704
