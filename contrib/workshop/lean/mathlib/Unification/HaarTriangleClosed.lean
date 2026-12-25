-- SPDX-License-Identifier: Apache-2.0
import Unification.HaarTriangle
import Unification.OmegaNetworks.Closed

/-! # Rank exponent of the independent prime-block triangle

The wiring is specified by measured. No claim about its emergence is needed.
-/
namespace Unification.HaarTriangle

theorem measured_omega_closed : measuredOmega measured = (9 : ℝ) / 4 :=
  (measured_eq measured measured_triangle).trans OmegaNetworks.separatedOmega_real

#print axioms measured_omega_closed
end Unification.HaarTriangle
