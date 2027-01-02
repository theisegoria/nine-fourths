# SPDX-License-Identifier: MIT
"""Replay the contributor collection from this checkout. See README.md for scope."""
import argparse
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile


HERE = Path(__file__).resolve().parent
CHECKS = HERE / "checks"
BASE_CHECKS = HERE.parents[1] / "checks"

# Explicit lists keep unreviewed local files out of the execution set.
QUICK = (
    "verify_helical_waves.py",
    "verify_haar_frequencies.py",
    "verify_triangle_neighborhoods.py",
    "verify_triangle_projection_rank.py",
    "verify_triangle_entry_tests.py",
    "verify_mixed_resolution_joins.py",
    "verify_sampled_prime_joins.py",
    "verify_prime_link_counts.py",
    "verify_sphere_two_probes.py",
    "verify_waste_conservation.py",
)
BRIDGE_EXTRA = (
    "verify_calibrated_mesh.py",
    "verify_channel_incidence.py",
    "verify_cross_spectrum.py",
    "verify_cubic_gap.py",
    "verify_cubic_tree.py",
    "verify_evolving_cost.py",
    "verify_finite_order.py",
    "verify_four_fifths_record.py",
    "verify_gaussian_trace.py",
    "verify_haar_gap.py",
    "verify_hidden_stress.py",
    "verify_hidden_update.py",
    "verify_homogeneous_flux.py",
    "verify_increment_budget.py",
    "verify_invariant_history.py",
    "verify_lag_detection.py",
    "verify_lag_series.py",
    "verify_marker_depth.py",
    "verify_matched_flux.py",
    "verify_matrix_graph.py",
    "verify_mesh_depth.py",
    "verify_mesh_gates.py",
    "verify_mixed_resolution.py",
    "verify_orbit_cost.py",
    "verify_persistent_gain.py",
    "verify_positive_stress.py",
    "verify_pressure_cost.py",
    "verify_pressure_curvature.py",
    "verify_pressure_degeneration.py",
    "verify_pressure_readings.py",
    "verify_pressure_witness.py",
    "verify_record_gain.py",
    "verify_record_rigidity.py",
    "verify_self_update_flux.py",
    "verify_shell_spread.py",
    "verify_stationary_filter.py",
    "verify_stationary_rigidity.py",
    "verify_stationary_shear.py",
    "verify_subgrid_margin.py",
    "verify_time_increment.py",
    "verify_trace_flux.py",
    "verify_transfer_coupling.py",
    "verify_translation_orbits.py",
)
BRIDGE = ("verify_helical_waves.py",) + BRIDGE_EXTRA
ADDITIONAL = (
    "recover_sphere.py",
    "sphere_error_bound.py",
    "verify_bfss_regular_base.py",
    "verify_clock_cycles.py",
    "verify_field_jacobian.py",
    "verify_fold_triangle.py",
    "verify_fold_weights.py",
    "verify_fold_window.py",
    "verify_haar_accuracy.py",
    "verify_haar_samples.py",
    "verify_hub_link_counts.py",
    "verify_null_waste.py",
    "verify_pair_link_counts.py",
    "verify_pinch_equality.py",
    "verify_rational_product_form.py",
    "verify_ray_losses.py",
    "verify_record_overlap.py",
    "verify_slot_updates.py",
    "verify_small_torus.py",
    "verify_sphere_adaptive.py",
    "verify_sphere_conservation.py",
    "verify_sphere_history.py",
    "verify_sphere_inversion.py",
    "verify_sphere_local_switch.py",
    "verify_sphere_observation.py",
    "verify_sphere_polar.py",
    "verify_sphere_signs.py",
    "verify_sphere_weighted_pair.py",
    "verify_torus_diagonal.py",
    "verify_torus_dominance.py",
    "verify_torus_four_fibre.py",
    "verify_torus_multiplicity.py",
    "verify_torus_observation.py",
    "verify_torus_sum.py",
    "verify_triangle_near_equality.py",
    "verify_triangle_phases.py",
    "verify_triangle_stability.py",
)
OPTIONS = {
    "verify_four_fifths_record.py": ["--large"],
    "verify_fold_weights.py": ["--optimal"],
    "verify_sphere_observation.py": ["--unitary"],
    "verify_torus_four_fibre.py": ["--families"],
    "verify_torus_sum.py": ["--iterate"],
}


def check_full_inputs():
    from importlib.util import find_spec

    for package in ("numpy", "sympy", "z3"):
        if find_spec(package) is None:
            raise SystemExit(f"Missing {package}. See README.md for the replay environment.")
    if not shutil.which("c++"):
        raise SystemExit("The full replay needs a C++17 compiler named c++.")
    helper = BASE_CHECKS / "verify_one_evaluation_rank.py"
    expected = "4475af84bd71590926fd71ea9204ca548cfe6f877660de2325243140db3573d2"
    if not helper.is_file() or hashlib.sha256(helper.read_bytes()).hexdigest() != expected:
        raise SystemExit(f"Missing or changed Jacobian helper at {helper}")


def run_script(name):
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1")
    if name == "verify_field_jacobian.py":
        env["PYTHONPATH"] = os.pathsep.join(filter(None, [str(BASE_CHECKS), env.get("PYTHONPATH")]))
    command = [sys.executable, "-B", str(CHECKS / name), *OPTIONS.get(name, [])]
    print("+", name, *command[3:], flush=True)
    table = name == "verify_field_jacobian.py"
    result = subprocess.run(command, cwd=HERE, env=env, check=True,
                            stdout=subprocess.PIPE if table else None, text=True)
    if table:
        print(result.stdout, end="", flush=True)
        expected = (CHECKS / "field_jacobian.txt").read_text(encoding="utf-8")
        if result.stdout != expected:
            raise SystemExit("Jacobian table differs from field_jacobian.txt")


def run_counter():
    print("+ torus_cycle_count.cpp", flush=True)
    with tempfile.TemporaryDirectory() as tmp:
        binary = Path(tmp) / "count"
        subprocess.run(["c++", "-O3", "-std=c++17", CHECKS / "torus_cycle_count.cpp",
                        "-o", binary], check=True)
        subprocess.run([binary], check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--bridge", action="store_true",
                       help="run only the matrix and turbulence checks")
    group.add_argument("--full", action="store_true",
                        help="include all Python checks with extended flags and the C++ counter")
    args = parser.parse_args()
    if not __debug__ or os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0"):
        raise SystemExit("Run without -O and unset PYTHONOPTIMIZE so assertions execute.")
    names = BRIDGE if args.bridge else QUICK
    if args.full:
        check_full_inputs()
        names += ADDITIONAL + BRIDGE_EXTRA
    for name in names:
        run_script(name)
    if args.full:
        run_counter()
    print(f"Passed {len(names)} Python scripts" + (" and the C++ counter." if args.full else "."))
    print("Lean builds and mathematical proofs are outside this replay.")


if __name__ == "__main__":
    main()
