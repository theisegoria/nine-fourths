# Nine Fourths contributions

[Ongoing review](https://github.com/theisegoria/nine-fourths/pull/1) · [Upstream Workshop](https://github.com/todd866/workshop/tree/12ee25dc0340120aedd90e29d6cfc455306bcca3) · [Nine Fourths research questions](https://github.com/todd866/nine-fourths/issues)

This collection brings the public research branches together for review. The source files listed in the provenance table match their original commits unless a later change is noted. This index and the replay script belong to this fork. For integration, copy the selected files under `checks/`, `docs/` or `lean/` into a clean Workshop checkout at the indicated revision, preserving relative paths. The Workshop maintainer decides which contributions to include.

## Can identical turbulence measurements hide different computational costs?

**Yes, for the cost of predicting the measured time derivative from one snapshot.** Each ensemble gets its own real arithmetic circuit. Multiplications of two computed scalars count. Affine operations are free. A common measured state always gives the same Galerkin evaluation. Its true evolution can depend on unobserved modes.

| Start here | What agrees | Product cost and scope |
|---|---|---|
| [Pressure and modal curvature](docs/PRESSURE_CURVATURE.md) · [Fourier check](checks/verify_pressure_curvature.py) · [gate check](checks/verify_pressure_cost.py) | Measured velocity and pressure, energy and its first two derivatives at **every** Fourier mode | Zero versus **m³+1** exactly, and more than 0.97m³ on the hard law at 10% relative RMS. K = 448m for odd m ≥ 3. Prepared smooth unforced data at one instant. |
| [Arbitrarily small error](docs/PRESSURE_DEGENERATION.md) · [check](checks/verify_pressure_degeneration.py) | Same data as the first row | For each fixed m, m³ multiplications approach zero error without attaining it. Coefficients become unbounded. |
| [Homogeneous example](docs/HOMOGENEOUS_FLUX.md) · [check](checks/verify_homogeneous_flux.py) | Uniformly random origin, measured velocity and pressure, all mode energies and their first derivatives | Zero versus order K³ at fixed positive tolerance below one, asymptotically. This uses a high-gain linear readout. The complex velocity–acceleration cross-spectrum distinguishes the laws. |

These three written arguments have executable finite checks. The Lean modules linked below establish specified algebraic steps. A numerical pass does not verify a PDE proof. The initial examples impose a cutoff and viscosity and do not establish stationary turbulence, emergence of physical space, or a universal computing exponent.

**Provenance.** Ben chose the comparison question and directed the independent investigation. Codex and parallel AI agents drafted the mathematics, implementations and checks. The construction builds on the linked work in Ian’s Workshop, in particular its symmetric Fourier vertex and exact all-input comparison. Independent mathematical review is requested. No authorship, acceptance or integration decision is implied.


### What changes at finite accuracy

[White-input trace approximation](docs/GAUSSIAN_TRACE.md) characterizes the exponent by a finite-list optimization. Its numerical value remains open here. [Persistent gains](docs/PERSISTENT_GAIN.md) gives the corresponding optimal time exponents with known resets. [Six-channel noise](docs/RECORD_GAIN.md) measures the effect of gain errors before unpacking. [Modal rank and grid locality](docs/MATRIX_GRAPH.md) separates the price of a scalar test from the distance needed for the whole update.

These four notes and four checks extend the [185-file review baseline](https://github.com/theisegoria/nine-fourths/commit/fe297c36c76b521a606c6f9dba292904a6d61cfd). Codex reconstructed them from earlier research records and reran the checks. The table below records the earlier handoffs. The new arguments await independent mathematical review. No new Lean verification is claimed.

### What extra measurements buy

**One output can still cost order K³.** Two homogeneous laws agree on all joint velocity moments through any order fixed before increasing K. Both have the same measured snapshot and a common instantaneous unit outward flux over a growing range. [The one-coefficient proof](docs/CROSS_SPECTRUM.md) prices the linear readings a scalar circuit must inspect. [The pressure calculation](docs/PRESSURE_READINGS.md) shows that a well-chosen exterior pressure coefficient can reduce average cost to a constant, while even all exterior coefficients leave a cubic worst-case cost. A separate variant preserves the cubic average cost when all pressure inside the cutoff is available. The encoding needs accurate data and high gain.

[Parity and Fourier check](checks/verify_cross_spectrum.py) · [Projection bound and pressure probes](checks/verify_pressure_readings.py) · [Exact stress witness](docs/PRESSURE_WITNESS.md) · [Rational check](checks/verify_pressure_witness.py)


* [Invariant histories](docs/INVARIANT_HISTORY.md) and [the check](checks/verify_invariant_history.py) give the exact error at every product budget. All samples lie on one translation orbit. Every translation-invariant statistic of the trajectory agrees while smooth solutions exist. A fixed spatial origin is essential. Averaging over the origin gives identical laws and an irreducible error.
* [Three markers](docs/FINITE_ORDER.md) match closed correlations through any specified finite order. [The first failure and exact depth](docs/MARKER_DEPTH.md) separate the distribution of a statistic from its mean. See the [residue tests](checks/verify_finite_order.py) and [independent phase check](checks/verify_marker_depth.py).
* [Shell sums](docs/SHELL_SPREAD.md) can hide a cubic gap under spatial homogeneity. Knowing the complete per-wave covariance fixes the optimal errors with arbitrary scalar features and a linear output map when the target is determined by the measurement. [The check](checks/verify_shell_spread.py) covers two shell widths.
* [Exact acceleration control](docs/HIDDEN_STRESS.md) and [the sharp energy bound](docs/POSITIVE_STRESS.md) price the hidden initial data. Any mean-free transverse change is possible beyond twice the observed cutoff. The least squared norm over all bandwidths equals a positive stress minimum. A bandwidth of order K/δ suffices for relative excess δ and is necessary for some targets. [Packet test](checks/verify_hidden_stress.py) · [energy test](checks/verify_positive_stress.py)

### Other tests of the comparison

[Equal velocity snapshots, all mode energies and their rates of change](docs/MATCHED_FLUX.md) can hide a difference between zero and exactly m²(2m−1) multiplications for the true initial update. Here m = ⌊K/100⌋. The gap remains cubic at 10% relative RMS. The two smooth initial ensembles have a common viscosity, unit dissipation and a unit outward flux over a growing interval of cuts. They give a one-time test. See the [finite optimization certificate](../../lean/core/MatchedFlux.lean) and [both Fourier checks](checks/verify_matched_flux.py).

[The entire resolved snapshot](docs/HIDDEN_UPDATE.md) can have exactly the same law for two ensembles of smooth Euler solutions. In one ensemble it takes **14 real multiplications** to predict its time derivative at 10% RMS error. In the other it takes order K³ at Fourier cutoff K. Without knowing the ensemble, even unlimited computation on these snapshots leaves at least 68% RMS error. A second observation on the same path changes the answer. See the [finite certificate](../../lean/core/HiddenUpdate.lean) and the [exact checks](checks/verify_hidden_update.py).

The target is the true filtered acceleration. Evaluating the Galerkin term on identically distributed inputs would necessarily have equal cost. [A second construction](docs/STATIONARY_FILTER.md) holds fixed the laws of simultaneous increment pairs at both resolutions separately. The cheaper ensemble reverses when the order of convection and filtering changes. See the [finite comparison](../../lean/core/FilterReversal.lean) and [the earlier shear](docs/STATIONARY_SHEAR.md).

Both results assume free affine operations and use stationary smooth shears with zero mean flux. [A transient example](docs/HAAR_GAP.md) has strictly positive initial mean flux on a range of cuts. [Its time-dependent counterpart](docs/EVOLVING_COST.md) and [lagged observations](docs/LAG_DETECTION.md) explain why bounds proved at the initial instant need additional work at positive times.

[An explicit pair of ensembles](docs/CUBIC_GAP.md) gives a bounded versus cubic number of real multiplications at 10% relative RMS error for a projected velocity update. The laws agree on every two-increment distribution from one common point and separately on the complete modal-work distribution. The inputs are special initial data. The model allows free linear operations and fixes a narrow tolerance window. This is a separation in a particular arithmetic model.

- [The six-coordinate calculation](docs/TRANSFER_COUPLING.md) gives the signed perturbation. [The observation rule](docs/INCREMENT_BUDGET.md) shows how freely placed segments recover the loss curve for fixed output directions.
- [A two-time test](docs/TIME_INCREMENT.md) distinguishes the evolving ensembles using the mean square of a single space-time difference. A time series at one point can miss the difference entirely.
- [A one-octave example](docs/FOUR_FIFTHS_RECORD.md) gives a second test under translation ergodicity. The full-field flux is carried outside the tested octave.

[The translation construction](docs/TRANSLATION_ORBITS.md) lifts every measured field to a steady pressureless Euler solution. [An exact cost calculation](docs/ORBIT_COST.md) gives a linear predictor versus exactly ⌈0.99D⌉+2 products at 10% RMS on a common full-density distribution, with [finite algebra in Lean](../../lean/core/OrbitCost.lean). [The rigidity calculation](docs/STATIONARY_RIGIDITY.md) and [subgrid bounds](docs/SUBGRID_MARGIN.md) test the price of unresolved fields. [Joint observations at two resolutions](docs/MIXED_RESOLUTION.md) break an earlier match.

[Mesh depth](docs/MESH_DEPTH.md), [local gates](docs/MESH_GATES.md), [channel incidence](docs/CHANNEL_INCIDENCE.md) and [a tree calculation](docs/CUBIC_TREE.md) distinguish locality assumptions from the cost of unrestricted real products.

## Matrix geometry and turbulent records

[The one-field product](docs/SELF_UPDATE_FLUX.md) and [a trace across one spectral cut](docs/TRACE_FLUX.md) test scaled encodings. [The noise calculation](docs/RECORD_RIGIDITY.md) characterizes optimal probe subspaces. [The mesh schedule](docs/CALIBRATED_MESH.md) shows what changes when a gain error is redrawn during a computation.

[What a single helical wave can carry](docs/HELICAL_WAVES.md) gives a linear bound on matrix side in a restricted model of the symmetric Fourier vertex. A logarithmic side exponent of one in Reynolds number requires more freedom than this model permits. This restriction differs from the unrestricted linear maps in the [resolved-side result](https://github.com/todd866/workshop/blob/c4ad9373bdb1327c58a66171130edf0e0bcc768e/docs/RESOLVED_SIDE.md).

13 core modules on the matrix and fluid comparison are in [lean/core](../../lean/core) so the unchanged verifier can check them. Start with [RecordBridge](../../lean/core/RecordBridge.lean). The finite statement assumes a unit price, a rank floor and a three-dimensional ball bound. The external rank exponent, fluid model, incidence geometry and physical interpretations are separate. [RecordNoise](../../lean/core/RecordNoise.lean) gives a separate finite calibration certificate for local readings. [IncrementGap](../../lean/core/IncrementGap.lean), [MirrorBudget](../../lean/core/MirrorBudget.lean) and [RecordSeparator](../../lean/core/RecordSeparator.lean) check finite algebra under the assumptions of the notes. The [handoff](https://github.com/todd866/workshop/issues/13) records the current validation status.

## Where to start

- **[Haar collapse and the triangle](https://github.com/todd866/nine-fourths/issues/415)** — [Recovering the wires](docs/TRIANGLE_NEIGHBORHOODS.md) and [three ordinary matrix ranks](docs/TRIANGLE_PROJECTION_RANK.md) give exact criteria for active character lists. [Near equality](docs/TRIANGLE_NEAR_EQUALITY.md) gives quantitative edit bounds when the support size is also controlled. [Testing entries](docs/TRIANGLE_ENTRY_TESTS.md) counts the queries needed for a different model with unit edge observations. Neither result explains why a physical system would choose those lists.
- **[Fluid inversion](https://github.com/todd866/nine-fourths/issues/202)** — [Jacobian ranks](docs/FIELD_JACOBIAN.md), [spherical recovery](docs/SPHERE_OBSERVATION.md) and [torus observations](docs/TORUS_OBSERVATION.md) distinguish exact inversion from stability in noise. Compare the [three-evaluation lower bound](docs/SPHERE_TWO_PROBES.md) and [matching fixed probes](docs/SPHERE_POLAR_PAIR.md), including [adaptive strategies](docs/SPHERE_ADAPTIVE.md), [local switching](docs/SPHERE_LOCAL_SWITCH.md) and [arbitrary switching](docs/SPHERE_SIGN_PACKETS.md).
- **Prime records** — [Different resolutions](docs/MIXED_RESOLUTION_JOINS.md) and [fixed sampling steps](docs/SAMPLED_PRIME_JOINS.md) give examples where the convention at a boundary or the interval between samples changes the answer.
- **[Exchange geometry](https://github.com/todd866/nine-fourths/issues/414)** — [Prime link counts](docs/PRIME_LINK_COUNTS.md) characterize the Gaussian limit for a linear readout. [Shared clocks](docs/PAIR_LINK_COUNTS.md) introduce a four-cycle test. [A two-hub example](docs/HUB_LINK_COUNTS.md) fits a metric exactly with a non-Gaussian law. [Triangle and star](docs/CLOCK_CYCLES.md) have different leading errors for a shared set of weak clocks.
- **Circuit costs** — [Regular base points](docs/RATIONAL_PRODUCT_FORM.md) explain why one shared product per charged rational gate suffices and where pointwise equality can mislead. [BFSS matrix mechanics](docs/BFSS_REGULAR_BASE.md) yields a half-size matrix product in two blocks, including a real Hermitian encoding.
- **Horizon tests** — [Sharp conservation bounds](docs/NULL_WASTE.md#what-exact-conservation-adds-on-a-periodic-flat-domain) quantify how the field error can grow on a flat spatial torus.

## Source snapshots

The last column links to the handoff with verification details. Each source snapshot is linked at its actual path. The 14 standalone Lean modules use the fork’s core path. Counts exclude generated statistics, this index and the replay script.

| Subject | Files | Original commit | Handoff |
|---|---:|---|---|
| Which fold counts preserve the triangle? | 3 | [9d92f57d](https://github.com/theisegoria/nine-fourths/tree/9d92f57d5878e497fb6fb50cc0de87ce95358362/contrib/workshop) | [#4](https://github.com/todd866/workshop/issues/4) |
| How long must a finite observation last? | 4 | [3fc05157](https://github.com/theisegoria/nine-fourths/tree/3fc0515776f204c0357d962af4235fc2ca6c41b3/contrib/workshop) | [#5](https://github.com/todd866/workshop/issues/5) |
| Haar triangle, sample counts and accuracy | 7 | [28800149](https://github.com/theisegoria/nine-fourths/tree/28800149e386b5ba75f4b9b79de4e0f769831941/contrib/workshop) | [#1](https://github.com/todd866/workshop/issues/1) |
| Tests for horizon waste | 5 | [ceb6065f](https://github.com/theisegoria/nine-fourths/tree/ceb6065fa6c06c68aceac5cd8e43eaf63e7e78be/contrib/workshop) | [#10](https://github.com/todd866/workshop/issues/10) |
| Overlapping modes, unequal windows and sampled clocks | 6 | [eb6b426f](https://github.com/theisegoria/nine-fourths/tree/eb6b426f4564356b94e2fb77a6117c968c61234d/contrib/workshop) | [#1](https://github.com/todd866/workshop/issues/1) |
| When does pinching attain the entropy bound? | 2 | [29a52823](https://github.com/theisegoria/nine-fourths/tree/29a52823bc23b07cc72ef8cf262e9818b113793c/contrib/workshop) | [#3](https://github.com/todd866/workshop/issues/3) |
| Gaussian link counts from prime oscillators | 8 | [2022fe5b](https://github.com/theisegoria/nine-fourths/tree/2022fe5b0cb6a463a7c5769d050513ba1c871873/contrib/workshop) | [#11](https://github.com/todd866/workshop/issues/11) |
| What survives equality almost everywhere? | 1 | [91bd4306](https://github.com/theisegoria/nine-fourths/tree/91bd4306f0cd2654d82d6ebe343049741cf12c46/contrib/workshop) | [#6](https://github.com/todd866/workshop/issues/6) |
| Small torus images and fibres | 2 | [9f7180b3](https://github.com/theisegoria/nine-fourths/tree/9f7180b36cb8720dc644944da676cbbc83a49f32/contrib/workshop) | [#9](https://github.com/todd866/workshop/issues/9) |
| Preserving updates versus matching cardinality | 2 | [77ec891c](https://github.com/theisegoria/nine-fourths/tree/77ec891c368cce46324a995bef61acefe51a00a9/contrib/workshop) | [#1](https://github.com/todd866/workshop/issues/1) |
| Triangle wiring and exact entry tests | 10 | [eb82a2c7](https://github.com/theisegoria/nine-fourths/tree/eb82a2c7a662c0a5a37f9e05dc580f530e2b5f29/contrib/workshop) | [#7](https://github.com/todd866/workshop/issues/7) |
| Stability of matched phases | 2 | [40bb8334](https://github.com/theisegoria/nine-fourths/tree/40bb833400689975d6ebd32b1b3a419f0a2d53cc/contrib/workshop) | [#8](https://github.com/todd866/workshop/issues/8) |
| Euler–Zeitlin inversion, observations and noise | 37 | [3f5dc804](https://github.com/theisegoria/nine-fourths/tree/3f5dc804740cc8259a5a2499eba913fd3560e2b2/contrib/workshop) | [#2](https://github.com/todd866/workshop/issues/2) |
| Rational circuits and quadratic extraction | 4 | [86a88298](https://github.com/theisegoria/nine-fourths/tree/86a882982f0cf47b06e5aa3c3eb51b240074019f/contrib/workshop) | [#12](https://github.com/todd866/workshop/issues/12) |
| Matrix geometry and turbulence measurements | 78 | [427683b6](https://github.com/theisegoria/nine-fourths/tree/427683b60d8683b5bc4c7230767a55a540a3a03e/contrib/workshop) | [#13](https://github.com/todd866/workshop/issues/13) |
| Finite matrix–cutoff certificates | 13 | [044cd6d1](https://github.com/theisegoria/nine-fourths/tree/044cd6d1bffa1399103b4a9d8b751a89c5bbfe94/lean/core) | [#13](https://github.com/todd866/workshop/issues/13) |
| Shared product lists for rational traces | 1 | [fe5c22ab](https://github.com/theisegoria/nine-fourths/tree/fe5c22ab4503a80dc3444071a24b13793430dac0/lean/core) | [#12](https://github.com/todd866/workshop/issues/12) |

## Verification

For the standalone Lean modules, run `export ELAN_TOOLCHAIN="$(cat lean/mathlib/lean-toolchain)"`, `bash lean/core/verify.sh` and `bash lean/core/audit/test.sh` from the fork root. The checks on these proofs are separate from the older Workshop overlay.

The helical and local switching scripts passed individually on [Workshop c4ad937](https://github.com/todd866/workshop/tree/c4ad9373bdb1327c58a66171130edf0e0bcc768e). The original 45 Python scripts passed against [Workshop 12ee25d](https://github.com/todd866/workshop/tree/12ee25dc0340120aedd90e29d6cfc455306bcca3) with Python 3.12.16, SymPy 1.14.0 and NumPy 2.3.5. The Workshop scoreboard passed. The C++17 cycle counter returned 5,584,272,800 at size 16. Exact checks and floating-point examples are labeled separately in the notes.

### Run from this Nine Fourths checkout

The [replay script](replay.py) needs no network or writes to the checkout. With Python 3.12, run the first command for ten standard-library scripts. Use `--bridge` for the 44 matrix and turbulence scripts alone. The full replay runs 90 Python scripts and the C++ counter. The full run additionally needs NumPy, SymPy, z3-solver and a C++17 compiler named `c++`. It uses a temporary directory for its binary, checks the pinned Jacobian helper and compares the output with the recorded table. An error stops the run.

```sh
python3 -B contrib/workshop/replay.py
python3 -B contrib/workshop/replay.py --bridge
python3 -B contrib/workshop/replay.py --full
```

The full replay used `numpy==2.3.5 sympy==1.14.0 z3-solver==4.13.4.0` installed in the active Python environment. The script runs an explicit list of the contribution checks. It leaves the original project tests, the Workshop scoreboard and Lean builds to their own entry points.

### Run individual checks in Workshop

From the Workshop root, with the files in place, run each desired script as `python3 -B checks/<filename>.py`. Keep Python assertions enabled. A short selection follows.

```sh
python3 -B tools/scoreboard.py
python3 -B checks/verify_triangle_neighborhoods.py
python3 -B checks/verify_triangle_projection_rank.py
python3 -B checks/verify_triangle_entry_tests.py
python3 -B checks/verify_triangle_near_equality.py
python3 -B checks/verify_mixed_resolution_joins.py
python3 -B checks/verify_sampled_prime_joins.py
OPENBLAS_NUM_THREADS=1 python3 -B checks/verify_sphere_observation.py --unitary
python3 -B checks/verify_sphere_two_probes.py
OPENBLAS_NUM_THREADS=1 python3 -B checks/verify_sphere_weighted_pair.py
OPENBLAS_NUM_THREADS=1 python3 -B checks/verify_sphere_polar.py
python3 -B checks/verify_sphere_adaptive.py
python3 -B checks/verify_sphere_signs.py
python3 -B checks/verify_rational_product_form.py
python3 -B checks/verify_bfss_regular_base.py
python3 -B checks/verify_prime_link_counts.py
python3 -B checks/verify_pair_link_counts.py
python3 -B checks/verify_hub_link_counts.py
python3 -B checks/verify_clock_cycles.py
python3 -B checks/verify_waste_conservation.py
```

The replay also used `--iterate` for `verify_torus_sum.py`, `--optimal` for `verify_fold_weights.py` and `--families` for `verify_torus_four_fibre.py` with z3-solver 4.13.4.0. See [the torus note](docs/TORUS_OBSERVATION.md) for the C++ command.

**Lean compatibility.** For the earlier Workshop Lean contributions use [the checked base dd89ff7](https://github.com/todd866/workshop/tree/dd89ff7b1537c5123b92a3b954649188736da953) and the individual handoffs. In particular, `checks/PinchEquality.lean` calls `branchGram` and `branchMatrix`, which [the newer Kraus API](https://github.com/todd866/workshop/blob/12ee25dc0340120aedd90e29d6cfc455306bcca3/lean/mathlib/Unification/RegistrationHeat/QuantumBound.lean#L178-L343) replaced. `SlotUpdates.lean` also predates a change to `ThreeSlots`. The external-core checks have a separate pin. CI on the fork runs the fork’s own workflow and cannot certify the Workshop overlay.

The earlier Workshop Lean files are separate targeted contributions. Their original build, kernel and axiom checks are documented in the handoffs. This collection does not imply a new combined Lean build. In particular, `checks/RecordSlices.lean` and `checks/NullWaste.lean` import the [three-file core](https://github.com/todd866/dimensional-unification/tree/1fef1424a502c1cf667b154dde56a313e6859d15). The other Lean checks use their respective Workshop projects. Some links inside notes assume the files have been placed in Workshop.

Previously merged into Nine Fourths were [the Pagliantini reading note](https://github.com/todd866/nine-fourths/pull/204) and [the bracket centraliser certificate](https://github.com/todd866/nine-fourths/pull/205).
