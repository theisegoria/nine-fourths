# Nine Fourths contributions

[Ongoing review](https://github.com/theisegoria/nine-fourths/pull/1) · [Upstream Workshop](https://github.com/todd866/workshop/tree/12ee25dc0340120aedd90e29d6cfc455306bcca3) · [Nine Fourths research questions](https://github.com/todd866/nine-fourths/issues)

This collection brings the public research branches together for review. Files come from their original commits without changes. For integration, copy the selected paths below this directory into a clean Workshop checkout, preserving their relative locations. The Workshop maintainer decides which contributions to include.

## Where to start

- **[Haar collapse and the triangle](https://github.com/todd866/nine-fourths/issues/415)** — [Recovering the wires](docs/TRIANGLE_NEIGHBORHOODS.md) gives an exact criterion for active character lists. [Testing entries](docs/TRIANGLE_ENTRY_TESTS.md) counts the queries needed for a different model with unit edge observations. Neither result explains why a physical system would choose those lists.
- **[Fluid inversion](https://github.com/todd866/nine-fourths/issues/202)** — [Jacobian ranks](docs/FIELD_JACOBIAN.md), [spherical recovery](docs/SPHERE_OBSERVATION.md) and [torus observations](docs/TORUS_OBSERVATION.md) distinguish exact inversion from stability in noise.
- **Prime records** — [Different resolutions](docs/MIXED_RESOLUTION_JOINS.md) and [fixed sampling steps](docs/SAMPLED_PRIME_JOINS.md) give examples where the convention at a boundary or the interval between samples changes the answer.

## Source snapshots

The last column links to the handoff with verification details. Each snapshot contains only its own topic under `contrib/workshop/`. Counts exclude this index.

| Subject | Files | Original commit | Handoff |
|---|---:|---|---|
| Which fold counts preserve the triangle? | 3 | [9d92f57d](https://github.com/theisegoria/nine-fourths/tree/9d92f57d5878e497fb6fb50cc0de87ce95358362/contrib/workshop) | [#4](https://github.com/todd866/workshop/issues/4) |
| How long must a finite observation last? | 4 | [3fc05157](https://github.com/theisegoria/nine-fourths/tree/3fc0515776f204c0357d962af4235fc2ca6c41b3/contrib/workshop) | [#5](https://github.com/todd866/workshop/issues/5) |
| Haar triangle, sample counts and accuracy | 7 | [28800149](https://github.com/theisegoria/nine-fourths/tree/28800149e386b5ba75f4b9b79de4e0f769831941/contrib/workshop) | [#1](https://github.com/todd866/workshop/issues/1) |
| Tests for horizon waste | 4 | [1520228f](https://github.com/theisegoria/nine-fourths/tree/1520228f14ce03d85b1565308e286cb652da0afc/contrib/workshop) | [#10](https://github.com/todd866/workshop/issues/10) |
| Overlapping modes, unequal windows and sampled clocks | 6 | [a1a52279](https://github.com/theisegoria/nine-fourths/tree/a1a522792f3e0724825b72435bd1d831a2803d0d/contrib/workshop) | [#1](https://github.com/todd866/workshop/issues/1) |
| When does pinching attain the entropy bound? | 2 | [29a52823](https://github.com/theisegoria/nine-fourths/tree/29a52823bc23b07cc72ef8cf262e9818b113793c/contrib/workshop) | [#3](https://github.com/todd866/workshop/issues/3) |
| What survives equality almost everywhere? | 1 | [91bd4306](https://github.com/theisegoria/nine-fourths/tree/91bd4306f0cd2654d82d6ebe343049741cf12c46/contrib/workshop) | [#6](https://github.com/todd866/workshop/issues/6) |
| Small torus images and fibres | 2 | [9f7180b3](https://github.com/theisegoria/nine-fourths/tree/9f7180b36cb8720dc644944da676cbbc83a49f32/contrib/workshop) | [#9](https://github.com/todd866/workshop/issues/9) |
| Preserving updates versus matching cardinality | 2 | [77ec891c](https://github.com/theisegoria/nine-fourths/tree/77ec891c368cce46324a995bef61acefe51a00a9/contrib/workshop) | [#1](https://github.com/todd866/workshop/issues/1) |
| Triangle wiring and exact entry tests | 6 | [4eca2a78](https://github.com/theisegoria/nine-fourths/tree/4eca2a7879fdd244574602857fdad15e80a947bc/contrib/workshop) | [#7](https://github.com/todd866/workshop/issues/7) |
| Stability of matched phases | 2 | [40bb8334](https://github.com/theisegoria/nine-fourths/tree/40bb833400689975d6ebd32b1b3a419f0a2d53cc/contrib/workshop) | [#8](https://github.com/todd866/workshop/issues/8) |
| Euler–Zeitlin inversion, observations and noise | 25 | [7deb3f8a](https://github.com/theisegoria/nine-fourths/tree/7deb3f8a617677e6398e90ae40825424649991dd/contrib/workshop) | [#2](https://github.com/todd866/workshop/issues/2) |

## Verification

All 31 Python scripts in this snapshot passed against [Workshop 12ee25d](https://github.com/todd866/workshop/tree/12ee25dc0340120aedd90e29d6cfc455306bcca3) with Python 3.12.16, SymPy 1.14.0 and NumPy 2.3.5. The Workshop scoreboard passed. The C++17 cycle counter returned 5,584,272,800 at size 16. Exact checks and floating-point examples are labeled separately in the notes.

From the Workshop root, with the files in place, run each desired script as `python3 -B checks/<filename>.py`. For example,

```sh
python3 -B tools/scoreboard.py
python3 -B checks/verify_triangle_neighborhoods.py
python3 -B checks/verify_triangle_entry_tests.py
python3 -B checks/verify_mixed_resolution_joins.py
python3 -B checks/verify_sampled_prime_joins.py
OPENBLAS_NUM_THREADS=1 python3 -B checks/verify_sphere_observation.py --unitary
```

The replay also used `--iterate` for `verify_torus_sum.py`, `--optimal` for `verify_fold_weights.py` and `--families` for `verify_torus_four_fibre.py` with z3-solver 4.13.4.0. See [the torus note](docs/TORUS_OBSERVATION.md) for the C++ command.

The Lean files are separate targeted contributions. Their original build, kernel and axiom checks are documented in the handoffs. This collection does not imply a new combined Lean build. In particular, `checks/RecordSlices.lean` and `checks/NullWaste.lean` import the [three-file core](https://github.com/todd866/dimensional-unification/tree/1fef1424a502c1cf667b154dde56a313e6859d15). The other Lean checks use their respective Workshop projects. Some links inside notes assume the files have been placed in Workshop.

Previously merged into Nine Fourths were [the Pagliantini reading note](https://github.com/todd866/nine-fourths/pull/204) and [the bracket centraliser certificate](https://github.com/todd866/nine-fourths/pull/205).
