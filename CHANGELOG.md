# Changelog

All notable user-facing changes to this project are documented in this file.
Fragments for the next release live in `newsfragments/`.

<!-- towncrier release notes start -->

## 0.3.0 (2026-12-23)

### Added

- `lammpc_energy`, `lammpc_energy_forces` and `lammpc_energy_gradient` evaluate
  plain arrays with the default configuration that `lammpc_configure` or
  `lammpc_set_params` installs, and `lammpc_finalize` releases it. The three calls
  always failed before, `lammpc_set_params` always returned -1, and
  `lammpc_configure` only validated its message.

### Fixed

- A NaN or infinite position or cell entry in a `ForceInput` reports "positions
  must be finite" or "cell entries must be finite" again, not "invalid ForceInput
  geometry".
- A session keeps its live LAMMPS instance when a new geometry is refused. NaN and
  infinite masses, positions, velocities, energies, forces and stresses fail with
  a message that names them, and a constrained-MD step that produces one is rolled
  back. A hard-boundary callback that throws or returns such values fails the step
  with the state from before it.
- A session without a cell evaluates a geometry that lies outside the box built
  around its first geometry. The call failed with "positions are outside the
  session box".
- Every `PotentialResult` with forces carries `forcesValid = true` and
  `forceEvalCount = 1`, the defaults of the schema. The writer had zeroed both, so
  a message with forces said that they were not valid.
- The vendored Cap'n Proto C generator reads a `Bool` whose schema default is true
  from its bit. Before, the generated reader returned true for
  `PotentialResult.forcesValid`, `embedMdPropsSkipped`, and seven more fields
  whatever the message said.

## 0.2.2 (2026-12-17)

### Build System

* Switched the Cap'n Proto schema wrap from `potentials-schema` to `rgconf` v0.4.0.

## 0.2.1 (2026-12-08)

### Added

* CITATION.cff, codemeta.json, and .zenodo.json, so that citation tools and
  archives can read the author, version, license, and release date of lammpc.

### Documentation

* Added Org-mode Sphinx documentation build, `robots.txt`, and `llms.txt` SEO assets.
* SHA-pinned GitHub Actions workflows and added supply-chain pin verification.

## 0.2.0 (2026-11-22)

### Added

* Constrained-MD sessions can now replace and project an initial velocity state
  while restarting the deterministic Langevin stream, and expose the per-atom
  masses selected by the configured LAMMPS type map.
* Constrained MD accepts zero friction and integrates that choice as projected
  velocity Verlet. A zero-step call leaves an initialized session unchanged.

### Fixed

* Feature discovery lists lammpc_session_md_set_velocities and
  lammpc_session_masses.
* The hard-boundary callback now runs once after each completed constrained-MD
  step; rejected steps restore force bookkeeping and reflected steps are
  re-projected and force-re-evaluated, with failed step evaluations rolling back
  the pre-step state and RNG transactionally. Rejected Langevin proposals retain
  their consumed random draws so retries use fresh noise. Reflected, rejected,
  and invalid-callback LAMMPS integration steps all refresh forces, energy, and
  virial data at the resulting configuration. Callback state is owned by each
  session and fix instance, so independent sessions can set, clear, and destroy
  callbacks concurrently.

## 0.1.0 (2026-11-20)

### Added

* A stable C ABI with stub and embedded LAMMPS implementations.
* Persistent sessions for Cap'n Proto configuration and force evaluation.
* Projected BAOAB dynamics with Cartesian and mass weighted planes.
* Unconstrained NVE session dynamics through LAMMPS `fix nve`.
* Host hard boundary callbacks for direct integration and projected dynamics.
* Runtime capability and feature discovery.

### Fixed

* Periodic positions several cells away are folded with the full restricted
  triclinic lattice during session creation and NVE position updates.
* Hard boundary rejection restores complete accepted state while retaining
  consumed Langevin random draws.
* Hard boundary reflection refreshes forces at the reflected position.
* Independent session callbacks no longer share callback state.

### Documentation

* Added getting started, task, design, and C API reference pages.
* Added warning clean Doxygen and link checks to CI.
