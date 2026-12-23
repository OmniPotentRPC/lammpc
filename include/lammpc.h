#ifndef LAMMPC_H
#define LAMMPC_H

#include "lammpc_features.h"
#include "lammpc_boundary.h"

#include <stddef.h>

/**
 * @file lammpc.h
 * @brief Stable C ABI over LAMMPS as a dynlib (the lammpc shim).
 *
 * Matches the shared-library soversion and lammpc_abi_version(); bumps only on
 * incompatible signature changes. Conforms to the minimum potential ABI
 * profile (potentials-schema PROFILE.md): flat binary Cap'n Proto messages in
 * both directions, plain C calls in-process. The embed build uses direct
 * liblammps calls for atom arrays and pair evaluation. Setup still uses a
 * small command set for region/box/mass lines, formatted at `%.17g` for
 * floating values. Atom creation is a full-precision batched
 * `lammps_create_atoms` path with a hard atom-count consistency check.
 */
/** Numeric ABI generation used by this header and shared library. */
#define LAMMPC_ABI_VERSION 0

#ifdef __cplusplus
extern "C" {
#endif

/** @brief Result of one evaluation; layout fixed by the ABI profile. */
typedef struct LammpcResult {
  int ok;            /**< 1 success, 0 failure */
  double energy_h;   /**< total energy in Hartree */
  char message[512]; /**< status / error, NUL-terminated */
} LammpcResult;

/** @brief Opaque persistent evaluation session (one LAMMPS instance). */
typedef struct LammpcSession LammpcSession;

/** @brief Coordinate convention used by a constrained MD plane. */
typedef enum LammpcPlaneCoordinates {
  /** @brief q_i = sqrt(m_i) x_i; the supplied normal is Euclidean in q. */
  LAMMPC_PLANE_MASS_WEIGHTED = 0,
  /** @brief Cartesian point and normal with the mass metric applied by MD. */
  LAMMPC_PLANE_CARTESIAN = 1
} LammpcPlaneCoordinates;

/**
 * @brief Controls for lammpc's generic projected BAOAB stepper.
 *
 * Metal units are used: time_step_ps in ps, thermal_energy_ev in eV, and
 * friction_per_ps in ps^-1. A zero seed is valid and deterministic.
 * time_step_ps and thermal_energy_ev must be finite and positive.
 * friction_per_ps must be finite and non-negative. Zero friction selects
 * projected velocity Verlet on the configured plane: Langevin drag and the
 * random kick are omitted. Negative friction is rejected.
 */
typedef struct LammpcMdConfig {
  double time_step_ps;       /**< Finite positive time step in ps. */
  double thermal_energy_ev;  /**< Finite positive thermal energy in eV. */
  double friction_per_ps;    /**< Finite, non-negative friction in ps^-1. */
  unsigned long long seed;   /**< Deterministic RNG seed. Zero is valid. */
  LammpcPlaneCoordinates coordinates; /**< Plane coordinate convention. */
} LammpcMdConfig;

/** @brief Scalar accounting for the current constrained MD state. */
typedef struct LammpcMdObservation {
  /** Force along the positive unit normal in the selected coordinates. */
  double constraint_force;
  /** Force evaluations since md_initialize, including rejected/failed
   * attempts and reflected-state re-evaluations. */
  size_t force_evaluations;
  /** Successful md_step iterations; boundary-rejected iterations count. */
  size_t steps;
} LammpcMdObservation;

/**
 * @brief Unconstrained NVE observables in metal units.
 *
 * potential_energy_ev and kinetic_energy_ev are read from LAMMPS thermo
 * after the most recent NVE propagation.
 */
typedef struct LammpcNveObservation {
  double potential_energy_ev; /**< Potential energy in eV. */
  double kinetic_energy_ev;   /**< Kinetic energy in eV. */
} LammpcNveObservation;

/**
 * @brief Set the default configuration from flat `LammpsParams` bytes.
 *
 * The raw-array calls `lammpc_energy()`, `lammpc_energy_forces()` and
 * `lammpc_energy_gradient()` evaluate with the default configuration.
 * Sessions carry their own and never read it. A refused message leaves the
 * current default in place.
 *
 * @return 0 on success or -1 on failure (see `lammpc_last_error()`). The stub
 * build always returns -1.
 */
int lammpc_set_params(const void *params_capnp,
                      size_t params_capnp_size_bytes);

/**
 * @brief Set the default configuration from a full `PotentialConfig`.
 *
 * The contract is that of `lammpc_set_params()`. The `lammps` union arm wins
 * where it differs from schema defaults. A set `common` overlay
 * (CommonMethodSpec) has no classical-force-field lowering; any set overlay
 * field fails loudly via `lammpc_last_error()`.
 */
int lammpc_configure(const void *config_capnp,
                     size_t config_capnp_size_bytes);

/**
 * @brief Energy and gradient from plain arrays, without a session.
 *
 * As `lammpc_energy_forces()`, with the opposite sign in the output buffer.
 */
LammpcResult lammpc_energy_gradient(int n_atoms, const double *positions_ang,
                                    const int *atomic_numbers,
                                    const void *cell_ang, size_t cell_len,
                                    double *gradient_h_bohr);

/**
 * @brief Energy from plain arrays, without a session.
 *
 * As `lammpc_energy_forces()` with a NULL output buffer.
 */
LammpcResult lammpc_energy(int n_atoms, const double *positions_ang,
                           const int *atomic_numbers, const void *cell_ang,
                           size_t cell_len);

/**
 * @brief Energy and forces from plain arrays, without a session.
 *
 * Evaluates with the default configuration from `lammpc_configure()` or
 * `lammpc_set_params()`, on one LAMMPS instance that the library keeps between
 * calls. Concurrent calls wait for each other; use one session per thread to
 * evaluate in parallel.
 *
 * @param n_atoms Number of atoms, at least 1.
 * @param positions_ang `3 * n_atoms` coordinates in angstroms.
 * @param atomic_numbers `n_atoms` atomic numbers, each listed in
 * `typeToAtomicNumber`.
 * @param cell_ang Nine row-major `double` entries of a restricted triclinic
 * cell in angstroms, or NULL to pad a box around the atoms.
 * @param cell_len 9 with a cell, 0 without one.
 * @param forces_h_bohr `3 * n_atoms` forces in Hartree/Bohr, or NULL. Written
 * only on success.
 * @return `ok = 1` and the energy in Hartree, or `ok = 0` with the reason in
 * `LammpcResult.message` and `lammpc_last_error()`. The stub build always
 * returns `ok = 0` with its fixed unavailable message.
 */
LammpcResult lammpc_energy_forces(int n_atoms, const double *positions_ang,
                                  const int *atomic_numbers,
                                  const void *cell_ang, size_t cell_len,
                                  double *forces_h_bohr);

/** @brief Create a persistent session from flat `LammpsParams` bytes. */
LammpcSession *lammpc_session_create(const void *params_capnp,
                                     size_t params_capnp_size_bytes);

/**
 * @brief Replace session parameters and discard any live geometry.
 *
 * @return 0 on success or -1 for a null session, invalid message, unsupported
 * units or atom style, or missing required fields.
 */
int lammpc_session_set_params(LammpcSession *session, const void *params_capnp,
                              size_t params_capnp_size_bytes);

/** @brief Create a session from a full `PotentialConfig` (see
 * `lammpc_configure()`). */
LammpcSession *lammpc_session_create_from_config(
    const void *config_capnp, size_t config_capnp_size_bytes);

/**
 * @brief Replace session configuration and discard any live geometry.
 *
 * @return 0 on success or -1 when the session or configuration is invalid.
 */
int lammpc_session_configure(LammpcSession *session, const void *config_capnp,
                             size_t config_capnp_size_bytes);

/** @brief Release a session and its LAMMPS instance. NULL is accepted. */
void lammpc_session_destroy(LammpcSession *session);

/**
 * @brief Initialize constrained Langevin dynamics on a configured session.
 *
 * force_input supplies the atoms, positions, optional cell, and requested
 * eV/angstrom units. point and normal contain one value per Cartesian
 * coordinate. The initial position is restored to the plane, velocities are
 * drawn from the configured Maxwell distribution, and both velocity and
 * force are projected before returning. Zero friction_per_ps is accepted;
 * later steps then omit Langevin drag and noise.
 */
int lammpc_session_md_initialize(
    LammpcSession *session, const void *force_input_capnp,
    size_t force_input_capnp_size_bytes, const double *point,
    const double *normal, size_t coordinate_count,
    const LammpcMdConfig *config);

/**
 * @brief Replace constrained-MD velocities and restart its random stream.
 *
 * The Cartesian velocities are projected onto the configured plane before
 * returning. The seed controls the next Langevin draw; zero is valid.
 */
int lammpc_session_md_set_velocities(
    LammpcSession *session, const double *velocities_ang_ps,
    size_t coordinate_count, unsigned long long seed);

/**
 * @brief Copy per-atom masses in amu from a live session geometry.
 *
 * A force evaluation or MD initialization must have created the geometry.
 */
int lammpc_session_masses(LammpcSession *session, double *masses_amu,
                          size_t atom_count);

/**
 * @brief Advance exactly step_count projected BAOAB steps.
 *
 * On an initialized session, a step_count of zero is a no-op. Positions,
 * velocities, forces, the removed-velocity record, the random stream, and
 * the step and force counters stay unchanged; the call does not project
 * or evaluate forces. Each positive step with friction_per_ps of zero is
 * projected velocity Verlet on the configured plane.
 *
 * When a hard-boundary callback is armed, it receives the unwrapped
 * post-step MD positions once per step. A reflected position is projected
 * back to the configured plane and its force is re-evaluated. A rejected
 * iteration restores the accepted state but retains the consumed Langevin
 * draws, and it counts as a successful md_step iteration. An invalid
 * callback decision or a failed force evaluation rolls back that step's
 * state and RNG before returning -1 (and marks MD uninitialized if LAMMPS
 * lost atoms during the failed evaluation).
 */
int lammpc_session_md_step(LammpcSession *session, size_t step_count);

/**
 * @brief Copy the current constrained MD state in Cartesian metal units.
 *
 * Every array has coordinate_count entries. Any output array may be NULL.
 * projected_forces_ev_ang contains the force used by the integrator.
 * removed_velocities_ang_ps contains the normal velocity removed by the most
 * recent projection.
 */
int lammpc_session_md_state(
    LammpcSession *session, double *positions_ang,
    double *velocities_ang_ps, double *projected_forces_ev_ang,
    double *removed_velocities_ang_ps, size_t coordinate_count,
    LammpcMdObservation *observation);

/**
 * @brief Set unconstrained NVE positions for an existing session geometry.
 *
 * coordinate_count must match 3 * atom_count of the live session geometry.
 * If cell_ang is non-NULL then cell_len must be 9 and the simulation box is
 * updated before positions are scattered. When the session has a cell, far
 * periodic images are folded through the full lattice (h_inv) along periodic
 * axes before scattering, while non-periodic axes are left untouched.
 */
int lammpc_session_nve_set_positions(LammpcSession *session,
                                     const double *positions_ang,
                                     size_t coordinate_count,
                                     const double *cell_ang, size_t cell_len);

/**
 * @brief Set unconstrained NVE Cartesian velocities in angstrom/ps.
 *
 * coordinate_count must match 3 * atom_count of the live session geometry.
 */
int lammpc_session_nve_set_velocities(LammpcSession *session,
                                      const double *velocities_ang_ps,
                                      size_t coordinate_count);

/**
 * @brief Advance unconstrained NVE dynamics with LAMMPS's own integrator.
 *
 * Runs step_count velocity-Verlet steps (`fix nve`) at the given timestep
 * in ps. No projection or position restoration is applied. This entry point
 * ignores a hard-boundary callback armed on the session.
 */
int lammpc_session_nve_step(LammpcSession *session, size_t step_count,
                            double time_step_ps);

/**
 * @brief Copy unconstrained NVE state in Cartesian metal units.
 *
 * positions_ang and velocities_ang_ps each have coordinate_count entries.
 * Any output pointer may be NULL.
 */
int lammpc_session_nve_state(LammpcSession *session, double *positions_ang,
                             double *velocities_ang_ps,
                             size_t coordinate_count,
                             LammpcNveObservation *observation);

/**
 * @brief One step on a persistent session: `ForceInput` bytes in,
 * `PotentialResult` bytes out. This is the BOMD force-loop entry point for
 * rgpot callers driving dynamics. Geometry setup fails loudly when LAMMPS
 * creates fewer or more atoms than requested. An empty
 * `ForceInput.energyUnit` means electronvolt (`eV`).
 *
 * Requires non-NULL `session` and `potential_result_capnp_size_bytes`. A NULL
 * `session` or NULL size pointer fails with `invalid arguments` without
 * modifying `*potential_result_capnp_size_bytes`. Otherwise the size output is
 * zeroed. The required flat byte count is stored only after the `ForceInput`
 * message is read, its atom, position and cell counts pass the geometry checks
 * and both `lengthUnit` and `energyUnit` resolve to supported units. Any
 * earlier failure, including an unsupported unit, leaves the size output at
 * zero.
 *
 * Once the required count is stored, a NULL `potential_result_capnp` or a
 * `potential_result_capnp_capacity_bytes` smaller than that count fails with
 * `PotentialResult buffer too small`. That failure, a later geometry, LAMMPS
 * or `PotentialResult write failed` failure all leave the required count in
 * the size output. On success the encoded `PotentialResult` is copied and the
 * size output holds the byte count written. Prefer
 * `lammpc_potential_result_size_for_force_input()` when allocating before a
 * full evaluation. In the stub build, fails without touching the size output.
 */
LammpcResult lammpc_session_calculate_result(
    LammpcSession *session, const void *force_input_capnp,
    size_t force_input_capnp_size_bytes, void *potential_result_capnp,
    size_t potential_result_capnp_capacity_bytes,
    size_t *potential_result_capnp_size_bytes);

/**
 * @brief One-shot params + step.
 *
 * A NULL `potential_result_capnp_size_bytes` fails with `invalid arguments`
 * before the session is created. Otherwise the size output is zeroed before
 * session creation, so a session creation failure returns that error with the
 * size output at zero. After that it creates a temporary session and applies
 * the same `PotentialResult` size output rules as
 * `lammpc_session_calculate_result()`.
 */
LammpcResult lammpc_calculate_result(const void *params_capnp,
                                     size_t params_capnp_size_bytes,
                                     const void *force_input_capnp,
                                     size_t force_input_capnp_size_bytes,
                                     void *potential_result_capnp,
                                     size_t potential_result_capnp_capacity_bytes,
                                     size_t *potential_result_capnp_size_bytes);

/**
 * @brief One-shot config + step (full `PotentialConfig` resolution).
 *
 * A NULL `potential_result_capnp_size_bytes` fails with `invalid arguments`
 * before the session is created. Otherwise the size output is zeroed before
 * session creation, so a session creation failure returns that error with the
 * size output at zero. After that it creates a temporary session and applies
 * the same `PotentialResult` size output rules as
 * `lammpc_session_calculate_result()`.
 */
LammpcResult lammpc_calculate_result_from_config(
    const void *config_capnp, size_t config_capnp_size_bytes,
    const void *force_input_capnp, size_t force_input_capnp_size_bytes,
    void *potential_result_capnp,
    size_t potential_result_capnp_capacity_bytes,
    size_t *potential_result_capnp_size_bytes);

/**
 * @brief Byte count needed for a `PotentialResult` for the given `ForceInput`.
 *
 * In the embed build, parses geometry and units without creating a LAMMPS
 * instance and returns 0 when the message is invalid, names an unsupported
 * `lengthUnit` or `energyUnit`, or is too large for the C ABI. In the
 * stub build, always returns 0. Does not set or clear `lammpc_last_error()`.
 */
size_t lammpc_potential_result_size_for_force_input(
    const void *force_input_capnp, size_t force_input_capnp_size_bytes);

/**
 * @brief Write a Cap'n Proto `Capabilities` message describing this backend.
 *
 * Loaders negotiate against the message before dispatch: backend name and
 * version, ABI generation, availability, the calculate operations the ABI
 * serves, the `CommonMethodSpec` fields the overlay lowers (none for a
 * classical engine), and the `PotentialConfig` arms accepted. A stub build
 * reports the same operation surface with `available = false`.
 *
 * Returns 0 on success. On a too-small buffer (including the pure size query
 * `capabilities_capnp == NULL`, `capabilities_capnp_capacity_bytes == 0`)
 * returns -1 with `*capabilities_capnp_size_bytes` set to the required size.
 * If allocating or encoding the message fails, it also returns -1 and leaves
 * `*capabilities_capnp_size_bytes` at 0. It returns -1 without writing anything
 * when `capabilities_capnp_size_bytes` is `NULL`.
 */
int lammpc_capabilities_result(void *capabilities_capnp,
                               size_t capabilities_capnp_capacity_bytes,
                               size_t *capabilities_capnp_size_bytes);

/** @brief Compiled library version string. */
const char *lammpc_version(void);

/**
 * @brief Diagnostic string for the calling thread's most recent error-updating
 * API call.
 *
 * In the embed build, returns a non-NULL, NUL-terminated pointer into a
 * 512-byte thread-local buffer (messages longer than 511 bytes are truncated).
 * The contents are overwritten or cleared by the next error-updating call on
 * the same thread, and the buffer lifetime ends when that thread exits; callers
 * must copy the string if needed and must not free or modify it.
 *
 * In the embed build, session creation (`lammpc_session_create()`,
 * `lammpc_session_create_from_config()`), configuration
 * (`lammpc_set_params()`, `lammpc_configure()`,
 * `lammpc_session_set_params()`, `lammpc_session_configure()`), session and
 * one-shot evaluation (`lammpc_session_calculate_result()`,
 * `lammpc_calculate_result()`, `lammpc_calculate_result_from_config()`),
 * raw-array evaluation (`lammpc_energy()`, `lammpc_energy_forces()`,
 * `lammpc_energy_gradient()`), MD, NVE, hard-boundary hook, and
 * `lammpc_session_integrate()` calls store a message here on failure and clear
 * it to an empty string on success.
 *
 * `lammpc_hard_boundary_apply()`, `lammpc_capabilities_result()`,
 * `lammpc_abi_version()`, `lammpc_available()`,
 * `lammpc_potential_result_size_for_force_input()`, and
 * `lammpc_session_destroy()` neither set nor clear this buffer. The same
 * applies to `lammpc_finalize()`, `lammpc_version()`, `lammpc_last_error()`,
 * and the feature table queries (`lammpc_feature_count()`,
 * `lammpc_feature_table()`, `lammpc_feature_find()`).
 *
 * In the stub build, `lammpc_last_error()` always returns a fixed read-only
 * static unavailable string, and no call sets or clears it.
 */
const char *lammpc_last_error(void);

/** @brief Numeric ABI generation; compare against LAMMPC_ABI_VERSION. */
int lammpc_abi_version(void);

/** @brief 1 when the LAMMPS library is linked and usable. */
int lammpc_available(void);

/**
 * @brief Release the default configuration and its LAMMPS instance.
 *
 * Sessions stay valid. The raw-array calls fail until the next
 * `lammpc_configure()` or `lammpc_set_params()`. A second call does nothing.
 */
void lammpc_finalize(void);

/**
 * @brief Arm a host hard-boundary callback on one session.
 *
 * The callback stays dormant until `lammpc_session_integrate()` or
 * `lammpc_session_md_step()` advances the session. Passing a NULL function
 * clears it. Clearing removes the embed fix when the LAMMPS instance is
 * already live, so a later force evaluation does not carry it. The force
 * loop never calls the callback.
 *
 * @return 0 on success, -1 when `session` is NULL or the embed fix cannot
 * be removed.
 */
int lammpc_session_set_hard_boundary(LammpcSession *session,
                                     LammpcHardBoundaryFn fn, void *user);

/** @brief Clear a hard-boundary callback. Equivalent to setting NULL. */
int lammpc_session_clear_hard_boundary(LammpcSession *session);

/**
 * @brief Run `nsteps` LAMMPS integration steps on a live session.
 *
 * The instance must already exist and must already have a time integrator
 * and a timestep (typically `fix nve` and `timestep` in extra setup).
 * When no callback is armed this is only that run: no fix is added and no
 * coordinate snapshot is taken. When a callback is armed, fix
 * `lammpc/boundary` is installed for this run and removed before return.
 * It calls the host after every step.
 *
 * @return 0 on success, -1 on a missing instance, a negative step count,
 * or a LAMMPS error (see `lammpc_last_error()`).
 */
int lammpc_session_integrate(LammpcSession *session, int nsteps);

#ifdef __cplusplus
}
#endif

#endif /* LAMMPC_H */
