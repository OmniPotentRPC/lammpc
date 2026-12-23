#pragma once

/* Avoid C tag collision between lammpc.h's public LammpcMdConfig /
 * LammpcPlaneCoordinates ABI structs and the generated c-capnproto schema types
 * from rgconf's potential.capnp. */
#define LammpcPlaneCoordinates CapnpLammpcPlaneCoordinates
#define LammpcMdConfig CapnpLammpcMdConfig
#include "Potentials.capnp.h"
#undef LammpcMdConfig
#undef LammpcPlaneCoordinates

#include <stddef.h>

#define LAMMPC_BOHR_TO_ANGSTROM 0.529177210903
#define LAMMPC_HARTREE_TO_EV 27.211386245988

#ifdef __cplusplus
extern "C" {
#endif

/** Root a flat `ForceInput` message; caller releases via
 * `lammpc_params_release()`. */
int lammpc_force_input_root(const void *force_input_capnp,
                            size_t force_input_capnp_size_bytes,
                            struct capn *arena, ForceInput_ptr *force_input);

/** Root a flat `LammpsParams` message. */
int lammpc_params_root(const void *params_capnp,
                       size_t params_capnp_size_bytes, struct capn *arena,
                       LammpsParams_ptr *params);

void lammpc_params_release(struct capn *arena);

int lammpc_force_input_atom_count(ForceInput_ptr force_input, size_t *n_atoms,
                                  int *has_cell);

/** Failures of `lammpc_force_input_copy_geometry()`. */
enum {
  LAMMPC_GEOMETRY_INVALID = -1,
  LAMMPC_GEOMETRY_NONFINITE_POSITION = -2,
  LAMMPC_GEOMETRY_NONFINITE_CELL = -3
};

/** Copy geometry into caller buffers, converting lengths to Angstrom. Returns
 * 0, or one of the codes above with the buffers untouched. The finite checks
 * apply to the converted values. */
int lammpc_force_input_copy_geometry(ForceInput_ptr force_input,
                                     double *positions_ang,
                                     int *atomic_numbers, size_t atom_capacity,
                                     double *cell_ang, int *has_cell);

/** Hartree->energyUnit and Hartree/Bohr->energyUnit/lengthUnit factors. */
int lammpc_force_input_result_factors(ForceInput_ptr force_input,
                                      double *energy_factor,
                                      double *force_factor);

size_t lammpc_potential_result_flat_size(size_t force_count);

/**
 * Write energy + forces into a flat `PotentialResult` message.
 *
 * Returns -1 and leaves `*potential_result_size_bytes` unchanged when `forces`,
 * `potential_result_capnp` or the size pointer is NULL, or when `force_count`
 * exceeds `INT_MAX`. Past those checks the size output is set to the required
 * flat size from `lammpc_potential_result_flat_size()`, and every further
 * failure leaves it there: a required size of zero (overflow), a capacity
 * below the required size, and an allocation or encoding failure all return -1.
 * Only success replaces it with the byte count written.
 */
int lammpc_potential_result_write(double energy, const double *forces,
                                  size_t force_count,
                                  const double *stress_opt,
                                  void *potential_result_capnp,
                                  size_t potential_result_capacity_bytes,
                                  size_t *potential_result_size_bytes);

#ifdef __cplusplus
}
#endif
