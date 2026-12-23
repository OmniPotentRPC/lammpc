/**
 * fix lammpc/boundary, registered on the embed's LAMMPS instance.
 *
 * This is not an upstream LAMMPS style. The creator is inserted into that
 * instance's fix map, and the fix is added only for a run whose session
 * has a host callback. end_of_step() sees positions, velocities, and the
 * box after the integrator (and LAMMPS PBC) have finished the step.
 * Reject writes the previous positions, velocities, and image flags back.
 * Reflect writes the host buffers back. Accept leaves the integrator state.
 */
#include "lammpc_boundary_embed.h"

#include "atom.h"
#include "compute.h"
#include "domain.h"
#include "error.h"
#include "fix.h"
#include "integrate.h"
#include "lammps.h"
#include "modify.h"
#include "update.h"

#include <cmath>
#include <cstdio>
#include <cstring>
#include <exception>
#include <string>
#include <vector>

namespace {

using LAMMPS_NS::bigint;
using LAMMPS_NS::imageint;
using LAMMPS_NS::tagint;

thread_local char g_boundary_error[512] = "";

struct BoundaryBinding {
  LammpcHardBoundaryFn fn = nullptr;
  void *user = nullptr;
};

thread_local const BoundaryBinding *g_pending_binding = nullptr;

class PendingBindingScope {
 public:
  explicit PendingBindingScope(const BoundaryBinding *binding)
      : previous_(g_pending_binding) {
    g_pending_binding = binding;
  }

  ~PendingBindingScope() { g_pending_binding = previous_; }

 private:
  const BoundaryBinding *previous_;
};

void set_boundary_error(const char *message) {
  if (!message)
    message = "lammpc hard boundary failed";
  std::snprintf(g_boundary_error, sizeof(g_boundary_error), "%s", message);
}

struct FlagReset {
  int &flag;
  explicit FlagReset(int &flag) : flag(flag) { flag = 1; }
  ~FlagReset() { flag = 0; }
};

bool all_finite(const double *values, size_t count) {
  if (count > 0 && !values)
    return false;
  for (size_t i = 0; i < count; ++i) {
    if (!std::isfinite(values[i]))
      return false;
  }
  return true;
}

class FixLammpcBoundary : public LAMMPS_NS::Fix {
 public:
  FixLammpcBoundary(LAMMPS_NS::LAMMPS *lmp, int narg, char **arg)
      : Fix(lmp, narg, arg) {
    if (!g_pending_binding || !g_pending_binding->fn)
      error->all(FLERR, "lammpc hard boundary fix has no callback");
    binding_ = *g_pending_binding;
    nevery = 1;
    time_integrate = 0;
    dynamic_group_allow = 1;
  }

  int setmask() override { return LAMMPS_NS::FixConst::END_OF_STEP; }

  void setup(int) override { capture_previous(); }

  void end_of_step() override {
    if (in_end_of_step_)
      error->all(FLERR, "lammpc hard boundary re-entered");
    FlagReset reset(in_end_of_step_);

    if (!binding_.fn) {
      capture_previous();
      return;
    }

    const int n_atoms = serial_atom_count();
    const size_t n = static_cast<size_t>(n_atoms);
    const size_t n3 = n * 3u;
    if (previous_images_.size() != n || previous_positions_.size() != n3 ||
        previous_velocities_.size() != n3)
      error->all(FLERR, "lammpc hard boundary has no previous state");
    std::vector<double> positions(n3);
    std::vector<double> velocities(n3);
    std::vector<int> local_of_tag(n, -1);
    read_atoms(n_atoms, local_of_tag, positions.data(), velocities.data());
    if (!all_finite(positions.data(), n3) ||
        !all_finite(velocities.data(), n3)) {
      if (all_finite(previous_positions_.data(), previous_positions_.size()) &&
          all_finite(previous_velocities_.data(), previous_velocities_.size())) {
        write_atoms(n_atoms, local_of_tag, previous_positions_.data(),
                    previous_velocities_.data(), 1);
        refresh_state();
      }
      error->all(FLERR, "lammpc hard boundary saw non-finite integrator state");
      return;
    }

    LammpcBoundaryBox box = {};
    fill_box(&box);
    int decision = -1;
    try {
      decision = lammpc_hard_boundary_apply(
          binding_.fn, binding_.user, n_atoms, positions.data(),
          velocities.data(), previous_positions_.data(),
          previous_velocities_.data(), &box);
    } catch (const std::exception &) {
      write_atoms(n_atoms, local_of_tag, previous_positions_.data(),
                  previous_velocities_.data(), 1);
      refresh_state();
      error->all(FLERR, "lammpc hard boundary callback threw");
      return;
    } catch (...) {
      write_atoms(n_atoms, local_of_tag, previous_positions_.data(),
                  previous_velocities_.data(), 1);
      refresh_state();
      error->all(FLERR, "lammpc hard boundary callback threw");
      return;
    }
    if (decision < 0) {
      write_atoms(n_atoms, local_of_tag, positions.data(), velocities.data(),
                  1);
      refresh_state();
      capture_previous();
      error->all(FLERR, "lammpc hard boundary callback failed");
      return;
    }
    if (decision == LAMMPC_BOUNDARY_REJECT) {
      write_atoms(n_atoms, local_of_tag, positions.data(), velocities.data(),
                  1);
      refresh_state();
    } else if (decision == LAMMPC_BOUNDARY_REFLECT) {
      if (!all_finite(positions.data(), n3) ||
          !all_finite(velocities.data(), n3)) {
        write_atoms(n_atoms, local_of_tag, previous_positions_.data(),
                    previous_velocities_.data(), 1);
        refresh_state();
        error->all(FLERR,
                   "lammpc hard boundary reflect returned non-finite state");
        return;
      }
      write_atoms(n_atoms, local_of_tag, positions.data(), velocities.data(),
                  0);
      refresh_state();
    }
    capture_previous();
  }

  void set_callback(LammpcHardBoundaryFn fn, void *user) {
    binding_ = BoundaryBinding{fn, user};
  }

  bool in_step() const { return in_end_of_step_ != 0; }

 private:
  BoundaryBinding binding_;
  std::vector<double> previous_positions_;
  std::vector<double> previous_velocities_;
  std::vector<imageint> previous_images_;
  int in_end_of_step_ = 0;

  int serial_atom_count() const {
    if (static_cast<bigint>(atom->nlocal) != atom->natoms)
      error->all(FLERR,
                 "lammpc hard boundary requires a serial atom decomposition");
    if (atom->natoms < 0 ||
        atom->natoms > static_cast<bigint>(2147483647 / 3))
      error->all(FLERR, "lammpc hard boundary atom count exceeds int");
    if (atom->natoms > 0 &&
        (!atom->tag || !atom->x || !atom->v || !atom->image))
      error->all(FLERR, "lammpc hard boundary requires tag, x, v, and image");
    return atom->nlocal;
  }

  void fill_box(LammpcBoundaryBox *box) const {
    for (int dim = 0; dim < 3; ++dim) {
      box->lo[dim] = domain->boxlo[dim];
      box->hi[dim] = domain->boxhi[dim];
      box->periodic[dim] = domain->periodicity[dim];
    }
    box->xy = domain->xy;
    box->xz = domain->xz;
    box->yz = domain->yz;
    box->triclinic = domain->triclinic;
  }

  void map_tags(int n_atoms, std::vector<int> *local_of_tag) const {
    local_of_tag->assign(static_cast<size_t>(n_atoms), -1);
    for (int local = 0; local < n_atoms; ++local) {
      const tagint tag = atom->tag[local];
      if (tag < 1 || tag > static_cast<tagint>(n_atoms))
        error->all(FLERR, "lammpc hard boundary requires tags 1..N");
      (*local_of_tag)[static_cast<size_t>(tag - 1)] = local;
    }
    for (int caller = 0; caller < n_atoms; ++caller) {
      if ((*local_of_tag)[static_cast<size_t>(caller)] < 0)
        error->all(FLERR, "lammpc hard boundary is missing an atom tag");
    }
  }

  void read_atoms(int n_atoms, std::vector<int> &local_of_tag, double *positions,
                  double *velocities) const {
    map_tags(n_atoms, &local_of_tag);
    for (int caller = 0; caller < n_atoms; ++caller) {
      const int local = local_of_tag[static_cast<size_t>(caller)];
      const size_t base = static_cast<size_t>(caller) * 3u;
      std::memcpy(positions + base, atom->x[local], 3 * sizeof(double));
      std::memcpy(velocities + base, atom->v[local], 3 * sizeof(double));
    }
  }

  void write_atoms(int n_atoms, const std::vector<int> &local_of_tag,
                   const double *positions, const double *velocities,
                   int restore_images) const {
    for (int caller = 0; caller < n_atoms; ++caller) {
      const int local = local_of_tag[static_cast<size_t>(caller)];
      const size_t base = static_cast<size_t>(caller) * 3u;
      std::memcpy(atom->x[local], positions + base, 3 * sizeof(double));
      std::memcpy(atom->v[local], velocities + base, 3 * sizeof(double));
      if (restore_images)
        atom->image[local] = previous_images_[static_cast<size_t>(caller)];
    }
  }

  void refresh_state() const {
    for (auto *compute : modify->get_compute_list()) {
      compute->invoked_flag = LAMMPS_NS::Compute::INVOKED_NONE;
      compute->invoked_scalar = -1;
      compute->invoked_vector = -1;
      compute->invoked_array = -1;
      compute->invoked_peratom = -1;
      compute->invoked_local = -1;
      compute->invoked_pergrid = -1;
    }
    modify->addstep_compute_all(update->ntimestep);
    update->integrate->setup_minimal(1);
  }

  void capture_previous() {
    const int n_atoms = serial_atom_count();
    previous_positions_.assign(static_cast<size_t>(n_atoms) * 3u, 0.0);
    previous_velocities_.assign(static_cast<size_t>(n_atoms) * 3u, 0.0);
    previous_images_.assign(static_cast<size_t>(n_atoms), 0);
    std::vector<int> local_of_tag;
    read_atoms(n_atoms, local_of_tag, previous_positions_.data(),
               previous_velocities_.data());
    for (int caller = 0; caller < n_atoms; ++caller) {
      const int local = local_of_tag[static_cast<size_t>(caller)];
      previous_images_[static_cast<size_t>(caller)] = atom->image[local];
    }
  }
};

FixLammpcBoundary *as_boundary(LAMMPS_NS::Fix *fix) {
  static const char name[] = "lammpc/boundary";
  if (!fix || !fix->style)
    return nullptr;
  const size_t n = sizeof(name) - 1u;
  if (std::strncmp(fix->style, name, n) != 0)
    return nullptr;
  if (fix->style[n] != '\0' && fix->style[n] != '/')
    return nullptr;
  return static_cast<FixLammpcBoundary *>(fix);
}

LAMMPS_NS::Fix *create_boundary_fix(LAMMPS_NS::LAMMPS *lmp, int narg,
                                    char **arg) {
  return new FixLammpcBoundary(lmp, narg, arg);
}

}  // namespace

extern "C" {

int lammpc_embed_boundary_attach(void *handle, LammpcHardBoundaryFn fn,
                                 void *user) {
  if (!handle || !fn) {
    set_boundary_error("hard boundary attach needs an instance and a callback");
    return -1;
  }
  auto *lmp = static_cast<LAMMPS_NS::LAMMPS *>(handle);
  try {
    (*lmp->modify->fix_map)["lammpc/boundary"] = &create_boundary_fix;
    auto *fix = lmp->modify->get_fix_by_id("lammpc_boundary");
    if (fix != nullptr) {
      auto *boundary = as_boundary(fix);
      if (!boundary) {
        set_boundary_error("fix id lammpc_boundary is not lammpc/boundary");
        return -1;
      }
      if (boundary->in_step()) {
        set_boundary_error(
            "hard boundary cannot be reattached from its callback");
        return -1;
      }
      boundary->set_callback(fn, user);
    } else {
      const BoundaryBinding binding{fn, user};
      const PendingBindingScope scope(&binding);
      lmp->modify->add_fix("lammpc_boundary all lammpc/boundary", 0);
    }
  } catch (const std::exception &ex) {
    set_boundary_error(ex.what());
    return -1;
  } catch (...) {
    set_boundary_error("hard boundary fix registration failed");
    return -1;
  }
  g_boundary_error[0] = '\0';
  return 0;
}

int lammpc_embed_boundary_detach(void *handle) {
  if (!handle)
    return 0;
  auto *lmp = static_cast<LAMMPS_NS::LAMMPS *>(handle);
  if (!lmp->modify) {
    set_boundary_error("hard boundary detach needs a live LAMMPS instance");
    return -1;
  }
  try {
    auto *fix = lmp->modify->get_fix_by_id("lammpc_boundary");
    if (fix == nullptr) {
      g_boundary_error[0] = '\0';
      return 0;
    }
    auto *boundary = as_boundary(fix);
    if (!boundary) {
      set_boundary_error("fix id lammpc_boundary is not lammpc/boundary");
      return -1;
    }
    if (boundary->in_step()) {
      set_boundary_error("hard boundary cannot be detached from its callback");
      return -1;
    }
    lmp->modify->delete_fix("lammpc_boundary");
  } catch (const std::exception &ex) {
    set_boundary_error(ex.what());
    return -1;
  } catch (...) {
    set_boundary_error("hard boundary fix removal failed");
    return -1;
  }
  g_boundary_error[0] = '\0';
  return 0;
}

void lammpc_embed_boundary_disarm(void *handle) {
  if (!handle)
    return;
  try {
    auto *lmp = static_cast<LAMMPS_NS::LAMMPS *>(handle);
    if (!lmp->modify)
      return;
    auto *fix = lmp->modify->get_fix_by_id("lammpc_boundary");
    if (fix == nullptr)
      return;
    auto *boundary = as_boundary(fix);
    if (!boundary) {
      set_boundary_error("fix id lammpc_boundary is not lammpc/boundary");
      return;
    }
    if (boundary->in_step()) {
      set_boundary_error("hard boundary cannot be disarmed from its callback");
      return;
    }
    boundary->set_callback(nullptr, nullptr);
  } catch (const std::exception &ex) {
    set_boundary_error(ex.what());
  } catch (...) {
    set_boundary_error("hard boundary disarm failed");
  }
}

const char *lammpc_embed_boundary_error(void) { return g_boundary_error; }

}  // extern "C"
