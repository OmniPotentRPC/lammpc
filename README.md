# lammpc

lammpc is a C ABI for evaluating LAMMPS interaction models in process. It
uses flat Cap'n Proto messages from
[rgconf](https://github.com/OmniPotentRPC/rgconf) (`potential.capnp` and `common.capnp`).
The library provides persistent sessions, projected Langevin dynamics,
unconstrained NVE dynamics, and host callbacks for hard boundaries.

lammpc currently supports LAMMPS `metal` units only. A `LammpsParams` message
that requests `real` units is rejected. See the
[unit reference](docs/orgmode/reference.org) before preparing inputs.

## Documentation

The documentation follows four task and information types, authored in Org-mode
under `docs/orgmode/`.

| Need | Page |
| --- | --- |
| Build and run the first program | [Getting started](docs/orgmode/getting-started.org) |
| Evaluate forces or run dynamics | [How to use sessions](docs/orgmode/how-to.org) |
| Understand the design and algorithms | [Design explanation](docs/orgmode/explanation.org) |
| Look up units, errors, and functions | [C API reference](docs/orgmode/reference.org) |
| Hard boundary host callback ABI | [Hard boundary ABI](docs/orgmode/hard-boundary.org) |
| Unconstrained NVE integration | [Unconstrained NVE](docs/orgmode/unconstrained-nve.org) |

Build the Org-mode Sphinx HTML manual with `uv run --script docs/build.py --output build-docs/site`.
The generated Doxygen reference is built from `include/lammpc.h`,
`include/lammpc_boundary.h`, and `include/lammpc_features.h`.

## Build and test

Install Pixi, then run:

```sh
pixi run test-stub
pixi run test-stub-sanitize
pixi run docs
```

The real LAMMPS checks use the same commands as CI:

```sh
pixi run -e embed build-lammps
pixi run -e embed test-embed
pixi run -e embed test-embed-tsan
```

`build-lammps` installs the pinned serial LAMMPS release under
`.lammps-install`. The embed build links that installation and
[minimage](https://github.com/lode-org/minimage).

## Project layout

| Part | Path |
| --- | --- |
| Public C ABI | `include/` |
| Runnable public API example | `examples/inspect.c` |
| User documentation | `docs/` |
| Embed implementation | `src/lammpc_embed_api.cpp` |
| Stub implementation | `src/lammpc_stub.c` |
| Wire schema | `schema/Potentials.capnp` |
| Tests | `tests/` |
