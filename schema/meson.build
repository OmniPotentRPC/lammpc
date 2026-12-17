# Potentials.capnp imports common.capnp, so both are compiled and linked.
# The input filename stays Potentials.capnp so Potentials.capnp.h stays
# source-compatible.
potentials_capnp_c = custom_target(
  'potentials-capnp-c',
  input: ['Potentials.capnp', 'common.capnp'],
  output: [
    'Potentials.capnp.c',
    'Potentials.capnp.h',
    'common.capnp.c',
    'common.capnp.h',
  ],
  command: [
    python,
    meson.project_source_root() / 'tools/capnpc_c_compile.py',
    capnp,
    capnpc_c,
    meson.current_source_dir(),
    meson.current_build_dir(),
    '@INPUT@',
  ],
)

potentials_capnp_c_src = [potentials_capnp_c[0], potentials_capnp_c[2]]
potentials_capnp_c_dep = declare_dependency(
  sources: [potentials_capnp_c[1], potentials_capnp_c[3]],
  include_directories: include_directories('.'),
)

if get_option('with_tests') and rgconf_schema_found
  foreach pair : [
    ['schema-sync-potential', 'Potentials.capnp', rgconf_potential_capnp],
    ['schema-sync-common', 'common.capnp', rgconf_common_capnp],
  ]
    test(
      pair[0],
      python,
      args: [
        '-c',
        'import filecmp, sys; sys.exit(0 if filecmp.cmp(sys.argv[1], sys.argv[2], shallow=False) else "vendored schema/" + sys.argv[3] + " diverges from the pinned rgconf commit")',
        meson.current_source_dir() / pair[1],
        pair[2],
        pair[1],
      ],
      suite: 'schema',
    )
  endforeach
endif
