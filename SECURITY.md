# Security Policy

## Supported versions

| Version | Supported |
| ------- | --------- |
| Newest `vX.Y.Z` tag on `main` | Yes |
| Older versions | No; please upgrade to the newest tag |

## Reporting a vulnerability

Please do not open a public GitHub issue for a vulnerability that has no fix.

1. Email the maintainer, Rohit Goswami, at rgoswami@ieee.org, or
2. use GitHub's private vulnerability reporting if it is enabled for this
   repository.

Include the affected tag or commit, the platform, the LAMMPS version, and a
small reproducer.

## Security boundary

`lammpc` runs LAMMPS inside the calling process and passes the pair style, the
pair coefficients and further text of a configuration on to it. Such text can
name files and load data, so a configuration from an untrusted source is as
dangerous as an untrusted LAMMPS input file.
