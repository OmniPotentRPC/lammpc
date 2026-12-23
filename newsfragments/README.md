# News fragments

One file per user-facing change. `towncrier build` moves them into
`CHANGELOG.md` at a release.

Name a fragment `+slug.type`, or `ISSUE.type` when an issue number exists. The
types are `security`, `removed`, `added`, `changed`, `bugfix`, `docs`, and
`build`. `towncrier.toml` maps each type to a section of the changelog.
