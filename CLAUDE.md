# physiome-modules

## Pull requests

A PR is a **module PR**, a **migration PR** or another PR (README "Pull requests"):

- A module PR's title starts with `Module:` and it changes only module content: `modules/` (not
  `modules/README.md` or `modules/directory_schema.json`), `system_models/`, `manifests/` and `reviews/`.
- Anything else (`physiome_modules_testing`, `tests/`, `tools/`, CI, docs, the schema, setup) goes in a separate PR
  without the prefix, which changes no module content; merge it first, then merge `main` into the module PR.
  A change to the library's modules made by an infrastructure change (e.g. a rename across modules or
  regenerated manifests) goes in a `Module:` PR of its own.
- A migration PR's title starts with `Migration:` and it may change both: a format conversion that changes
  module content together with the code that reads it (e.g. converting the supermodule configs and `physiome_modules_testing`).
- During a module review walkthrough, put infrastructure fixes on their own branch as you go, not on the
  review branch. Check with `python tools/pr_scope.py "<title>" origin/main` before opening the PR; the
  `PR scope` workflow runs the same check.

## Releases

Releases are calendar tags `vYYYY.MM.N` on `main`, made by Finbar only; the tag publishes the slim
module asset libcuflynx fetches (README "Releases"). A PR that adds a rename regenerates
`modules/renames.json` (`python -m physiome_modules_testing.release renames`); one that makes the library need a
newer libcuflynx raises `[tool.physiome_modules_testing.release] libcuflynx` in `pyproject.toml`.
