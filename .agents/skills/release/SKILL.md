---
name: release
description: Use only when the user explicitly asks to prepare, tag or register a DePPA.jl release, or to deploy its documentation.
---

# Release checklist (DePPA.jl)

Do not tag, push release refs, merge into `master` or open a GeneralRegistry
entry without explicit user approval in the current session.

1. Confirm the target version (semver), the branch flow (`dev` → `master`) and
   the permission to tag/push/register.
2. Review every `[compat]` entry in `Project.toml` — read the file rather than
   recalling versions, with particular attention to `SeqFold`, `MAFFT_jll`,
   `NCBIBlast` and `julia`. Bump only what genuinely changed, and only when the
   corresponding release exists.
3. Full test gate: `julia --startup-file=no --project=. -e 'using Pkg; Pkg.test()'` — Aqua, JET and
   all suites including extension paths.
4. Docs gate: build with `julia --startup-file=no --project=docs docs/make.jl` and run doctests
   (see `docs-repl` skill).
5. Review the public API diff (exports, show styles, export formats) and update
   README/docs where user-facing behaviour changed. Confirm `Manifest*` files are
   not unintentionally dirty.
6. Commit, tag and push per repository convention; the TagBot workflow is
   configured — register through the JuliaRegistrators GitHub app /
   GeneralRegistry PR rather than manual registry edits.
7. Report: version, commit and tag, test/docs evidence, and any cross-package
   follow-up for SeqFold.
