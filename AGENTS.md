# DePPA.jl — agent instructions

## Scope

- Work only inside this repository, except under the suite cross-repo protocol
  (`julia-package-suite` skill) for a task that spans `SeqFold.jl` or another
  suite package. Without that protocol, never edit a sibling checkout of
  `SeqFold.jl`: SeqFold is an external dependency with its own release cycle.
- Do not push, tag, register a release, or change `[compat]`, deps, weakdeps or
  CI without explicit user approval.
- Check `git status` first; do not touch unrelated untracked or ignored files,
  and do not rewrite any `Manifest*.toml` file (`test/Manifest*` included) by
  accident.
- Do not restructure branches or merge releases on your own.

## Package map

Structure is derived from the repository, never stored here. Use the global
`julia-repo-map` skill (`scripts/repo_map.jl <repo root> --short`) for the live
module order, public surface, extensions, tests and docstring audit. Fallback
without Julia: `git ls-files 'src/**' 'ext/**' 'test/**'` plus
`grep -hE '^(export|public) ' -r src/`.

Module roles (the part that names alone do not tell you):

- `src/DePPA.jl` — entry module; re-exports the three public submodules.
- `src/Oligos.jl` — oligo type hierarchy (`Oligo`, `DegenOligo`, `GappedOligo`,
  views), non-degenerate expansion and sampling helpers.
- `src/Alignments.jl` — MSA types, consensus/diversity/statistics helpers, MSA
  show style switches.
- `src/Primers.jl` — primer/amplicon type tree (`Primer`, `DifferentialPrimer`,
  `DifferentialSite`, `Amplicon`, nested and differential amplicons): primer
  construction, scoring/amplicon assembly, differential sites/amplicons,
  reannotation, adapters, and `pseudoblast` hits.
- `src/export_primers.jl` — vendor-format export (`export_evrogen`).
- `src/show_*.jl` — REPL rendering for MSA, oligos and primers.
- `src/utils.jl` — shared constants and helpers used by the submodules.
- `ext/*.jl` — one file per weak dependency (see the local
  `deppa-extensions` skill).
- `test/` — Aqua, JET and the suite files wired in `runtests.jl`.
- `docs/` — Documenter pages; `docs/make.jl` defines modules and the warning
  policy.

If a path or role here disagrees with the code, the code wins: rely on the
repository and fix this file in the same commit.

## Architectural invariants

- `SeqFold`, `MAFFT_jll` and `NCBIBlast` are **weak dependencies** loaded through
  `[extensions]` (`SeqFoldExt`, `MAFFTExt`, `BLASTExt`). Never move them into
  `[deps]` and never require them at package load time. See the local
  `deppa-extensions` skill.
- Base-package load must work with no extension present. The `_ext_*` hooks
  (`_ext_revcomp`, `_ext_tm`, `_ext_dg`, `_ext_gc_content`) throw the errors
  asserted in `test/runtests.jl`; that fallback contract is tested behaviour, not
  an accident.
- SeqFold is an external dependency; its allowed range lives in the `[compat]`
  entry in `Project.toml`. Do not patch SeqFold from this repository. A local
  `Pkg.develop` of a neighbouring SeqFold checkout is a temporary development aid
  only — it must never be committed.
- A needed SeqFold change is a coordinated cross-package task under
  `julia-package-suite`: land it in SeqFold first, then update DePPA's compat and
  `test/test_seqfold.jl`, with explicit user approval. Before editing
  `SeqFoldExt.jl`, inspect SeqFold's current public API instead of assuming old
  helper functions still exist.
- Keep the public API and the MSA show styles (`:bw`, `:polymorf`, `:allcolors`)
  stable; use `ArgumentError`/`DomainError`/`DimensionMismatch` consistently with
  existing tests.
- Use `isnothing(x)` / `!isnothing(x)` rather than `=== nothing` and `@inbounds`
  on proven blocks (per `julia-quality`). All user-facing docs, README content,
  docstrings and examples are English.

## Verification extras

- Extension work: exercise both paths — the loaded extension and the fallback
  without it. Touch `test/test_seqfold.jl` when SeqFold integration changes.
- New behaviour gets positive, boundary and error-path tests; export and show
  behaviour is covered by `test_export.jl` and `test_show.jl`.
- Check `git diff` / `git status` for unintended `Manifest*` changes before
  reporting.

## Release extras

Follow the global `release` skill plus:

- review every `[compat]` entry (`SeqFold`, `MAFFT_jll`, `NCBIBlast` and `julia`)
  by reading `Project.toml`, and bump only what genuinely changed when the
  corresponding release exists;
- a SeqFold public change is followed here by a DePPA branch updating `[compat]`
  and `test/test_seqfold.jl`, per `julia-package-suite`;
- after registration, confirm versioned docs were published: TagBot pushes the
  tag with `DOCUMENTER_KEY`, so the tag push triggers CI and deploys `vX.Y.Z/`
  to `gh-pages`, refreshing the `stable` symlink and `versions.js`
  (`gh run list --workflow CI.yml` should show a `push vX.Y.Z` run;
  `https://phlaster.github.io/DePPA.jl/stable/` must resolve). If the tag run
  did not happen, dispatch it with `gh workflow run CI.yml --ref vX.Y.Z`.

## CLI entry point

No console entry point exists yet. Before adding one, inspect the actual
terminal-app API in the installed Julia and in the supported `[compat]` range —
do not assume names or behaviour — and agree with the user on any
minimum-version change before writing code.

## Shared instructions

Common rules live in the global skills `julia-quality`, `coverage-95`,
`docs-repl`, `julia-repo-map`, `release`, `release-registration`,
`github-project`, and `julia-package-suite` (cross-repo protocol); they are not
repeated here. Local skill: `deppa-extensions`.
