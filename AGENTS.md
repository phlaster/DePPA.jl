# DePPA.jl — agent instructions

## Scope

- Work only inside this repository. Never edit a sibling checkout of `SeqFold.jl`:
  SeqFold is an external dependency with its own release cycle.
- Do not push, tag, register a release, or change `[compat]`, deps, weakdeps or
  CI without explicit user approval.
- Check `git status` first; do not touch unrelated untracked or ignored files
  (`.venv/`, `.pytest_cache/`), and do not rewrite any `Manifest*.toml` file
  (`test/Manifest*` included) by accident.
- `dev` is the integration branch, `master` is the release branch. Keep changes
  scoped and do not restructure branches or merge releases on your own.

## Package map

Structure is derived from the repository, never stored here. Run the
repository-local skill `.agents/skills/julia-repo-map/scripts/repo_map.jl` for
the live module order, public surface, extensions, tests and docstring audit.
Fallback without Julia: `git ls-files 'src/**' 'ext/**' 'test/**'` plus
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
- `ext/*.jl` — one file per weak dependency (see the extensions skill).
- `test/` — Aqua, JET and the suite files wired in `runtests.jl`.
- `docs/` — Documenter pages; `docs/make.jl` defines modules and the warning
  policy.

If a path or role here disagrees with the code, the code wins: rely on the
repository and fix this file in the same commit.

## Architectural invariants

- `SeqFold`, `MAFFT_jll` and `NCBIBlast` are **weak dependencies** loaded through
  `[extensions]` (`SeqFoldExt`, `MAFFTExt`, `BLASTExt`). Never move them into
  `[deps]` and never require them at package load time. See
  `.agents/skills/deppa-extensions/SKILL.md`.
- Base-package load must work with no extension present. The `_ext_*` hooks
  (`_ext_revcomp`, `_ext_tm`, `_ext_dg`, `_ext_gc_content`) throw the errors
  asserted in `test/runtests.jl`; that fallback contract is tested behaviour, not
  an accident.
- SeqFold is an external dependency; its allowed range lives in the `[compat]`
  entry in `Project.toml`. Do not patch SeqFold from this repository. A local
  `Pkg.develop` of a neighbouring SeqFold checkout is a temporary development aid
  only — it must never be committed.
- A needed SeqFold change is a coordinated cross-package task: land it in
  SeqFold first, then update DePPA's compat and `test/test_seqfold.jl`, with
  explicit user approval. Before editing `SeqFoldExt.jl`, inspect SeqFold's
  current public API instead of assuming old helper functions still exist.
- Keep the public API and the MSA show styles (`:bw`, `:polymorf`, `:allcolors`)
  stable; use `ArgumentError`/`DomainError`/`DimensionMismatch` consistently with
  existing tests.
- Use `isnothing(x)` / `!isnothing(x)` rather than `=== nothing`; apply
  `@inbounds` to proven blocks of code rather than isolated commands. All
  user-facing docs, README content, docstrings and examples are English.

## Julia standards

Detailed checklists live in this repository under `.agents/skills/`
(`julia-quality`, `coverage-95`, `docs-repl`). The non-negotiables below are
authoritative and self-contained:

- Idiomatic Julia: multiple dispatch, concrete struct fields, explicit
  signatures where they are contract; keep extension boundaries lazy.
- Type-stable, allocation-aware hot paths; verify with JET, `@code_warntype`,
  `@allocated` or a benchmark before claiming a speed-up. `@inbounds` only on
  blocks with a stated, tested invariant.
- Every exported/`public` symbol has an accurate docstring; update
  `docs/src/api.md` / `index.md` when public behaviour changes. Reduce
  `missing_docs` warnings rather than adding to them.
- User-facing types in `Oligos`, `Alignments`, `Primers` keep tested `show`
  methods: compact `show(io, x)` plus rich `show(io, ::MIME"text/plain", x)`,
  respecting `get(io, :color, false)` and the style settings; extend
  `test/test_show.jl`.
- Formatting: match the style of the file you edit; do not reformat untouched
  code. Check the repository for an existing formatter config before assuming
  none; adopting one is a separate, explicit decision.
- Version compatibility: read the supported Julia range from `[compat]` in
  `Project.toml` and the tested versions from the matrix in
  `.github/workflows/CI.yml` — do not rely on remembered numbers. Your local
  Julia is typically newer than CI, so a green `Pkg.test()` locally does not
  prove the package works across the supported range; verify with `juliaup` when
  unsure. Never bump `julia` compat as a side effect of a feature.

## Commands

Always pass `--startup-file=no` so a user `startup.jl` cannot affect tests,
coverage, docs or benchmarks:

```bash
julia --startup-file=no --project=. -e 'using Pkg; Pkg.instantiate()'
julia --startup-file=no --project=. -e 'using Pkg; Pkg.test()'                 # Aqua + JET + all tests
julia --startup-file=no --project=. -e 'using Pkg; Pkg.test(; coverage=true)'   # local coverage run
julia --startup-file=no --project=. -e 'using DePPA; using DePPA.Oligos, DePPA.Alignments, DePPA.Primers; @show Oligo("ACGT")'
```

Docs and doctests (same shape as CI):

```bash
julia --startup-file=no --project=docs -e 'using Pkg; Pkg.develop(PackageSpec(path=pwd())); Pkg.instantiate()'
julia --startup-file=no --project=docs docs/make.jl
julia --startup-file=no --project=docs -e 'using Documenter: DocMeta, doctest; using DePPA; DocMeta.setdocmeta!(DePPA, :DocTestSetup, :(using DePPA); recursive=true); doctest(DePPA)'
```

## Verification before reporting

- Run the full `Pkg.test()` after any source or test change; Aqua and JET are
  gates. Do not skip, weaken or delete tests to reach green.
- Extension work: exercise both paths — the loaded extension and the fallback
  without it. Touch `test/test_seqfold.jl` when SeqFold integration changes.
- New behaviour gets positive, boundary and error-path tests; export and show
  behaviour is covered by `test_export.jl` and `test_show.jl`.
- Check `git diff` / `git status` for unintended `Manifest*` changes before
  reporting.

## CLI entry point

No console entry point exists yet. Before adding one, inspect the actual
terminal-app API in the installed Julia and in the supported `[compat]` range —
do not assume names or behaviour — and agree with the user on any
minimum-version change before writing code.

## Release and branches

- `dev` integrates, `master` releases; CI and docs deploy trigger on
  `master`/tags and on pull requests. Do not merge or push releases without
  explicit confirmation.
- **Feature work always starts on a new branch** and commits go there; do not
  commit feature work directly to `dev` or `master`. Name the branch by the
  issue number when the work tracks an issue (e.g. `feat/21-seqfold-1x` or
  `fix/17-bug-name`). `dev` is the integration branch: merge feature branches
  into `dev` only after the verification gates pass. `master` receives no
  direct commits.
- When work starts on an existing GitHub Project card, immediately move its
  `Status` to `In Progress`; keep it there while the work is ongoing.
- When a feature branch is merged into `dev` and pushed to `origin/dev`, close
  the corresponding GitHub Project card (move its `Status` to `Done` and close
  the issue when the work is complete).
- Releases follow `.agents/skills/release/SKILL.md`, including the `[compat]`
  review for `SeqFold`, `MAFFT_jll` and `NCBIBlast`.

## Delegation

Follow the host's delegation policy when one is configured (in Pi, the global
`AGENTS.md`). In this repository:

- Routine read-only audits (test and docstring inventory, coverage gap lists,
  summarising long logs) may be delegated to a subagent when the host provides
  a cheaper routine worker role.
- Source edits, extension and API decisions, numerical work, `Pkg` operations and
  releases stay in the main session.
- Briefs must be self-contained; verify child output before applying it.

## Maintaining these instructions

When public API, dependencies, extension boundaries, CI matrix or directory
structure change, update this file and the affected skills in the same commit —
otherwise the instructions start lying.

Never copy version numbers, compat bounds or CI matrices into this file or the
skills: point at `Project.toml`, `[compat]` and `.github/workflows/CI.yml`
instead. The same rule applies to structure: do not enumerate files here, use the
local `julia-repo-map` skill or `git ls-files`. Duplicated values drift and
then actively mislead; only immutable literature citations (author + year),
stable names (modules, types) and module *roles* belong in prose.
