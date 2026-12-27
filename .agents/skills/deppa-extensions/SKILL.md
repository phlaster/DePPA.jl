---
name: deppa-extensions
description: Use when adding or modifying DePPA.jl weak dependencies and extensions (SeqFoldExt, MAFFTExt, BLASTExt), their fallback hooks, or SeqFold compat.
---

# Weak dependencies and extensions (DePPA.jl)

`SeqFold`, `MAFFT_jll` and `NCBIBlast` are optional: they appear in `[weakdeps]`
and are wired through `[extensions]`. The base package must load and function
without any of them.

## Rules

1. Never move a weak dependency into `[deps]`, and never `using` it in `src/`.
   Extension-only imports stay in `ext/`.
2. The extension entry in `[extensions]` must match the file name in `ext/`
   (`SeqFoldExt = "SeqFold"` ↔ `ext/SeqFoldExt.jl`). Do not hand-roll `@require`
   logic alongside it.
3. Preserve the fallback contract: without the extension loaded, the `_ext_*`
   hooks throw the errors asserted in `test/runtests.jl`. If the contract must
   change, update those tests deliberately and explain why.
4. Test both paths:
   - fallback: the `Extension Hooks Fallback` testset in `test/runtests.jl`,
     which runs before extension weakdeps are loaded;
   - loaded: suites that exercise the extension (e.g. `test/test_seqfold.jl`).
5. Local development against an unreleased SeqFold: if a SeqFold checkout exists
   on this machine, `Pkg.develop(path=<that checkout>)` is acceptable as a
   temporary aid. Revert the manifest before reporting or committing; never
   commit a dev path.
6. The allowed SeqFold range is whatever `[compat]` in `Project.toml` says —
   read it, do not assume it. Raising it requires an actual SeqFold release first
   and explicit user approval; do not widen a compat bound to silence resolver
   conflicts. Before changing `SeqFoldExt.jl`, inspect the current SeqFold
   public API (types, fields, keyword arguments) rather than assuming old
   getters/cache helpers still exist.
7. Externals (`MAFFT_jll`, `NCBIBlast`) run as subprocesses or binaries: keep
   invocations bounded by explicit timeouts, avoid network access in tests, and
   never assume a binary is present without checking.

## Verification

```bash
julia --startup-file=no --project=. -e 'using Pkg; Pkg.test()'  # fallback + extension suites
julia --startup-file=no --project=. -e 'using DePPA; using DePPA.Oligos, DePPA.Primers; Primers._ext_tm(Oligo("A"); max_samples=1, conf_int=0.8, conditions=:pcr)'
```

Report which extension was loaded, which fallback path was checked, and any
compat consequence for SeqFold.
