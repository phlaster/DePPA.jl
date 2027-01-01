# API Reference

This page provides a complete list of the public API exported by `DePPA.jl` and its submodules. 

## DePPA

The top-level module orchestrates the package's subcomponents and provides a unified interface for degenerate primer design.

```@docs
DePPA
```

All useful functions are typically obtained by loading submodules. Some functions require optional extension packages (weak dependencies) to be loaded first, such as `SeqFold` for primer construction and thermodynamics, `MAFFT_jll` for alignment, or `FastaIO` for FASTA file I/O; see the installation notes on the home page for the full table.

## Oligos

The `Oligos` module provides a strict, type-stable hierarchy for representing nucleic acid sequences. It defines distinct concrete types—[`Oligo`](@ref), [`DegenOligo`](@ref), and [`GappedOligo`](@ref)—to handle pure, IUPAC degenerate, and gapped sequences, respectively. By subtyping `AbstractString`, these structures integrate seamlessly with Julia's standard string processing while enabling zero-allocation slicing via [`OligoView`](@ref). The module also includes utilities for expanding degenerate sequences into their non-degenerate variants, either through complete enumeration or Monte Carlo sampling.

```@autodocs
Modules = [DePPA.Oligos]
Public = true
Order = [:type, :function]
```

## Alignments

The `Alignments` module is dedicated to the construction, visualization, and statistical analysis of Multiple Sequence Alignments (MSAs). Central to this module is the [`MSA`](@ref) type, which precomputes base frequencies and supports bootstrap resampling for robust consensus generation. [`get_base_count`](@ref) and [`get_base_var`](@ref) expose those caches zero-copy — the unindexed `MSA` call returns the internal matrix itself and indexed/`MSAView` calls return views into the root cache — so mutating a result mutates the cache in place (see their docstrings for the full ownership, mutability and thread-safety contract). Using [`MSAView`](@ref), users can subset alignments into submatrices of rows and columns with $O(1)$ memory overhead, facilitating efficient analysis of large metagenomic datasets. The module also provides functions to calculate position-specific metrics like depth and determinacy, generate consensus sequences, and filter out poorly aligned regions.

```@autodocs
Modules = [DePPA.Alignments]
Public = true
Order = [:type, :function]
```

## Primers

The `Primers` module automates the design of degenerate PCR primers directly from an MSA. The [`construct_primers`](@ref) function performs multithreaded scanning of the alignment, evaluating candidates against strict thermodynamic, conservation, and specificity filters. Unlike traditional tools that evaluate a single consensus sequence, this module treats degenerate primers as statistical ensembles, calculating distributions for melting temperature ($T_m$), free energy ($\Delta G$), and GC content across all non-degenerate variants. Finally, [`best_pairs`](@ref) matches forward and reverse primers based on amplicon length and thermodynamic compatibility. The differential constructors ([`construct_differential_primers`](@ref), [`construct_differential_amplicons`](@ref), [`construct_nested_differential_primers`](@ref)) rank alternative pairs by sequence-compatibility heuristic scores — see [`DifferentialPrimer`](@ref) for the formula, its limits, and the validation plan coordinated with issue #45.

```@autodocs
Modules = [DePPA.Primers]
Public = true
Order = [:type, :function]
```
