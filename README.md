<div align="center">
  <img src="docs/src/assets/logo.png" alt="DePPA.jl: Degenerate Primer Pair Architect" width="500">
  <h3>Degenerate Primer Pair Architect</h3>
  
  <p align="center" style="display: flex; flex-wrap: wrap; justify-content: center; gap: 5px;">
    <a href="https://phlaster.github.io/DePPA.jl/stable/"><img src="https://img.shields.io/badge/docs-stable-blue.svg" alt="Stable Docs"></a>
    <a href="https://phlaster.github.io/DePPA.jl/dev/"><img src="https://img.shields.io/badge/docs-dev-blue.svg" alt="Dev Docs"></a>
    <a href="https://github.com/phlaster/DePPA.jl/actions/workflows/CI.yml?query=branch%3Amaster"><img src="https://github.com/phlaster/DePPA.jl/actions/workflows/CI.yml/badge.svg?branch=master" alt="Build Status"></a>
    <a href="https://codecov.io/gh/phlaster/DePPA.jl"><img src="https://codecov.io/gh/phlaster/DePPA.jl/graph/badge.svg?token=DCH8TMMXOA" alt="Codecov"></a>
    <a href="https://github.com/aviatesk/JET.jl"><img src="https://img.shields.io/badge/%F0%9F%9B%A9%EF%B8%8F_tested_with-JET.jl-233f9a" alt="JET.jl"></a>
    <a href="https://github.com/JuliaTesting/Aqua.jl"><img src="https://raw.githubusercontent.com/JuliaTesting/Aqua.jl/master/badge.svg" alt="Aqua QA"></a>
    <a href="LICENSE"><img src="https://img.shields.io/badge/License-MIT-blue.svg" alt="License"></a>
  </p>
</div>

## Introduction

`DePPA.jl` is a high-performance Julia package for multiple sequence alignment (MSA) analysis and **degenerate PCR primer design**. It natively handles IUPAC degenerate sequences and provides rigorous statistical calculations for the thermodynamic properties of complex primer pools. The core package depends only on the Julia standard libraries `Random` and `Statistics`; alignment, FASTA I/O, thermodynamics and progress bars are optional extensions, loaded only when you load the corresponding package.

## Why DePPA.jl?

Most standard bioinformatics tools (like **Primer3**) are designed exclusively for *single, pure sequences* and cannot natively process MSAs. Commercial suites (Geneious, CLC) offer basic IUPAC support but often rely on simplistic consensus algorithms that ignore the thermodynamic reality of mixed primer pools.

`DePPA.jl` takes an **MSA as its primary input**, identifies conserved regions, and constructs degenerate primers capable of amplifying entire gene families simultaneously.

### Ensemble Thermodynamics
To ensure successful PCR amplification across all target variants, `DePPA.jl` evaluates the statistical distribution of thermodynamic parameters for the *entire primer pool*, rather than a single "average" sequence:
* **$T_m$ (Melting Temperature):** Calculates the distribution of melting temperatures across all variants to prevent amplification bias.
* **$\Delta G$ (Gibbs Free Energy):** Evaluates the stability of the primer-template duplex for all variants, ensuring no sequence forms excessively stable secondary structures or binds too weakly.

The computational engine for nearest-neighbor (NN) thermodynamics is powered by extending the functionality of [SeqFold.jl](https://github.com/phlaster/SeqFold.jl). While `SeqFold` natively calculates properties for non-degenerate sequences, `DePPA.jl` expands degenerate oligos into their non-degenerate variants, computes the thermodynamics for each independently, and aggregates the results into a statistical distribution. The underlying NN parameters and complex salt corrections are based on the foundational biophysical models of SantaLucia & Hicks (2004) and Owczarzy et al. (2008).

## Comparison with Existing Solutions

While several tools exist for PCR primer design, they fundamentally differ in their handling of alignments and degenerate sequences.

<table style="width:100%; border-collapse: collapse; text-align: left;">
  <thead>
    <tr style="background-color: #f6f8fa; border-bottom: 2px solid #dfe2e5;">
      <th style="padding: 10px; border: 1px solid #dfe2e5;">Package</th>
      <th style="padding: 10px; border: 1px solid #dfe2e5; text-align: center;">Works with MSA?</th>
      <th style="padding: 10px; border: 1px solid #dfe2e5;">Degenerate Primer Design</th>
      <th style="padding: 10px; border: 1px solid #dfe2e5;">License</th>
      <th style="padding: 10px; border: 1px solid #dfe2e5;">Ecosystem & Integration</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <td style="padding: 10px; border: 1px solid #dfe2e5;"><b>Primer3</b></td>
      <td style="padding: 10px; border: 1px solid #dfe2e5; text-align: center;">No (Single seq)</td>
      <td style="padding: 10px; border: 1px solid #dfe2e5;">Not supported natively</td>
      <td style="padding: 10px; border: 1px solid #dfe2e5;">LGPL/GPL</td>
      <td style="padding: 10px; border: 1px solid #dfe2e5;">Standalone C library; requires wrappers.</td>
    </tr>
    <tr>
      <td style="padding: 10px; border: 1px solid #dfe2e5;"><b>OpenPrimeR</b></td>
      <td style="padding: 10px; border: 1px solid #dfe2e5; text-align: center;">Yes</td>
      <td style="padding: 10px; border: 1px solid #dfe2e5;">Limited (Heuristic)</td>
      <td style="padding: 10px; border: 1px solid #dfe2e5;">GPL</td>
      <td style="padding: 10px; border: 1px solid #dfe2e5;">R-only; difficult external integration.</td>
    </tr>
    <tr>
      <td style="padding: 10px; border: 1px solid #dfe2e5;"><b>Geneious Prime</b></td>
      <td style="padding: 10px; border: 1px solid #dfe2e5; text-align: center;">Yes</td>
      <td style="padding: 10px; border: 1px solid #dfe2e5;">Basic (Consensus only)</td>
      <td style="padding: 10px; border: 1px solid #dfe2e5;">Commercial</td>
      <td style="padding: 10px; border: 1px solid #dfe2e5;">Closed Java plugin; paid license.</td>
    </tr>
    <tr>
      <td style="padding: 10px; border: 1px solid #dfe2e5;"><b>CLC Genomics</b></td>
      <td style="padding: 10px; border: 1px solid #dfe2e5; text-align: center;">Yes</td>
      <td style="padding: 10px; border: 1px solid #dfe2e5;">Basic (Consensus only)</td>
      <td style="padding: 10px; border: 1px solid #dfe2e5;">Commercial</td>
      <td style="padding: 10px; border: 1px solid #dfe2e5;">Closed ecosystem; limited scripting.</td>
    </tr>
    <tr style="background-color: #eaf4ff; font-weight: bold; border: 2px solid #0969da;">
      <td style="padding: 10px; border: 1px solid #dfe2e5;"><img src="docs/src/assets/logo.png" alt="DePPA.jl" width="120"></td>
      <td style="padding: 10px; border: 1px solid #dfe2e5; text-align: center;">Yes (Native)</td>
      <td style="padding: 10px; border: 1px solid #dfe2e5;">Full Ensemble Thermodynamics</td>
      <td style="padding: 10px; border: 1px solid #dfe2e5;">MIT</td>
      <td style="padding: 10px; border: 1px solid #dfe2e5;">Native Julia; seamless Python interop.</td>
    </tr>
  </tbody>
</table>

## Installation

`DePPA.jl` is designed to be highly interactive directly from the Julia REPL. It features rich, color-coded terminal output for alignments and primers.

> **Core functionality has no third-party requirements.** The only Julia-level dependencies of `DePPA` are the standard libraries `Random` and `Statistics`; oligo/MSA types, sequence manipulation, MSA statistics and REPL display work without any extra package.
>
> Everything else is an optional weak dependency, loaded only when you load it:
>
> * **`SeqFold`** — required for `construct_primers`, `Primer` thermodynamics and scoring, `pseudoblast`, the `SeqFold` methods on oligos (`SeqFold.tm`, `SeqFold.dg`, `SeqFold.gc_content`, `SeqFold.revcomp`, `SeqFold.complement`) and `unfolded_proportion`. Without it these calls throw an error asking to `using SeqFold`.
> * **`MAFFT_jll`** — required for in-place alignment with `MSA(...; mafft=true)`. Without it alignment throws an error asking to `using MAFFT_jll`.
> * **`FastaIO`** — required for reading FASTA files (`MSA(path)`) and for `MAFFT_jll` alignment of a FASTA file; constructing an `MSA` from strings or oligomers works without it.
> * **`ProgressMeter`** — optional progress bars for primer construction and bootstrap calculations; without it the same computations run without progress bars.

```julia
julia> using Pkg
julia> Pkg.add("DePPA")
julia> Pkg.add(["SeqFold", "MAFFT_jll", "FastaIO"]) # optional extensions / FASTA I/O
julia> using DePPA.Alignments, DePPA.Primers, DePPA.Oligos
julia> using SeqFold, MAFFT_jll, FastaIO

# Optional: set the REPL visualization style (:bw, :polymorf, or :allcolors)
julia> setMSAShowStyle!(:bw);

# Optional: set the consensus type shown above the MSA (:major, :degen)
julia> setMSAconsensusShowType!(:major);
```

### 1. Load and Align Sequences
```julia
julia> data = """>1
               GATCTGTAATGAGCGGCAGACCGACCGCGAATTAGACCTCGC
               CGAAGCCCTGGCCGCCAAGCTCAATTCGAAGCTCATTCAC
               >2
               CATTTGCAACGAGCGTCAGACCGACCGCGAACTCGACCTGGC
               CGAAGCGCTGGCTGCCAAACTCAATTCTAAGCTCATC
               >3
               CATTTGTAACGAGCGTCAGACCGACCGTGAACTCGACCTCGC
               CGAGCTGCCAAACTCAATTCCAAGCTCATCCACTT
               >4
               CTGTAACGAGCGGCAGACTGACCGAGAATTAGACCTCGCTGA
               AGCGCTGGCCGCCAAGCTCAATTCGAAGCTCATTCACTTTG
               >5
               TGTAACGAGCGGCAGACTGACCGAGAATTAGACCTCGCTGAA
               GCGCTGGCCGCCAAGCTCAATTCGAAGCTCATTCACTTAG""";

julia> temp_fasta = tempname(); open(temp_fasta, "w") do f write(f, data) end;

julia> alignment = MSA(temp_fasta; mafft=true)
MSA with 5 sequences of length 86:
   CATCTGTAACGAGCGGCAGACCGACCGAGAATTAGACCTCGCCGAAGCGCTGGCCGCCAAGCTCAATTCGAAGCTCATTCACTT--
1 >G..C.....T.................C....................C.................................----
2 >C.....C........T...........C...C.C.....G..............T.....A........T........C-------
3 >C..............T...........T...C.C...........-------..T.....A........C........C.....--
4 >---C.................T....................T.........................................TG
5 >----.................T....................T.........................................AG
   1        ·         ·         ·         ·         ⌢         ·         ·         ·    86
```

### 2. Construct Degenerate Primers
The engine scans the alignment, filtering candidates based on reasonable default parameters, but you always can adjust them. Reach to the documentation for further details.
Custom `Base.show` method for Vector with primers facilitates the crude preview of forward and reverse primer distribution for the alignment.

```julia
julia> primers = construct_primers(alignment)
Constructing primers…    100%|██████████| Time: 0:00:00
Primer distribution for 5 seq MSA (L=86): 94 primers
32  ┤                                                    ▃▅▅▅▆██████▆▃                 
    │                                                  ▁▆█████████████▇▂▂▂             
    │                 ▂▂▂▂▂▄▅    ▁▁▁▁▁▁▁              ▅███████████████████▆▁           
    │              ▂▄▇████████▇█████████▇▃          ▂▇██████████████████████▄          
    │   ▁▃▅▇██████████████████████████████▇▇▇▇▇▇▇▅▃▅██████████████████████████▅▂▂▂▂    
0   ┼ ╞════════════════════════════════════════════════════════════════════════════════
    │           ▔▔▔▔▔▔█████████████████████▀▀▀▀▀▀▔▔▔████████████████████████▀▀▔▔       
    │                 ▔▔▔▔▔▀▀▀▀▀█████████▀▔         ▔████████████████████▀▔▔           
    │                           ▔▔▔▔▔▔▔▔▔            ▔█████████████████▀▔              
    │                                                 ▔▔▔▀███████████▀▔                
32  ┤                                                     ▔▔▔▔▔▔▔▔▔▔▔                  
      1                                                                              86
```

### 3. Pair Primers
`best_pairs` matches primers based on chosen amplicon length and $T_m$ compatibility and can sort the pairs (`:tm`, `:tm_diff`, `:startpos`, `:length`).

```julia
julia> amplicons = best_pairs(primers; amplicon_len=40:50, sortby=:startpos)
97 PCR amplicons for 5 seq. MSA:
     |==============================================================86|   Tm °C
[ 1]    >-------------46bp--------------<                              56.2±1.9
[ 2]    >--------------48bp---------------<                            57.4±0.7
[ 3]     >-------------45bp-------------<                              55.8±1.4
[ 4]     >--------------47bp--------------<                            57.0±0.3
[ 5]     >--------------47bp--------------<                            58.6±1.8
[ 6]      >------------44bp-------------<                              55.2±0.9
                              ... 85 more ...                             ...
[92]                       >--------------47bp--------------<          56.4±0.6
[93]                       >--------------48bp---------------<         55.6±1.4
[94]                       >--------------48bp---------------<         57.4±0.4
[95]                       >--------------49bp---------------<         55.9±1.1
[96]                       >--------------49bp---------------<         57.6±0.6
[97]                       >---------------50bp---------------<        56.3±0.7
```

### 4. Export!

Before exporting you'd better name the amplicons you've just constructed:
```julia
julia> a1 = reannotated(amplicons[6], "AMPL_1")
PCR amplicon for 5 seq. MSA: 6:49 (44bp)
      >________________44bp_________________<                                     
|==============================================================================86|
Forward: GYAAYGAGCGKCAGACYGAC at 6:25 (AMPL_1)
Reverse: SGCTTCRGCSAGGTCKARTTC at 29:49 (AMPL_1)
Tm: 55.2±0.9 °C

julia> a2 = reannotated(amplicons[92], "AMPL_2")
PCR amplicon for 5 seq. MSA: 30:76 (47bp)
                           >__________________47bp___________________<            
|==============================================================================86|
Forward: AAYTMGACCTSGCYGAAGCSCTG at 30:52 (AMPL_2)
Reverse: GAGCTTVGAATTGAGYTTGGC at 56:76 (AMPL_2)
Tm: 56.4±0.6 °C
```

Now you are free to export your sequences!

```julia
julia> export_evrogen(stdout, [a1, a2], scale=0.02)
AMPL_1_F_6; GYAAYGAGCGKCAGACYGAC; 0.02
AMPL_1_R_49; SGCTTCRGCSAGGTCKARTTC; 0.02
AMPL_2_F_30; AAYTMGACCTSGCYGAAGCSCTG; 0.02
AMPL_2_R_76; GAGCTTVGAATTGAGYTTGGC; 0.02

julia> export_evrogen("primers.txt", [a1, a2], scale=0.02)
"primers.txt"
```

Nested, differential and nested-differential amplicons can also be exported
directly (or in mixed `AbstractAmplicon` vectors). They are flattened in the
order outer→inner, subset→other, nested-differential outer subset→outer other→
inner subset→inner other, with forward before reverse per reaction. Identical
reagents sharing base name, sequence and scale are emitted once with a warning;
name collisions between different reagents get `_2`, `_3`, ... suffixes with a
warning.

## Differential primers: heuristic binding/discrimination scores

`construct_differential_primers`, `construct_differential_amplicons` and
`construct_nested_differential_primers` design alternative primer pairs that
are scored as preferring a chosen subset of MSA sequences over the remaining
sequences. The `target_binding`, `cross_binding` and `discrimination` fields
on `DifferentialPrimer`, `DifferentialSite` and `DifferentialAmplicon` are
**sequence-compatibility heuristics, not thermodynamic binding models**.

For an IUPAC code `c`, let `p_c(b)` be the uniform probability
`1 / |bases(c)|` for each base `b` in `c` and `0` otherwise. The positional
match probability between primer code `c1` and row code `c2` is the dot
product `sum_b p_{c1}(b) * p_{c2}(b)` — for example `A` vs `R` (`{A, G}`)
gives `0.5`, `R` vs `Y` (`{C, T}`) gives `0.0`, and `N` vs `A` gives `0.25`.
A per-row binding score averages this over the primer positions (reverse
primers compare the complemented row character in reverse order; a `-` gap in
a row contributes `0` while the denominator stays the primer length). Group
scores average per-row scores over a group's rows, and
`discrimination = target_binding - cross_binding`. Reaction-level scores use
the per-row bottleneck `min(forward_binding, reverse_binding)` averaged over
the group; site and amplicon `discrimination` values are the minima over the
relevant directions/sites/reactions.

Every position is weighted equally. The score does **not** model nearest-
neighbor mismatch thermodynamics, 3'-end mismatch sensitivity, elongation
efficiency, or PCR amplification probability or yield, and it does not depend
on annealing temperature, salt, or polymerase. In particular, a
`discrimination` of `0.8` means the mean compatibility score is `0.8` higher
on the target group than on the other group on a `0`-to-`1` scale; it is
**not** `80%` selective-amplification success or efficiency, and
`min_binding` / `min_discrimination` thresholds are ranking/filter heuristics,
not calibrated success probabilities.

### Validation plan

Synthetic unit tests only verify the arithmetic above. No biological claim
about selective amplification is made yet. Validation is planned jointly with
[issue #45](https://github.com/phlaster/DePPA.jl/issues/45) (assay-level gold
benchmark): curate independent MSA/assay datasets — held out from any
threshold tuning — with experimental target/cross-group outcomes; evaluate
whether binding/discrimination scores rank and separate experimentally
selective from non-selective designs (including false positives/negatives
and 3'-end mismatch cases); report calibration against observed outcomes
before interpreting any score as a probability; and only then consider a
thermodynamic (nearest-neighbor mismatch) model or threshold recalibration.

## Python Integration

`DePPA.jl` can be seamlessly integrated into Python bioinformatics pipelines using [`juliacall`](https://pypi.org/project/juliacall/).

```bash
$ uv add juliacall
$ uv run python
```

In Python REPL:
```python
>>> from juliacall import Main as jl
>>> jl.seval("""using Pkg; Pkg.add("DePPA"); Pkg.add("SeqFold")""")
>>> jl.seval("using DePPA.Oligos, SeqFold")
# Define convenient wrapper
>>> jl.seval('calc_tm(seq::String) = tm(DegenOligo(seq))')
>>> result = jl.calc_tm("AGACYGACCGHGAAYTMGACCT")
>>> print(f"Mean Tm: {result.mean}, Quantile interval: {result.quantile}")
Mean Tm: 55.7, Quantile interval: (44.2, 65.6)
```

## References
* **SantaLucia, J., & Hicks, D. (2004)**. Thermodynamics of DNA-RNA interactions and DNA-DNA interactions. *Annual Review of Biophysics and Biomolecular Structure*, 33, 415-440.
* **Owczarzy, R., Moreira, B. G., You, Y., Behlke, M. A., Walder, J. A., & Walder, J. (2008)**. Effects of sodium, magnesium, and spermidine on the stability of DNA duplexes. *Biochemistry*, 47(20), 5336-5353.
* [SeqFold.jl](https://github.com/phlaster/SeqFold.jl) — The underlying nearest-neighbor thermodynamic engine.

## Citation

If you use `DePPA.jl` in your research, please cite:

```bibtex
@misc{DePPA.jl,
  author       = {A.D. Bezlepsky},
  title        = {{DePPA.jl: Degenerate Primer Pair Architect}},
  year         = {2026},
  publisher    = {GitHub},
  journal      = {GitHub repository},
  howpublished = {\url{https://github.com/phlaster/DePPA.jl}},
}
```
